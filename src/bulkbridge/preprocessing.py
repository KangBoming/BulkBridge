"""Reference-only RNA transforms and protein calibration for BulkBridge."""
import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd


def read_matrix(path):
    path = Path(path)
    open_text = gzip.open if path.suffix == ".gz" else open
    with open_text(path, "rt", encoding="utf-8-sig", newline="") as stream:
        columns = next(csv.reader(stream, delimiter="\t"))
    if len(columns) < 2 or len(set(columns)) != len(columns):
        raise ValueError(f"Expected unique feature columns in {path.name}")
    if any(not name.strip() for name in columns[1:]):
        raise ValueError("Empty feature identifiers")
    types = dict.fromkeys(columns[1:], np.float32)
    types[columns[0]] = str
    table = pd.read_csv(path, sep="\t", dtype=types, index_col=0)
    table.index = table.index.astype(str)
    if not table.index.is_unique or not len(table) or table.index.isin(["", "nan"]).any():
        raise ValueError(f"Expected unique, nonempty sample identifiers in {path.name}")
    if np.isinf(table.to_numpy()).any():
        raise ValueError("Use NA for missing measurements")
    return table


def read_rna(path, unit):
    data = read_matrix(path)
    if unit in {"counts", "rpkm", "fpkm"}:
        from .web_input import GENE, normalize_reference_rna
        matches = [GENE.fullmatch(g) for g in data.columns]
        if not all(matches):
            raise ValueError("Use human Ensembl gene IDs for bulk RNA-seq measurements")
        data.columns = [match[1] for match in matches]
        return normalize_reference_rna(data, unit)
    observed = np.isfinite(data)
    if (data < 0).any().any() or not observed.any(axis=1).all():
        raise ValueError("Each sample requires observed nonnegative RNA values")
    if unit == "tpm":
        return np.log1p(data)
    if unit == "log2p1-tpm":
        return data * np.float32(np.log(2.0))
    if unit == "ln1p-tpm":
        return data
    raise ValueError(f"Unknown RNA expression unit {unit}")


def group_weights(group_ids):
    _, inverse, count = np.unique(np.asarray(group_ids), return_inverse=True, return_counts=True)
    return 1.0 / count[inverse]


def rna_scores(reference, query, group_ids, rank, mode="cell-line", backend="numpy"):
    """Fit variance, imputation, centring and PCA on reference rows only."""
    if group_ids is None:
        group_ids = reference.index
    if len(group_ids) != len(reference):
        raise ValueError("One group identifier is required per reference row")
    if mode == "patient" and len(set(group_ids)) != len(reference):
        raise ValueError("Patient mode expects one reference row per patient")
    if mode not in {"cell-line", "patient"}:
        raise ValueError("Mode must be cell-line or patient")
    x = reference.to_numpy(dtype=np.float64)
    q = query.reindex(columns=reference.columns).to_numpy(dtype=np.float64)
    weights = group_weights(group_ids)
    mask = np.isfinite(x)
    total = (mask * weights[:, None]).sum(axis=0)
    mean = np.divide((np.where(mask, x, 0) * weights[:, None]).sum(axis=0), total,
                     out=np.zeros_like(total), where=total > 0)
    dx = np.where(mask, x - mean, 0)
    variance = (dx**2 * weights[:, None]).sum(axis=0) / weights.sum()
    keep = (total > 0) & (variance > 1e-12)
    if not (1 <= rank <= min(len(reference) - 1, int(keep.sum()))):
        raise ValueError("PCA rank exceeds the support allowed by the reference")
    if not np.isfinite(q[:, keep]).any(axis=1).all():
        raise ValueError("A query has no observed RNA among variable reference genes")
    sd = np.sqrt(variance[keep])
    xz = (dx[:, keep] / sd).astype("f4")
    qz = np.where(np.isfinite(q[:, keep]), (q[:, keep] - mean[keep]) / sd, 0).astype("f4")
    if mode == "patient":
        # Match the full-SVD cuML orientation in the patient analyses.
        import cupy as cp
        from cuml.decomposition import PCA
        model = PCA(n_components=rank, svd_solver="full", whiten=False, output_type="cupy")
        train = cp.asarray(xz, order="F")
        model.fit(train)
        return cp.asnumpy(model.transform(train)), cp.asnumpy(model.transform(cp.asarray(qz, order="F")))
    if backend == "cuda":
        import cupy as xp
    elif backend == "numpy":
        xp = np
    else:
        raise ValueError("PCA backend must be numpy or cuda")
    train = xp.asarray(xz, dtype=xp.float64)
    center = train.mean(axis=0)
    train = train - center
    vals, eigenvectors = xp.linalg.eigh(train @ train.T)
    vals = vals[-rank:][::-1]
    if float(vals[-1]) <= max(float(vals[0]) * np.finfo(float).eps * len(train), 0):
        raise ValueError("PCA rank exceeds the numerical rank of the reference")
    loadings = (train.T @ eigenvectors[:, -rank:][:, ::-1]) / xp.sqrt(vals)
    pivots = xp.abs(loadings).argmax(axis=0)
    loadings *= xp.sign(loadings[pivots, xp.arange(rank)])
    a = (train @ loadings).astype("f4")
    b = ((xp.asarray(qz, dtype=xp.float64) - center) @ loadings).astype("f4")
    return (a, b) if backend == "numpy" else (xp.asnumpy(a), xp.asnumpy(b))


def protein_calibration(values, group_ids, cognate_observed, mode):
    """Determine eligibility, center and scale from measured training identities."""
    values = np.asarray(values, dtype=np.float64)
    groups = np.asarray(group_ids)
    observed = np.isfinite(values)
    unique = np.unique(groups)
    n_obs = len(np.unique(groups[observed]))
    n_rna = len(np.unique(groups[np.asarray(cognate_observed, dtype=bool)]))
    if mode == "cell-line":
        if n_obs < max(50, 0.7 * len(unique)) or n_rna < 0.9 * len(unique):
            return None
    elif mode == "patient":
        if n_obs < max(20, np.ceil(0.8 * len(unique))):
            return None
    else:
        raise ValueError("Unknown reference mode")
    w = group_weights(groups[observed])
    y = values[observed]
    mu = np.average(y, weights=w)
    sd = np.sqrt(np.average((y - mu)**2, weights=w))
    if sd <= 1e-6:
        return None
    return observed, mu, sd


def protein_reference(values, group_ids, cognate_observed, mode):
    """Return the observed rows and training-reference protein z scores."""
    calibration = protein_calibration(values, group_ids, cognate_observed, mode)
    if calibration is None:
        return None
    observed, mu, sd = calibration
    y = np.asarray(values, dtype=np.float64)[observed]
    return observed, ((y - mu) / sd).astype("f4")
