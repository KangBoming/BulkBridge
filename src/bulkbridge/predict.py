"""Fit one TabPFN in-context regression problem per measured protein."""
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd

from .encoder import Context, TABPFN_SHA256, verify_checkpoint
from .preprocessing import protein_reference


def make_regressor(checkpoint, seed, device):
    import torch
    from tabpfn import TabPFNRegressor
    from tabpfn.constants import ModelVersion
    if version("tabpfn") != "9.2.0":
        raise ValueError("The reported checkpoint uses tabpfn==9.2.0")
    if device.startswith("cuda") and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable in the current environment")
    return TabPFNRegressor.create_default_for_version(
        ModelVersion.V3_5, model_path=Path(checkpoint), random_state=seed, device=device,
        n_estimators="auto", fit_mode="fit_preprocessors", inference_precision="auto",
        n_preprocessing_jobs=1, show_progress_bar=False,
    )


def predict_target(x, y, q, checkpoint, seed, device="cuda"):
    model = make_regressor(checkpoint, seed, device)
    model.fit(x, y)
    if model.n_estimators_ != 8:
        raise ValueError("Expected eight ensemble members with this model and feature width")
    return np.concatenate([model.predict(q[start:start + 512], output_type="mean")
                           for start in range(0, len(q), 512)])


def predict(rna, query, proteins, groups, embeddings, query_embeddings, projection, checkpoint, seed, device,
            *, progress=None):
    verify_checkpoint(checkpoint, TABPFN_SHA256)
    if set(proteins.index) != set(rna.index):
        raise ValueError("Reference RNA and protein sample identifiers must match")
    proteins = proteins.reindex(index=rna.index)
    a = Context(embeddings, rna.index)
    b = Context(query_embeddings, query.index)
    with np.load(projection, allow_pickle=False) as scores:
        if list(scores["reference_samples"]) != list(rna.index) or list(scores["query_samples"]) != list(query.index):
            raise ValueError("PCA sample identifiers or ordering differ from the supplied matrices")
        if list(scores["group_ids"]) != list(groups):
            raise ValueError("The reference group identifiers disagree with PCA preprocessing")
        mode = str(scores["mode"])
        reference = scores["reference_pca"]
        new = scores["query_pca"]
    if (reference.ndim != 2 or new.ndim != 2 or reference.shape[0] != len(rna) or
            new.shape != (len(query),reference.shape[1]) or not reference.shape[1] or
            not np.isfinite(reference).all() or not np.isfinite(new).all()):
        raise ValueError("Malformed or nonfinite PCA projections")
    targets = list(proteins.columns)
    missing = [g for g in targets if g not in a.index or g not in b.index or g not in rna.columns]
    if missing:
        raise ValueError("Missing cognate RNA or embeddings for targets: " + ", ".join(missing[:6]))
    result={}
    for gene in targets:
        support = protein_reference(proteins[gene], groups, rna[gene].notna(), mode)
        if support is None:
            result[gene] = np.full(len(query), np.nan, dtype="f4")
        else:
            observed, y = support
            x = np.column_stack((a.target(gene)[observed], reference[observed])).astype("f4")
            q = np.column_stack((b.target(gene), new)).astype("f4")
            result[gene] = predict_target(x, y, q, checkpoint, seed, device)
        if progress is not None:
            progress(len(result))
    frame = pd.DataFrame(result,index=query.index)
    if frame.isna().all().all():
        raise ValueError("No target met the reference protein and RNA coverage requirements")
    return frame
