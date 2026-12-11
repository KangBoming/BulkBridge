"""Reproduce the published held-out fits on a reconstructed training cohort."""
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory

import numpy as np
import pandas as pd

from .encoder import BULKFORMER_SHA256, TABPFN_SHA256, Context, verify_checkpoint
from .predict import predict_target
from .preprocessing import protein_calibration, read_matrix, rna_scores


def numeric_hash(table):
    values = np.array(table, dtype="<f4", order="C", copy=True)
    values[np.isnan(values)] = np.nan
    return hashlib.sha256(values.tobytes()).hexdigest()


def save_npz(filename, **arrays):
    filename.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=filename.parent, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            np.savez_compressed(stream, **arrays)
            stream.flush()
            tmp.replace(filename)
        finally:
            tmp.unlink(missing_ok=True)


def selected_folds(fold):
    return range(1, 11) if fold is None else (fold,)


class Cohort:
    def __init__(self, directory):
        self.path = Path(directory)
        self.spec = json.loads((self.path / "dataset.json").read_text())
        table = pd.read_csv(self.path / "folds.tsv", sep="\t", dtype={"sample_id": str, "group_id": str})
        if table.isna().any().any() or table.sample_id.duplicated().any():
            raise ValueError("A cohort requires one group and one fold per sample")
        if set(table.fold) != set(range(1, 11)) or table.groupby("group_id").fold.nunique().ne(1).any():
            raise ValueError("The ten test folds must keep every identity together")
        self.samples = pd.Index(table.sample_id)
        self.groups = table.group_id.to_numpy(str)
        self.folds = table.fold.to_numpy(int)
        self.split_hash = hashlib.sha256(table.to_csv(index=False).encode()).hexdigest()
        self.targets = (self.path / "targets.txt").read_text().splitlines()

    def matrix(self, name):
        frame = read_matrix(self.path / f"{name}.tsv.gz")
        if not frame.index.equals(self.samples) or numeric_hash(frame) != self.spec[name + "_sha256"]:
            raise ValueError(f"{name} differs from the released training input")
        return frame

    def rows(self, fold):
        return np.flatnonzero(self.folds != fold), np.flatnonzero(self.folds == fold)

    def pca_key(self, fold):
        return json.dumps([self.spec["rna_sha256"], self.split_hash, int(fold),
                           self.spec["mode"], self.spec["rank"]])


def read_projection(path, cohort, fold):
    train, test = cohort.rows(fold)
    with np.load(path, allow_pickle=False) as data:
        if str(data["key"]) != cohort.pca_key(fold):
            raise ValueError(f"PCA input, rank or fold differs at {path}")
        a, b = data["reference"], data["heldout"]
    rank = cohort.spec["rank"]
    if a.shape != (len(train), rank) or b.shape != (len(test), rank):
        raise ValueError(f"Incorrect fold PCA dimensions in {path}")
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError(f"Nonfinite PCA scores in {path}")
    return a, b


def fold_pca(data, output, fold, backend):
    cohort = Cohort(data)
    rna = cohort.matrix("rna")
    for number in selected_folds(fold):
        path = Path(output) / f"fold-{number:02d}.npz"
        if path.exists():
            read_projection(path, cohort, number)
            continue
        train, test = cohort.rows(number)
        a, b = rna_scores(rna.iloc[train], rna.iloc[test], cohort.groups[train],
                          cohort.spec["rank"], cohort.spec["mode"], backend)
        save_npz(path, key=cohort.pca_key(number), reference=a, heldout=b)
        print(f"Fold {number}: reference PCA fitted on {len(train)} profiles, projected {len(test)}.", flush=True)


def train_oof(data, context, projections, checkpoint, output, fold, target_file, device):
    cohort = Cohort(data)
    rna, proteins = cohort.matrix("rna"), cohort.matrix("protein")
    genes = Path(target_file).read_text().splitlines() if target_file else cohort.targets
    if not genes or len(set(genes)) != len(genes) or not set(genes).issubset(cohort.targets):
        raise ValueError("Supply unique target gene IDs present in the training panel")
    if list(proteins) != cohort.targets or not set(genes).issubset(rna):
        raise ValueError("Expected the aligned protein and cognate RNA gene axes")
    ctx = Context(context, cohort.samples)
    if not set(genes).issubset(ctx.index):
        raise ValueError("The context cache must include every requested target")
    verify_checkpoint(checkpoint, TABPFN_SHA256)
    columns = proteins.columns.get_indexer(genes)
    with np.load(cohort.path / "score-mask.npz", allow_pickle=False) as masks:
        if list(masks["samples"]) != list(cohort.samples) or list(masks["genes"]) != cohort.targets:
            raise ValueError("The evaluation mask must match the training axes")
        evaluate = masks["score"][:, columns]
    y = proteins[genes].to_numpy(dtype=np.float64)
    own = rna[genes].notna().to_numpy()
    identity = json.dumps([cohort.spec["cohort"], cohort.spec["rna_sha256"], cohort.spec["protein_sha256"],
                           cohort.split_hash, BULKFORMER_SHA256, TABPFN_SHA256, cohort.spec["seed"], genes])
    for number in selected_folds(fold):
        train, test = cohort.rows(number)
        proj = Path(projections) / f"fold-{number:02d}.npz"
        a, b = read_projection(proj, cohort, number)
        fold_key = hashlib.sha256((identity + cohort.pca_key(number) + numeric_hash(a) + numeric_hash(b)).encode()).hexdigest()
        dest = Path(output) / f"fold-{number:02d}.npz"
        if dest.exists():
            with np.load(dest, allow_pickle=False) as saved:
                if str(saved["key"]) != fold_key:
                    raise ValueError(f"Existing fit uses different inputs: {dest}")
            continue
        seed = cohort.spec["seed"] + (1000 * number if cohort.spec["mode"] == "cell-line" else 0)
        pred = np.full((len(test), len(genes)), np.nan, dtype="f4")
        truth = np.full_like(pred, np.nan)
        # Persist completed blocks so a long fold can resume after interruption.
        for start in range(0, len(genes), 32):
            stop = min(start + 32, len(genes))
            block = dest.parent / dest.stem / f"targets-{start:05d}.npz"
            if block.exists():
                with np.load(block, allow_pickle=False) as saved:
                    if str(saved["key"]) != fold_key:
                        raise ValueError(f"Existing target block uses different inputs: {block}")
                    pred[:, start:stop], truth[:, start:stop] = saved["pred"], saved["truth"]
                continue
            for j in range(start, stop):
                cal = protein_calibration(y[train, j], cohort.groups[train], own[train, j], cohort.spec["mode"])
                if cal is None:
                    continue
                obs, mu, sd = cal
                vectors = ctx.target(genes[j])
                x = np.column_stack((vectors[train[obs]], a[obs]))
                q = np.column_stack((vectors[test], b))
                ytrain = ((y[train[obs], j] - mu) / sd).astype("f4")
                result = predict_target(x, ytrain, q, checkpoint, seed, device)
                if result.shape != (len(test),) or not np.isfinite(result).all():
                    raise ValueError(f"Invalid prediction for {genes[j]} in fold {number}")
                pred[:, j] = result
                keep = evaluate[test, j]
                truth[keep, j] = (y[test[keep], j] - mu) / sd
            save_npz(block, key=fold_key, pred=pred[:, start:stop], truth=truth[:, start:stop])
            print(f"Fold {number}: {stop}/{len(genes)} target columns processed.", flush=True)
        save_npz(dest, pred=pred, truth=truth, samples=np.asarray(cohort.samples[test], dtype=str),
                 genes=np.array(genes), split=cohort.split_hash, key=fold_key, setup=identity)


def pool_oof(data, runs, output):
    cohort = Cohort(data)
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    genes, setup = None, None
    for number in range(1, 11):
        path = Path(runs) / f"fold-{number:02d}.npz"
        _, test = cohort.rows(number)
        with np.load(path, allow_pickle=False) as result:
            if str(result["split"]) != cohort.split_hash or list(result["samples"]) != list(cohort.samples[test]):
                raise ValueError(f"Test identities do not match the published split in {path}")
            if genes is None:
                genes, setup = result["genes"].tolist(), str(result["setup"])
                pred = np.full((len(cohort.samples), len(genes)), np.nan, dtype="f4")
                truth = np.full_like(pred, np.nan)
            if result["genes"].tolist() != genes or str(result["setup"]) != setup:
                raise ValueError("All folds must use the same targets and model configuration")
            pred[test], truth[test] = result["pred"], result["truth"]
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "pooled"
        stage.mkdir()
        for label, values in (("measured", truth), ("predicted", pred)):
            frame = pd.DataFrame(values, index=cohort.samples, columns=genes)
            frame.to_csv(stage / f"{label}.tsv.gz", sep="\t", na_rep="NA", index_label="sample_id",
                         float_format="%.9g", compression={"method":"gzip", "compresslevel":3})
        stage.rename(output)
    print(f"Saved paired out-of-fold tables for {len(cohort.samples)} profiles to {output}.", flush=True)
