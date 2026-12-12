"""Build per-protein performance summaries from three full-panel BulkBridge OOF runs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from bulkbridge.preprocessing import group_weights, read_matrix
from bulkbridge.training import Cohort


# Number of profiles, biological identities, tested proteins and PCA components.
DESIGN = {
    "procan": (944, 944, 4187, 192),
    "ccle": (374, 367, 7960, 192),
    "fudan-icca": (208, 208, 5612, 186),
}
COLUMNS = ["cohort", "gene_id", "symbol", "protein_id", "n", "pearson_r", "q2"]


def targets_for_run(cohort, name):
    labels = pd.read_table(cohort.path / "targets.tsv", keep_default_na=False)
    if labels.gene_id.tolist() != cohort.targets or not labels.protein_id.is_unique:
        raise ValueError(f"Inconsistent gene-to-protein mapping for {name}")
    with np.load(cohort.path / "score-mask.npz", allow_pickle=False) as data:
        if list(data["samples"]) != list(cohort.samples) or list(data["genes"]) != cohort.targets:
            raise ValueError(f"Score mask axes differ for {name}")
        mask = data["score"].astype(bool)
    keep = mask.any(axis=0)
    design = len(cohort.samples), len(set(cohort.groups)), int(keep.sum()), cohort.spec["rank"]
    if cohort.spec["cohort"] != name or design != DESIGN[name]:
        raise ValueError(f"Unexpected cohort, panel size or PCA rank for {name}")
    if not np.array_equal(labels.in_scoring_panel, keep):
        raise ValueError(f"Scoring panel differs from the registered mask for {name}")
    return labels.loc[keep].reset_index(drop=True), mask[:, keep]


def scores(y, pred, group_ids):
    # Each biological identity has unit total weight for this protein.
    w = group_weights(group_ids)
    a = y - np.average(y, weights=w)
    b = pred - np.average(pred, weights=w)
    denom = np.sqrt(np.sum(w * a**2) * np.sum(w * b**2))
    baseline = np.sum(w * y**2)
    if denom <= 0 or baseline <= 0:
        raise ValueError("Undefined score on the registered panel")
    return np.sum(w * a * b) / denom, 1 - np.sum(w * (y - pred)**2) / baseline


def summarize(name, cohort, measured, predicted):
    labels, mask = targets_for_run(cohort, name)
    frames = []
    for matrix in (measured, predicted):
        if not matrix.index.equals(cohort.samples) or list(matrix.columns) != cohort.targets:
            raise ValueError(f"Expected pooled, full-panel matrices in the original order for {name}")
        values = matrix[labels.gene_id].to_numpy(dtype=np.float64)
        if not np.isfinite(values[mask]).all():
            raise ValueError(f"Missing observations in the common evaluation mask for {name}")
        frames.append(values)
    y, p = frames
    rows = []
    for j, keep in enumerate(mask.T):
        groups = cohort.groups[keep]
        n = len(set(groups))
        if n < 20:
            raise ValueError("Too few measured identities for a registered protein")
        r, q2 = scores(y[keep, j], p[keep, j], groups)
        rows.append((n, r, q2))
    labels["cohort"] = name
    labels[["n", "pearson_r", "q2"]] = pd.DataFrame(rows)
    return labels[COLUMNS]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--out", type=Path, default=Path("per-protein-oof.tsv"))
    args = parser.parse_args()
    tables = []
    for name in DESIGN:
        run = args.work / name
        cohort = Cohort(run / "data")
        y = read_matrix(run / "oof/measured.tsv.gz")
        p = read_matrix(run / "oof/predicted.tsv.gz")
        table = summarize(name, cohort, y, p)
        print(name, len(table), table[["pearson_r", "q2"]].mean().to_dict())
        tables.append(table)
    pd.concat(tables).to_csv(args.out, sep="\t", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
