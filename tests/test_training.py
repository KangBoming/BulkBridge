import json

import numpy as np
import pandas as pd
import pytest

from bulkbridge.training import Cohort, fold_pca, numeric_hash, pool_oof


def make_cohort(path):
    rng = np.random.default_rng(42)
    samples = [f"s{i:02d}" for i in range(40)]
    rna = pd.DataFrame(rng.random((40, 8)).astype("f4"), index=samples)
    fold = np.tile(np.arange(1, 11), 4)
    pd.DataFrame({"sample_id": samples, "group_id": samples, "fold": fold}).to_csv(
        path / "folds.tsv", sep="\t", index=False)
    rna.to_csv(path / "rna.tsv.gz", sep="\t", float_format="%.9g")
    (path / "targets.txt").write_text("g\n")
    (path / "dataset.json").write_text(json.dumps({"rna_sha256": numeric_hash(rna), "mode":"cell-line","rank":3}))
    return rna, fold


def test_fold_pca_uses_training_rows_only(tmp_path):
    rna, fold = make_cohort(tmp_path)
    fold_pca(tmp_path, tmp_path / "first", 1, "numpy")
    rna.loc[fold == 1] += 1000
    rna.to_csv(tmp_path / "rna.tsv.gz", sep="\t", float_format="%.9g")
    info = json.loads((tmp_path / "dataset.json").read_text())
    info["rna_sha256"] = numeric_hash(rna)
    (tmp_path / "dataset.json").write_text(json.dumps(info))
    with pytest.raises(ValueError, match="PCA input"):
        fold_pca(tmp_path, tmp_path / "first", 1, "numpy")
    fold_pca(tmp_path, tmp_path / "second", 1, "numpy")
    with np.load(tmp_path / "first/fold-01.npz") as a, np.load(tmp_path / "second/fold-01.npz") as b:
        np.testing.assert_array_equal(a["reference"], b["reference"])
        assert not np.allclose(a["heldout"], b["heldout"])


def test_refuse_split_identity_and_incomplete_oof(tmp_path):
    make_cohort(tmp_path)
    with pytest.raises(FileNotFoundError):
        pool_oof(tmp_path, tmp_path / "missing-fits", tmp_path / "out")
    assert not (tmp_path / "out").exists()
    table = pd.read_table(tmp_path / "folds.tsv")
    table.loc[1, "group_id"] = table.loc[0, "group_id"]
    table.to_csv(tmp_path / "folds.tsv", sep="\t", index=False)
    with pytest.raises(ValueError, match="keep every identity"):
        Cohort(tmp_path)
