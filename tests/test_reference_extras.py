"""CPU-only checks for reference discovery and the published protein score tables."""
import json
from pathlib import Path
import runpy

import numpy as np
import pandas as pd
import pytest

from bulkbridge.encoder import BULKFORMER_SHA256
from bulkbridge.preprocessing import protein_calibration
from bulkbridge.training import numeric_hash
from bulkbridge.web_inference import Reference


ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"


def make_reference(path, size, spec, *, replicate=False):
    """Build small, synthetic reference files accepted by the real cohort and context readers."""
    data = path / "data"
    context = path / "context"
    data.mkdir()
    context.mkdir()
    samples = [f"sample{i}" for i in range(size)]
    groups = samples.copy()
    if replicate:
        groups[10] = groups[0]  # Keep both profiles in fold 1.
    folds = np.arange(size) % 10 + 1
    pd.DataFrame({"sample_id": samples, "group_id": groups, "fold": folds}).to_csv(
        data / "folds.tsv", sep="\t", index=False)
    genes = [f"ENSG{i:011d}" for i in range(6)]
    symbols = ["ZETA", "ALPHA", "SPARSE", "CONSTANT", "TINY", "UNCACHED"]
    pd.DataFrame({"gene_id": genes, "symbol": symbols}).to_csv(
        data / "targets.tsv", sep="\t", index=False)
    (data / "targets.txt").write_text("\n".join(genes) + "\n")

    rna = pd.DataFrame(1.0, index=samples, columns=genes, dtype="f4")
    protein = pd.DataFrame(np.tile(np.arange(size), (6, 1)).T, index=samples, columns=genes, dtype="f4")
    minimum = max(20, int(np.ceil(0.8 * len(set(groups)))))
    # ALPHA is exactly at the identity cutoff. SPARSE has one fewer observed identity.
    protein.iloc[0, 1:3] = np.nan
    protein.iloc[minimum + 1:, 1] = np.nan
    protein.iloc[minimum:, 2] = np.nan
    protein[genes[3]] = 1.0
    protein[genes[4]] *= 1e-9
    for key, frame in (("protein", protein), ("rna", rna)):
        frame.to_csv(data / f"{key}.tsv.gz", sep="\t", na_rep="NA", float_format="%.9g")
        spec[key + "_sha256"] = numeric_hash(frame)
    (data / "dataset.json").write_text(json.dumps({"rank": 3, **spec}))
    cached = genes[:-1]
    (context / "axes.json").write_text(json.dumps({
        "samples": samples, "targets": cached, "encoder_sha256": BULKFORMER_SHA256,
    }))
    np.save(context / "context.npy", np.zeros((size, len(cached), 640), dtype="f4"))
    return protein, groups, cached


@pytest.mark.parametrize("size", [23, 26, 63])
def test_patient_support_matches_calibration(tmp_path, size):
    spec = {"cohort": "custom", "mode": "patient", "display_name": "Study A"}
    protein, groups, cached = make_reference(tmp_path, size, spec)
    expected = {gene for gene in cached if protein_calibration(
        protein[gene], groups, np.ones(size, dtype=bool), "patient") is not None}
    ref = Reference(tmp_path)
    assert set(ref.symbols) == expected
    assert ref.summary() == {
        "id": "custom", "name": "Study A", "samples": size, "rank": 3, "experimental": True,
        "targets": [{"id": cached[1], "symbol": "ALPHA"}, {"id": cached[0], "symbol": "ZETA"}],
    }


def test_patient_replicates_use_identity_cutoff(tmp_path):
    # The 26 profiles represent 25 patients. Twenty measurements suffice for ALPHA.
    spec = {"cohort": "fudan-icca", "mode": "patient"}
    _, _, cached = make_reference(tmp_path, 26, spec, replicate=True)
    ref = Reference(tmp_path)
    assert ref.symbols == {cached[0]: "ZETA", cached[1]: "ALPHA"}
    assert ref.summary()["name"] == "Fudan iCCA"
    assert ref.summary()["experimental"] is False


@pytest.mark.parametrize("spec", [
    {"cohort": "custom", "mode": "patient"},
    {"cohort": "custom", "mode": "patient", "display_name": ""},
    {"cohort": "custom", "mode": "patient", "display_name": "  "},
    {"cohort": "custom", "mode": "cell-line", "display_name": "Study A"},
])
def test_additional_references_require_named_patient_cohorts(tmp_path, spec):
    make_reference(tmp_path, 26, spec)
    with pytest.raises(ValueError, match="display name"):
        Reference(tmp_path)


def test_per_protein_scores_give_replicates_one_vote():
    build = runpy.run_path(str(BENCHMARKS / "per-protein/build.py"))
    y = np.array([-2., -2., 1., 3.])
    p = np.array([-1., -1., 2., 2.])
    r, q2 = build["scores"](y, p, np.array(["a", "a", "b", "c"]))
    assert r == pytest.approx(np.corrcoef(y[1:], p[1:])[0, 1])
    assert q2 == pytest.approx(1 - 3 / 14)


def test_web_oof_tables_match_protein_and_cohort_benchmarks():
    public = pd.read_table(BENCHMARKS / "per-protein/per-protein-oof.tsv")
    summary = pd.read_table(BENCHMARKS / "held-out-performance.tsv")
    static = ROOT / "src/bulkbridge/static"
    names = {"procan": "ProCan", "ccle": "CCLE", "fudan-icca": "Fudan iCCA"}
    assert set(public.cohort) == set(names)
    assert public.gene_id.str.fullmatch(r"ENSG\d{11}").all()
    assert public.protein_id.str.fullmatch(r"HGNC:\d+").all()
    assert not public.duplicated(["cohort", "protein_id"]).any()
    assert not public.isna().any().any()
    assert public.pearson_r.between(-1, 1).all()
    assert np.isfinite(public.q2).all() and (public.q2 <= 1).all()
    for key, name in names.items():
        expected = public.loc[public.cohort == key].set_index("gene_id", verify_integrity=True)
        web = pd.read_table(static / f"oof-{key}.tsv").set_index("gene_id", verify_integrity=True)
        pd.testing.assert_frame_equal(
            web.sort_index(), expected[["n", "pearson_r", "q2", "symbol"]].sort_index(), check_exact=True)
        cohort = summary.loc[(summary.method == "BulkBridge") & (summary.source == name)].set_index("metric")
        assert cohort.proteins.eq(len(web)).all()
        assert web.n.between(20, cohort.loc["Pearson r", "identities"]).all()
        for field, metric in (("pearson_r", "Pearson r"), ("q2", "Q2")):
            assert web[field].mean() == pytest.approx(cohort.loc[metric, "estimate"], rel=0, abs=1e-10)
