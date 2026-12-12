"""Reference-axis normalization of raw and length-normalized RNA uploads."""
from io import BytesIO

import numpy as np
import pandas as pd
import pytest

from bulkbridge import web_input


GENES = [f"ENSG{i:011d}" for i in range(1, 5)]


@pytest.fixture
def lengths(tmp_path, monkeypatch):
    path = tmp_path / "gene_lengths.tsv.gz"
    ref = pd.DataFrame({"gene_id": GENES, "length_kb": [2.5, 0.5, 1.25, 4.0]})
    ref.to_csv(path, sep="\t", index=False)
    monkeypatch.setattr(web_input, "LENGTH_FILE", path)
    return ref.length_kb.to_numpy()


def test_counts_training_scale_and_axis(lengths):
    matrix = (f"gene_id\tS1\tS2\n{GENES[2]}\t10.25\t\n{GENES[0]}.8\t2000001\t0\n"
              f"{GENES[1]}\t3.5\t6\nENSG00000100097\t1e8\t9\n")
    actual = web_input.parse_query(BytesIO(matrix.encode()), "counts", GENES, minimum=2)
    raw = pd.DataFrame([[2000001, 3.5, 10.25, np.nan], [0, 6, np.nan, np.nan]],
                       index=["S1", "S2"], columns=GENES)
    rates = raw.to_numpy() / lengths
    expected = np.log1p(rates * 1e6 / np.nansum(rates, axis=1, keepdims=True)).astype("f4")
    assert list(actual.columns) == GENES
    assert list(actual.index) == ["S1", "S2"]
    assert actual.to_numpy().dtype == np.float32
    np.testing.assert_array_equal(actual, expected)
    from_cli = web_input.normalize_reference_rna(raw, "counts", minimum=2)
    np.testing.assert_array_equal(from_cli, expected)


@pytest.mark.parametrize("unit", ["rpkm", "fpkm"])
def test_pre_normalized_rates_need_no_lengths_or_extra_genes(unit, monkeypatch, tmp_path):
    monkeypatch.setattr(web_input, "LENGTH_FILE", tmp_path / "absent.tsv.gz")
    matrix = (f"id,{GENES[0]},{GENES[1]},{GENES[2]},ENSG00000100097\n"
              "A,2,3,5,100000\nB,3,NA,1,123456\n")
    actual = web_input.parse_query(BytesIO(matrix.encode()), unit, GENES, minimum=2)
    expected = [[2e5, 3e5, 5e5, np.nan], [7.5e5, np.nan, 2.5e5, np.nan]]
    np.testing.assert_array_equal(actual, np.log1p(expected).astype("f4"))


def test_invalid_gene_lengths_are_missing_even_for_zero_counts(lengths):
    frame = pd.DataFrame({"gene_id": GENES[:3], "length_kb": [2.5, 0.5, 0]})
    frame.to_csv(web_input.LENGTH_FILE, sep="\t", index=False)
    raw = pd.DataFrame([[10, 1, 0, 8]], columns=GENES)
    actual = web_input.normalize_reference_rna(raw, "counts", GENES, minimum=2)
    np.testing.assert_array_equal(actual.isna(), [[False, False, True, True]])
    with pytest.raises(ValueError, match="valid gene lengths"):
        web_input.normalize_reference_rna(raw, "counts", GENES, minimum=3)


def test_transcriptome_wide_matrix_counts_only_measured_reference_genes(tmp_path, monkeypatch):
    genes = [f"ENSG{i:011d}" for i in range(60000)]
    panel = genes[:10001]
    path = tmp_path / "gene_lengths.tsv.gz"
    pd.DataFrame({"gene_id": panel, "length_kb": 2.0}).to_csv(path, sep="\t", index=False)
    monkeypatch.setattr(web_input, "LENGTH_FILE", path)
    rows = [f"{g},{i}" for i, g in enumerate(genes)]
    rows[0] = f"{genes[0]},NA"
    payload = ("gene_id,A\n" + "\n".join(rows)).encode()
    actual = web_input.parse_query(BytesIO(payload), "counts", panel)
    assert actual.shape == (1, 10001)
    assert actual.notna().sum(axis=1).item() == 10000
    np.testing.assert_allclose(np.expm1(actual).sum(axis=1), [1e6], rtol=1e-6)
    with pytest.raises(ValueError, match="9,999"):
        web_input.parse_query(BytesIO(payload), "counts", panel[:-1])


@pytest.mark.parametrize("unit,values,reason", [
    ("counts", "0,0", "positive"),
    ("counts", "5,1", "variation"),
    ("rpkm", "1,1", "variation"),
    ("fpkm", "5,NA", "measured reference"),
    ("counts", "inf,1", "outside"),
    ("fpkm", "-1,2", "outside"),
    ("microarray", "1,2", "Choose TPM"),
])
def test_reject_invalid_input(lengths, unit, values, reason):
    raw = f"id,{GENES[0]},{GENES[1]}\nsample,{values}\n"
    with pytest.raises(ValueError, match=reason):
        web_input.parse_query(BytesIO(raw.encode()), unit, GENES, minimum=2)


@pytest.mark.parametrize("unit,values", [
    ("tpm", "1,3"), ("log2p1-tpm", "1,2"), ("ln1p-tpm", "0.69314718,1.38629436"),
])
def test_legacy_tpm_inputs_preserve_original_scale(unit, values):
    raw = f"id,{GENES[0]},{GENES[1]}\nsample,{values}\n"
    actual = web_input.parse_query(BytesIO(raw.encode()), unit, GENES, minimum=2)
    np.testing.assert_allclose(actual, np.log1p([[1, 3]]), atol=1e-6)
