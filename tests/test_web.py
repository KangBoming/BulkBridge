"""Regression checks for uploaded identifiers, units, and private browser jobs."""
from io import BytesIO, StringIO
import time

import numpy as np
import pandas as pd
import pytest

from bulkbridge.web_input import parse_query

GENES = ["ENSG00000100097", "ENSG00000172757"]


def test_upload_orientation_versions_and_units():
    wide = b"sample_id,ENSG00000100097.9,ENSG00000172757\n001,1,3\nB,7,15\n"
    tall = b"gene_id\t001\tB\nENSG00000100097\t1\t3\nENSG00000172757.1\t2\t4\n"
    tpm = parse_query(BytesIO(wide), "tpm", GENES, 2)
    logged = parse_query(BytesIO(tall), "log2p1-tpm", GENES, 2)
    assert list(tpm.index) == ["001", "B"]
    assert list(tpm.columns) == GENES
    np.testing.assert_allclose(tpm, logged, atol=1e-6)


@pytest.mark.parametrize("row", [
    "ENSG00000100097.1,2", "ENSG00000172757,-1", "ENSG00000172757,NA",
    "LGALS1,3", "ENSG00000172757,inf", "ENSG00000172757,3,4",
])
def test_invalid_or_sparse_input(row):
    matrix = f"gene,Sample\nENSG00000100097,1\n{row}\n"
    with pytest.raises(ValueError):
        parse_query(BytesIO(matrix.encode()), "tpm", GENES, 2)


def test_local_job_lifecycle():
    pytest.importorskip("flask")
    pytest.importorskip("waitress")
    from bulkbridge.web import create_app

    class Ref:
        key = "test"
        genes = [f"ENSG{i:011d}" for i in range(10000)]
        symbols = {"ENSG00000000000": "Test"}

        def summary(self):
            return {"id": self.key}

    def fixture_predict(ref, frame, targets, weights, progress):
        progress("Testing", 1)
        return {targets[0]: [-0.125, 0.5]}

    app = create_app([Ref()], None, "private-test", fixture_predict)
    client = app.test_client()
    auth = ("bulkbridge", "private-test")
    headers = {"X-BulkBridge": "1"}
    assert client.get("/api/config").status_code == 401
    assert client.post("/api/jobs", auth=auth).status_code == 403
    example = client.get("/api/example.tsv", auth=auth)
    result = client.post("/api/jobs", auth=auth, headers=headers, data={
        "file": (BytesIO(example.data), "example.tsv"), "reference": "test",
        "targets": "ENSG00000000000", "unit": "ln1p-tpm",
    })
    assert result.status_code == 202
    path = "/api/jobs/" + result.json["id"]
    for _ in range(50):
        job = client.get(path, auth=auth).json
        if job["status"] == "completed":
            break
        time.sleep(0.01)
    assert job["results"][0]["values"] == [-0.125, 0.5]
    response = client.get(path + "/predictions.tsv", auth=auth)
    assert "no-store" in response.headers["Cache-Control"]
    rows = pd.read_csv(StringIO(response.get_data(as_text=True)), sep="\t")
    assert rows.sample_id.tolist() == ["Example_1", "Example_2"]
    assert rows.predicted_protein_z.tolist() == [-0.125, 0.5]
    assert client.delete(path, auth=auth, headers=headers).status_code == 204
    assert client.get(path, auth=auth).status_code == 404
    assert client.get(path + "/predictions.tsv", auth=auth).status_code == 404
