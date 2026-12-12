"""Full-panel selection, cancellation and normalization use synthetic profiles."""
from io import BytesIO
from threading import Event
import csv
import time

import numpy as np
import pandas as pd
import pytest

from bulkbridge.preprocessing import read_rna
from bulkbridge.web_input import LENGTH_FILE

pytest.importorskip("flask")
pytest.importorskip("waitress")
from bulkbridge.web import create_app

AUTH = ("bulkbridge", "test-only")
HEADERS = {"X-BulkBridge": "1"}


class TestReference:
    key = "synthetic"
    genes = pd.read_csv(LENGTH_FILE, sep="\t").gene_id.tolist()
    symbols = {g: f"protein-{i}" for i, g in enumerate(genes[:7895])}

    def summary(self):
        return {"id": self.key}


def submit(client, targets, platform="bulk-rna-seq"):
    mat = client.get("/api/example.tsv", auth=AUTH).data
    return client.post("/api/jobs", auth=AUTH, headers=HEADERS, data={
        "reference": "synthetic", "platform": platform, "targets": targets, "unit": "ln1p-tpm",
        "file": (BytesIO(mat), "test.tsv")})


def wait(client, path):
    for _ in range(150):
        job = client.get(path, auth=AUTH).json
        if job["status"] in ("completed", "failed"):
            return job
        time.sleep(0.01)
    pytest.fail("Test job did not finish")


def test_full_and_selected_with_complete_export():
    ref = TestReference()

    def predict(r, query, targets, weights, progress):
        return {gene: [i / 1000, -i / 1000] for i, gene in enumerate(targets)}

    client = create_app([ref], None, "test-only", predict).test_client()
    assert client.get("/api/config", auth=AUTH).json["retention_minutes"] == 1440
    assert submit(client, "all", "microarray").status_code == 400
    assert submit(client, ",".join(ref.genes[:33])).status_code == 400
    for selector, size in (("all", 7895), (",".join(ref.genes[:32]), 32)):
        result = submit(client, selector)
        assert result.status_code == 202
        assert result.json["full_panel"] == (selector == "all")
        path = "/api/jobs/" + result.json["id"]
        job = wait(client, path)
        assert job["status"] == "completed"
        assert job["completed"] == job["total"] == len(job["results"]) == size
        response = client.get(path + "/predictions.tsv", auth=AUTH)
        rows = list(csv.DictReader(response.get_data(as_text=True).splitlines(), delimiter="\t"))
        assert len(rows) == 2 * size
        assert [row["gene_id"] for row in rows] == ref.genes[:size] * 2
        assert client.delete(path, auth=AUTH, headers=HEADERS).status_code == 204
        assert client.get(path, auth=AUTH).status_code == 404


def test_short_jobs_and_cancellation():
    ref = TestReference()
    running, release, saw_cancel = Event(), Event(), Event()

    def predict(r, query, targets, weights, progress):
        if len(targets) > 32:
            running.set()
            assert release.wait(20)
            try:
                progress("testing", 1)
            finally:
                saw_cancel.set()
        return {g: [0, 1] for g in targets}

    client = create_app([ref], None, "test-only", predict, separate_full_queue=True).test_client()
    try:
        path = "/api/jobs/" + submit(client, "all").json["id"]
        assert running.wait(10)
        short = submit(client, ref.genes[0])
        assert wait(client, "/api/jobs/" + short.json["id"])["status"] == "completed"
        queued = "/api/jobs/" + submit(client, "all").json["id"]
        assert submit(client, "all").status_code == 429
        for url in [queued, path]:
            assert client.delete(url, auth=AUTH, headers=HEADERS).status_code == 204
            assert client.get(url, auth=AUTH).status_code == 404
    finally:
        release.set()
    assert saw_cancel.wait(10)


def test_cli_counts_version_suffixes_and_duplicate_genes(tmp_path):
    genes = TestReference.genes
    assert len(genes) == 19973
    src = tmp_path / "counts.tsv"
    pd.DataFrame([np.arange(len(genes))], index=["sample"],
                 columns=[g + ".3" for g in genes]).to_csv(src, sep="\t")
    out = read_rna(src, "counts")
    assert out.columns.tolist() == genes
    np.testing.assert_allclose(np.expm1(out).sum(axis=1), 1e6, rtol=1e-6)
    src.write_text(src.read_text().replace(genes[1] + ".3", genes[0] + ".4"))
    with pytest.raises(ValueError, match="unique"):
        read_rna(src, "counts")
