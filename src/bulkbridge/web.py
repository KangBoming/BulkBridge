"""Personal, loopback-only browser UI for research with a local BulkBridge installation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from io import StringIO
import os
from pathlib import Path
import secrets
import sys
from threading import Lock, Timer
from time import monotonic

from flask import Flask, Response, jsonify, request
from waitress import serve
from werkzeug.exceptions import HTTPException

from .encoder import BULKFORMER_SHA256, TABPFN_SHA256, verify_checkpoint
from .web_inference import Reference, run_inference
from .web_input import MAX_MB, MAX_SAMPLES, MAX_TARGETS, MIN_GENES, example_tsv, parse_query

RETENTION_MINUTES = 24 * 60
MAX_ACTIVE = 4
MAX_FULL = 2


class JobCancelled(Exception):
    """The job was removed while the worker was processing it."""


def results_tsv(job):
    out = StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["reference", "sample_id", "matched_genes", "gene_id", "symbol", "predicted_protein_z"])
    for i, sample in enumerate(job["samples"]):
        for item in job["results"]:
            writer.writerow([job["reference"], sample, job["matched_genes"][i],
                             item["id"], item["symbol"], item["values"][i]])
    return out.getvalue()


def attachment(content, name):
    return Response(content, mimetype="text/tab-separated-values",
                    headers={"Content-Disposition": f'attachment; filename="{name}.tsv"'})


def create_app(references, weights, password, inference=run_inference, *, separate_full_queue=False):
    app = Flask(__name__)
    app.config.update(MAX_CONTENT_LENGTH=MAX_MB * 1024**2 + 65536, MAX_FORM_PARTS=8,
                      TRUSTED_HOSTS=["localhost", "127.0.0.1"])
    index = {ref.key: ref for ref in references}
    if not index or len(index) != len(references) or not password:
        raise ValueError("Use distinct reference cohorts and a nonempty password.")
    config = dict(references=[r.summary() for r in references], max_samples=MAX_SAMPLES,
                  max_targets=MAX_TARGETS, max_mb=MAX_MB, min_genes=MIN_GENES,
                  retention_minutes=RETENTION_MINUTES, full_panel=True)
    example = example_tsv(references[0].genes)
    queue = ThreadPoolExecutor(max_workers=1)
    # Keep small queries responsive on large GPUs. On personal GPUs serialize both modes.
    full_queue = ThreadPoolExecutor(max_workers=1) if separate_full_queue else queue
    lock = Lock()
    jobs = {}
    expiry = {}
    futures = {}

    @app.before_request
    def authorize():
        auth = request.authorization
        if (not auth or auth.type != "basic" or auth.username != "bulkbridge" or
                not secrets.compare_digest((auth.password or "").encode(), password.encode())):
            return Response("Sign in to your local research session.", 401,
                            headers={"WWW-Authenticate": 'Basic realm="BulkBridge"'})
        if request.method in ("POST", "DELETE") and request.headers.get("X-BulkBridge") != "1":
            return jsonify(detail="Submit this request from the BulkBridge page."), 403

    @app.after_request
    def private_response(response):
        response.headers.update({
            "Cache-Control": "no-store",
            "X-Content-Type-Options": "nosniff",
            "Referrer-Policy": "no-referrer",
            "Content-Security-Policy": "default-src 'self'; frame-ancestors 'none'; "
                                       "base-uri 'none'; object-src 'none'; form-action 'self'",
        })
        return response

    @app.errorhandler(HTTPException)
    def client_error(error):
        return jsonify(detail=error.description), error.code

    @app.get("/")
    def home():
        return app.send_static_file("index.html")

    @app.get("/api/config")
    def configuration():
        return jsonify(config)

    @app.get("/api/example.tsv")
    def download_example():
        return attachment(example, "bulkbridge-example")

    def expire():
        now = monotonic()
        with lock:
            for key in [k for k, deadline in expiry.items() if deadline <= now]:
                expiry.pop(key)
                jobs.pop(key, None)
            if expiry:
                schedule_expiry()

    def schedule_expiry():
        # A single timer also removes results when the service is idle.
        timer = Timer(max(0, min(expiry.values()) - monotonic()), expire)
        timer.daemon = True
        timer.start()

    def process(key, reference, query, targets):
        def progress(message, count):
            with lock:
                if key not in jobs:
                    raise JobCancelled
                jobs[key].update(status="running", message=message, completed=count)

        try:
            progress("Preparing the reference", 0)
            values = inference(reference, query, targets, weights, progress)
            if set(values) != set(targets) or any(len(values[g]) != len(query) for g in targets):
                raise ValueError("Incomplete target or sample coverage")
            results = [{"id": gene, "symbol": reference.symbols[gene], "values": values[gene]}
                       for gene in targets]
            with lock:
                if key in jobs:
                    jobs[key].update(status="completed", message="Predictions ready",
                                     completed=len(targets), results=results)
        except JobCancelled:
            return
        except Exception:
            app.logger.exception("BulkBridge prediction failed")
            with lock:
                if key in jobs:
                    jobs[key].update(status="failed", message="Prediction failed. Check the local GPU and session log.")
        finally:
            with lock:
                futures.pop(key, None)
                if key in jobs:
                    first = not expiry
                    expiry[key] = monotonic() + RETENTION_MINUTES * 60
                    if first:
                        schedule_expiry()

    @app.post("/api/jobs")
    def submit():
        if request.form.get("platform", "bulk-rna-seq") != "bulk-rna-seq":
            return jsonify(detail="Use human bulk RNA-seq only. Microarray measurements are unsupported."), 400
        ref = index.get(request.form.get("reference"))
        if not ref:
            return jsonify(detail="Select a reference cohort."), 400
        selection = request.form.get("targets", "")
        full = selection == "all"
        targets = list(ref.symbols) if full else selection.split(",")
        if (not targets or (not full and len(targets) > MAX_TARGETS) or len(targets) != len(set(targets)) or
                any(gene not in ref.symbols for gene in targets)):
            return jsonify(detail=f"Select 1 to {MAX_TARGETS} distinct proteins or the full reference panel."), 400
        upload = request.files.get("file")
        if not upload or Path(upload.filename).suffix.lower() not in {".csv", ".tsv"}:
            return jsonify(detail="Choose a CSV or TSV matrix."), 400
        if upload.stream.seek(0, os.SEEK_END) > MAX_MB * 1024**2:
            return jsonify(detail=f"The upload exceeds {MAX_MB} MB."), 413
        upload.stream.seek(0)
        try:
            query = parse_query(upload.stream, request.form.get("unit"), ref.genes)
        except (csv.Error, UnicodeError):
            return jsonify(detail="Use a UTF-8 CSV or TSV matrix with consistent delimiters."), 400
        except ValueError as error:
            return jsonify(detail=str(error)), 400
        key = secrets.token_urlsafe(24)
        with lock:
            active = [j for j in jobs.values() if j["status"] in {"queued", "running"}]
            if len(active) >= MAX_ACTIVE or (full and sum(j["full_panel"] for j in active) >= MAX_FULL):
                return jsonify(detail="The GPU queue is full. Retry after a prediction finishes."), 429
            jobs[key] = dict(status="queued", message="Waiting for the GPU worker", total=len(targets),
                             full_panel=full,
                             completed=0, samples=query.index.tolist(), reference=ref.key,
                             matched_genes=query.notna().sum(axis=1).tolist())
            executor = full_queue if full else queue
            futures[key] = executor.submit(process, key, ref, query, targets)
        return jsonify(id=key, reference=ref.key, total=len(targets), full_panel=full), 202

    @app.route("/api/jobs/<key>", methods=["GET", "DELETE"])
    def job_status(key):
        with lock:
            if key not in jobs:
                return jsonify(detail="This result has expired or was deleted."), 404
            if request.method == "DELETE":
                future = futures.pop(key, None)
                if future:
                    future.cancel()
                # Let the existing timer clear this deadline.
                del jobs[key]
                return Response(status=204)
            return jsonify(jobs[key])

    @app.get("/api/jobs/<key>/predictions.tsv")
    def download(key):
        with lock:
            job = jobs.get(key)
            if not job:
                return jsonify(detail="This result has expired or was deleted."), 404
            if job["status"] != "completed":
                return jsonify(detail="The prediction is not available."), 409
            return attachment(results_tsv(job), f"bulkbridge-{job['reference']}")

    return app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="append", type=Path, required=True,
                        help="Directory with data/ and context/ from the training tutorial. Repeat for more cohorts.")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--password-file", type=Path, required=True, help="Private file containing your local password")
    parser.add_argument("--pca-python", default=sys.executable, help="Optional Python executable with CuPy and cuML")
    parser.add_argument("--separate-full-queue", action="store_true",
                        help="Allow one full-panel job and one selected-panel job on the GPU at once")
    args = parser.parse_args()
    if args.password_file.stat().st_mode & 0o077:
        parser.error("The password file must be private (chmod 600).")
    password = args.password_file.read_text().strip()
    if len(password) < 16 or not password.isascii():
        parser.error("Choose a password with at least 16 ASCII characters.")
    keys = ("BULKFORMER_SOURCE", "BULKFORMER_WEIGHTS", "TABPFN_WEIGHTS")
    for key in keys:
        if not os.environ.get(key):
            parser.error(f"Set {key} as described in docs/inference.md.")
    os.environ["TABPFN_DISABLE_TELEMETRY"] = "1"
    weights = tuple(os.environ[k] for k in keys) + (args.pca_python,)
    verify_checkpoint(weights[1], BULKFORMER_SHA256)
    verify_checkpoint(weights[2], TABPFN_SHA256)
    references = []
    for path in args.reference:
        ref = Reference(path.resolve())
        references.append(ref)
        print(f"Loaded {ref.name}: {ref.size} profiles, {len(ref.symbols)} eligible proteins.", flush=True)
    app = create_app(references, weights, password, separate_full_queue=args.separate_full_queue)
    print(f"Open http://127.0.0.1:{args.port} as bulkbridge with the password in {args.password_file}.", flush=True)
    serve(app, host="127.0.0.1", port=args.port, threads=4, max_request_body_size=(MAX_MB + 1) * 1024**2)


if __name__ == "__main__":
    main()
