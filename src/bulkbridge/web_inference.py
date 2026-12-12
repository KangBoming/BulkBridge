"""Single-user inference on the released paired references."""
import multiprocessing
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import traceback

import numpy as np
import pandas as pd

from .encoder import Context, encode
from .predict import predict
from .preprocessing import protein_calibration
from .training import Cohort


REFERENCE_NAMES = {"procan": "ProCan", "ccle": "CCLE", "fudan-icca": "Fudan iCCA"}


class Reference:
    """Expose only proteins supported by this full reference and its context cache."""

    def __init__(self, path):
        self.path = Path(path)
        cohort = Cohort(self.path / "data")
        self.key = cohort.spec["cohort"]
        self.experimental = self.key not in REFERENCE_NAMES
        display_name = cohort.spec.get("display_name")
        if self.experimental and (cohort.spec["mode"] != "patient" or
                                  not isinstance(display_name, str) or not display_name.strip()):
            raise ValueError("Additional patient references require a display name.")
        self.name = display_name.strip() if self.experimental else REFERENCE_NAMES[self.key]
        self.rank = cohort.spec["rank"]
        self.size = len(cohort.samples)
        rna, protein = cohort.matrix("rna"), cohort.matrix("protein")
        self.genes = rna.columns.tolist()
        context = Context(self.path / "context", cohort.samples)
        targets = pd.read_csv(cohort.path / "targets.tsv", sep="\t", keep_default_na=False)
        if list(protein) != cohort.targets or targets.gene_id.tolist() != cohort.targets:
            raise ValueError("The reference target axes disagree.")
        self.symbols = {}
        if cohort.spec["mode"] == "patient" and len(set(cohort.groups)) == self.size:
            # With one observation per patient all group weights are identical.
            values = protein.to_numpy(dtype=np.float64, copy=True)
            values[~np.isfinite(values)] = np.nan
            eligible = np.isfinite(values).sum(axis=0) >= max(20, np.ceil(0.8 * self.size))
            eligible[eligible] = np.nanstd(values[:, eligible], axis=0) > 1e-6
            self.symbols = {g: s for g, s, ok in zip(targets.gene_id, targets.symbol, eligible)
                            if ok and g in context.index}
        else:
            for gene, symbol in zip(targets.gene_id, targets.symbol):
                if gene not in context.index:
                    continue
                support = protein_calibration(protein[gene], cohort.groups, rna[gene].notna(), cohort.spec["mode"])
                if support is not None:
                    self.symbols[gene] = symbol
        if not self.symbols:
            raise ValueError("No eligible targets in the reference cache.")

    def summary(self):
        targets = [{"id": gene, "symbol": symbol} for gene, symbol in self.symbols.items()]
        return {"id": self.key, "name": self.name, "samples": self.size, "rank": self.rank,
                "experimental": self.experimental,
                "targets": sorted(targets, key=lambda item: item["symbol"])}


def _worker(pipe, base, query, targets, weights, work):
    """Give each run its own CUDA context so idle sessions hold no GPU memory."""
    try:
        source, bulkformer, tabpfn, pca_python = weights
        cohort = Cohort(base / "data")
        query.index = [f"query_{i}" for i in range(len(query))]
        path = work / "query.tsv"
        query.to_csv(path, sep="\t", na_rep="NA", index_label="sample_id")
        projection = work / "projection.npz"
        pipe.send(("progress", "Projecting RNA onto the reference components", 0))
        subprocess.run([
            pca_python, "-m", "bulkbridge.cli", "project", "--backend", "cuda",
            "--reference-rna", cohort.path / "rna.tsv.gz", "--query-rna", path,
            "--groups", cohort.path / "groups.tsv", "--mode", cohort.spec["mode"],
            "--rank", str(cohort.spec["rank"]), "--out", projection,
        ], check=True, timeout=600)
        pipe.send(("progress", "Encoding RNA with BulkFormer", 0))
        encode(query, targets, source, bulkformer, work / "context")
        message = "Estimating relative abundance with TabPFN"
        pipe.send(("progress", message, 0))
        output = predict(
            cohort.matrix("rna"), query, cohort.matrix("protein")[targets], cohort.groups,
            base / "context", work / "context", projection, tabpfn, cohort.spec["seed"], "cuda",
            progress=lambda n: pipe.send(("progress", message, n)),
        )
        if not np.isfinite(output.to_numpy()).all():
            raise ValueError("Incomplete protein predictions.")
        pipe.send(("result", output.to_dict(orient="list")))
    except Exception:
        traceback.print_exc()
        pipe.send(("failed",))
    finally:
        pipe.close()


def run_inference(reference, query, targets, weights, progress):
    ctx = multiprocessing.get_context("spawn")
    receive, send = ctx.Pipe(duplex=False)
    with TemporaryDirectory(prefix="bulkbridge-") as directory, receive, send:
        worker = ctx.Process(target=_worker, args=(
            send, reference.path, query, targets, weights, Path(directory)))
        worker.start()
        send.close()
        try:
            while receive.poll(1200):
                update = receive.recv()
                if update[0] == "progress":
                    progress(update[1], update[2])
                elif update[0] == "result":
                    return update[1]
                else:
                    raise RuntimeError("Prediction worker failed")
            raise TimeoutError("Prediction worker stopped responding")
        finally:
            worker.join(timeout=5)
            if worker.is_alive():
                worker.terminate()
                worker.join()
            worker.close()
