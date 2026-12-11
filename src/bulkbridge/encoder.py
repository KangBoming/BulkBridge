"""Extract sample-specific encodings using the public BulkFormer-147M implementation."""
import csv
import hashlib
import importlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np


BULKFORMER_SHA256 = "07b69eed9b74154bf6f98a5632f0b8b685124e90bea32b795f73d9e23d9e9f3f"
TABPFN_SHA256 = "ece4d67eadfea42eb0e610df5189bea60cb7f31073d81e9c7a019b76eacf0be3"


def verify_checkpoint(path, expected):
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise ValueError(f"Checkpoint {Path(path).name} differs from the published configuration")


def encoder_assets(source, weights):
    import torch
    from torch_sparse import SparseTensor
    source = Path(source).resolve()
    verify_checkpoint(weights, BULKFORMER_SHA256)
    sys.path.insert(0, str(source))
    native = importlib.import_module("utils.BulkFormer")
    config = importlib.import_module("model.config")
    if Path(native.__file__).resolve() != source / "utils/BulkFormer.py" or Path(config.__file__).resolve() != source / "model/config.py":
        raise RuntimeError("A different BulkFormer package was imported. Use a fresh process.")
    with (source / "data/bulkformer_gene_info.csv").open() as f:
        vocab = [row["ensg_id"] for row in csv.DictReader(f)]
    if len(vocab) != 20010 or len(set(vocab)) != len(vocab):
        raise ValueError("Expected the original 20,010-gene vocabulary")
    edge = torch.load(source / "data/G_tcga.pt", map_location="cpu", weights_only=True)
    strength = torch.load(source / "data/G_tcga_weight.pt", map_location="cpu", weights_only=True)
    graph = SparseTensor(row=edge[1], col=edge[0], value=strength, sparse_sizes=(len(vocab), len(vocab))).t().to("cuda")
    params = dict(config.model_params, graph=graph, gene_emb=None)
    model = native.BulkFormer(**params)
    state = torch.load(weights, map_location="cpu", weights_only=True, mmap=True)
    state = state.get("model_state_dict", state)
    model.load_state_dict({k.removeprefix("module."): v for k, v in state.items()}, strict=True)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    return model.eval().requires_grad_(False).cuda(), vocab


def encode(rna, targets, source, weights, destination):
    import torch
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    model, vocab = encoder_assets(source, weights)
    position = {gene: i for i, gene in enumerate(vocab)}
    if not targets or len(targets) != len(set(targets)) or any(g not in position for g in targets):
        raise ValueError("Provide a unique list of target Ensembl gene IDs in the encoder vocabulary")
    selection = torch.as_tensor([position[g] for g in targets], dtype=torch.int64, device="cuda")
    aligned = rna.reindex(columns=vocab)
    if not aligned.notna().any(axis=1).all():
        raise ValueError("A sample has no RNA identifiers in the encoder vocabulary")
    with TemporaryDirectory(dir=destination.parent) as temp:
        stage = Path(temp) / "context"
        stage.mkdir()
        data = np.lib.format.open_memmap(stage / "context.npy", mode="w+", dtype="float32",
                                         shape=(len(rna), len(targets), 640))
        with torch.inference_mode():
            for i, row in enumerate(aligned.to_numpy(dtype="f4")):
                x = torch.from_numpy(np.where(np.isfinite(row), row, -10)[None, :]).cuda()
                tokens = model(x, mask_prob=None, output_expr=False)
                result = tokens[0].index_select(0, selection)[:, :640].float().cpu().numpy()
                if not np.isfinite(result).all():
                    raise ValueError(f"Nonfinite encoding for {rna.index[i]}")
                data[i] = result
        data.flush()
        del data
        (stage / "axes.json").write_text(json.dumps({"samples":list(rna.index), "targets":list(targets),
                                                      "encoder_sha256":BULKFORMER_SHA256}))
        stage.rename(destination)


class Context:
    def __init__(self, source, samples):
        path = Path(source)
        meta = json.loads((path / "axes.json").read_text())
        if meta["samples"] != list(samples) or meta.get("encoder_sha256") != BULKFORMER_SHA256:
            raise ValueError("Context sample order or encoder checkpoint does not match")
        self.data = np.load(path / "context.npy", mmap_mode="r", allow_pickle=False)
        self.index = {g: i for i, g in enumerate(meta["targets"])}
        if len(self.index) != len(meta["targets"]) or self.data.shape != (len(samples),len(self.index),640):
            raise ValueError("Context array and its axes disagree")

    def target(self, gene):
        values = self.data[:, self.index[gene], :]
        if not np.isfinite(values).all():
            raise ValueError(f"Nonfinite contextual representation for {gene}")
        return values
