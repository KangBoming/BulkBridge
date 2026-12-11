"""Build the published BulkBridge training tables from a cohort bundle and versioned sources."""
import argparse
import hashlib
import http.client
import json
import shutil
import subprocess
import tempfile
import urllib.request
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
SOURCES = json.loads((ROOT / "sources.json").read_text())


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def complete(path, spec):
    return path.stat().st_size == spec["bytes"] and sha256_file(path) == spec["sha256"]


def download(spec, path):
    url = spec["url"]
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "BulkBridge/0.2.0"})
        with urllib.request.urlopen(req, timeout=120) as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)
        if complete(path, spec):
            return
    except (OSError, http.client.HTTPException):
        if not shutil.which("curl"):
            raise
    if shutil.which("curl"):
        for _ in range(4):
            if path.stat().st_size >= spec["bytes"]:
                path.write_bytes(b"")
            result = subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error", "--continue-at", "-",
                                     "--connect-timeout", "25", "--speed-limit", "64", "--speed-time", "120",
                                     "--output", str(path), url])
            if result.returncode == 0 and complete(path, spec):
                return
            if result.returncode == 33:  # Server declined an HTTP range request.
                path.write_bytes(b"")
    raise ValueError(f"Could not retrieve {spec['filename']} from {url} with its published checksum")


def fetch(key, cache):
    spec = SOURCES[key]
    path = cache / spec["filename"]
    if not path.exists():
        print(f"Downloading {key} ({spec['bytes']:,} bytes)", flush=True)
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as f:
            tmp = Path(f.name)
        try:
            if "source_archive" in spec:
                with ZipFile(fetch(spec["source_archive"], cache)) as archive:
                    with archive.open(spec["archive_member"]) as src, tmp.open("wb") as dst:
                        shutil.copyfileobj(src, dst, 1024 * 1024)
                if not complete(tmp, spec):
                    raise ValueError(f"Archived source checksum mismatch for {key}")
            else:
                download(spec, tmp)
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
    elif sha256_file(path) != spec["sha256"]:
        raise ValueError(f"Cached source has a different checksum: {path}")
    return path


def frame(bundle, name):
    with bundle.open(name) as f:
        return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)


def align(matrix, mapping, genes, aggregate=False):
    """Align source feature rows by their published identifiers and return sample × gene."""
    raw = matrix.loc[mapping.source_id].copy()
    raw.index = mapping.gene_id
    if aggregate:
        raw = raw.groupby(level=0, sort=False).median()
    if not raw.index.is_unique:
        raise ValueError("An ambiguous gene mapping reached a one-to-one source")
    return raw.reindex(genes).T


def model_rna(raw, is_logged, lengths=None):
    values = raw.to_numpy(dtype=np.float64)
    if is_logged:
        values = np.expm1(values * np.log(2.0))
    if lengths is not None:
        values /= lengths[None, :]
    total = np.nansum(values, axis=1, keepdims=True)
    if (total <= 0).any() or np.any(values < 0) or np.isinf(values).any():
        raise ValueError("Invalid source RNA abundance")
    return np.log1p(values * 1e6 / total).astype(np.float32)


def read_public_rna(source, path, columns, bundle, genes):
    mapping = frame(bundle, f"rna-{source}.tsv")
    axis = genes.gene_id.tolist()
    if source == "sanger":
        with ZipFile(path) as archive, archive.open("rnaseq_merged_rsem_tpm_20260323.csv") as stream:
            matrix = pd.read_csv(stream, skiprows=[1, 2, 3], usecols=lambda col: col in columns or col == "Unnamed: 2",
                                 low_memory=False)
        matrix = matrix.set_index("Unnamed: 2")
        # The original gene-level harmonization stored the median log2 TPM as float32.
        raw = align(matrix[columns], mapping, axis, aggregate=True).astype("float32")
        return model_rna(raw, True)
    header = pd.read_csv(path, sep="\t", nrows=0).columns[0]
    matrix = pd.read_csv(path, sep="\t", usecols=[header, *columns], index_col=header)
    raw = align(matrix[columns], mapping, axis)
    lengths = genes.length_kb.to_numpy(dtype=float) if source in ("klijn", "gdsc") else None
    return model_rna(raw, False, lengths)


def cell_rna(bundle, samples, genes, sources):
    out = np.full((len(samples), len(genes)), np.nan, dtype="float32")
    for source, rows in samples.groupby("rna_source", sort=False):
        if source == "additional":
            with bundle.open("additional-rna.tsv") as f:
                table = pd.read_csv(f, sep="\t", index_col=0, dtype={g: np.float32 for g in genes.gene_id})
            out[rows.index] = table.loc[rows.sample_id, genes.gene_id].to_numpy()
        else:
            out[rows.index] = read_public_rna(source, sources[source], rows.rna_column.tolist(), bundle, genes)
    return out


def ccle_protein(path, bundle, samples, genes, observed):
    quant = pd.read_csv(path, low_memory=False).set_index("Protein_Id")
    result = np.full((len(samples),len(genes)), np.nan, dtype="float32")
    for map_name, rows in samples.groupby("protein_map", sort=False):
        mapping = frame(bundle, f"protein-{map_name}.tsv")
        columns = list(dict.fromkeys(c for record in rows.protein_columns for c in record.split(";")))
        joined = align(quant[columns], mapping, genes, aggregate=map_name == "base").astype("float32")
        for row in rows.itertuples():
            result[row.Index] = joined.loc[row.protein_columns.split(";")].mean(axis=0).to_numpy()
    return np.where(observed, result, np.nan)


def patient_tables(path, bundle, samples, genes, targets):
    rna = pd.read_excel(path, sheet_name="S1C. mRNA expression", header=1, index_col=0)
    rna.columns = rna.columns.astype(str)
    table = align(rna[samples.rna_column.tolist()], frame(bundle, "rna-dong.tsv"), genes.gene_id)
    x = model_rna(table, True)
    protein = pd.read_excel(path, sheet_name="S1D. proteins expression", header=2)
    protein = protein.set_index(protein.columns[1]).iloc[:, 1:]
    protein.columns = protein.columns.astype(str)
    # Use only rows measured in all 214 original specimen columns, before subsetting to the paired patients.
    complete = protein.dropna(axis=0)
    if len(complete) != 5690:
        raise ValueError("The source-declared complete protein panel does not match")
    y = align(complete[samples.protein_columns.tolist()], frame(bundle, "protein-dong.tsv"), targets.gene_id)
    return x, y.to_numpy(dtype="float32")


def verify_matrix(values, expected, name):
    little = np.array(values, dtype="<f4", order="C", copy=True)
    little[np.isnan(little)] = np.nan
    actual = hashlib.sha256(little.tobytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"The reconstructed {name} differs from the archived training input ({actual})")


def build(cohort, cache, output):
    if output.exists():
        raise FileExistsError(output)
    cache.mkdir(parents=True, exist_ok=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(fetch(cohort, cache)) as bundle, tempfile.TemporaryDirectory(dir=output.parent) as temp:
        tmp = Path(temp)/"dataset"
        tmp.mkdir()
        spec = json.loads(bundle.read("dataset.json"))
        if spec["cohort"] != cohort:
            raise ValueError("Cohort bundle mismatch")
        genes = frame(bundle,"genes.tsv")
        targets = frame(bundle,"targets.tsv")
        samples = frame(bundle,"samples.tsv")
        sources = {s:fetch(s,cache) for s in spec["required_sources"]}
        with bundle.open("masks.npz") as f, np.load(f,allow_pickle=False) as masks:
            observed = masks["protein_observed"]
            score = masks["score"]
        if cohort == "fudan-icca":
            x,y = patient_tables(sources["dong"],bundle,samples,genes,targets)
        else:
            x = cell_rna(bundle,samples,genes,sources)
            if cohort == "ccle":
                y = ccle_protein(sources["gygi"],bundle,samples,targets.gene_id,observed)
            else:
                with bundle.open("protein.tsv") as f:
                    protein = pd.read_csv(f,sep="\t",index_col=0)
                y = protein.loc[samples.sample_id,targets.gene_id].to_numpy(dtype="float32")
        verify_matrix(x,spec["rna_sha256"],"RNA")
        verify_matrix(y,spec["protein_sha256"],"protein")
        if not np.array_equal(observed, np.isfinite(y)) or np.any(score & ~observed):
            raise ValueError("Protein measurement masks do not match")
        for name,arr,cols in (("rna",x,genes.gene_id),("protein",y,targets.gene_id)):
            pd.DataFrame(arr,index=samples.sample_id,columns=cols).to_csv(
                tmp/(name+".tsv.gz"),sep="\t",na_rep="NA",index_label="sample_id",float_format="%.9g",
                compression={"method":"gzip", "compresslevel":3, "mtime":0})
        samples[["sample_id","group_id","fold"]].to_csv(tmp/"folds.tsv",sep="\t",index=False)
        samples[["sample_id","group_id"]].to_csv(tmp/"groups.tsv",sep="\t",index=False)
        targets.to_csv(tmp/"targets.tsv",sep="\t",index=False)
        (tmp/"targets.txt").write_text("\n".join(targets.gene_id)+"\n")
        np.savez_compressed(tmp/"score-mask.npz",samples=np.array(samples.sample_id,dtype=str),
                            genes=np.array(targets.gene_id,dtype=str),score=score)
        (tmp/"dataset.json").write_text(json.dumps(spec,indent=2)+"\n")
        tmp.rename(output)
    print(f"{cohort}: {x.shape[0]} profiles, {x.shape[1]:,} RNA genes, {y.shape[1]:,} protein targets. "
          f"Both training matrix hashes verified. Saved to {output}.",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort",required=True,choices=["procan","ccle","fudan-icca"])
    parser.add_argument("--cache",type=Path,default=Path("downloads"))
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    build(args.cohort,args.cache,args.out)
