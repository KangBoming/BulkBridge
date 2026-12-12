"""Read a bounded human RNA matrix without guessing the measurement unit."""
import csv
from io import TextIOWrapper
import re

import numpy as np
import pandas as pd

MAX_SAMPLES = 32
MAX_GENES = 80000
MAX_TARGETS = 32
MAX_MB = 16
MIN_GENES = 10000
GENE = re.compile(r"(ENSG\d{11})(?:\.\d+)?")
SAMPLE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_. -]{0,79}")


def parse_query(stream, unit, panel, minimum=MIN_GENES):
    """Return samples × matched genes on the encoder's natural log scale."""
    if unit not in {"tpm", "ln1p-tpm", "log2p1-tpm"}:
        raise ValueError("Choose the RNA unit used in the file.")
    with TextIOWrapper(stream, encoding="utf-8-sig", newline="") as text:
        first = text.readline()
        text.seek(0)
        reader = csv.reader(text, delimiter="\t" if "\t" in first else ",", strict=True)
        columns = [s.strip() for s in next(reader, [])[1:]]
        if not columns or len(columns) > MAX_GENES:
            raise ValueError("Supply a header and a first column of identifiers.")
        genes_in_columns = any(GENE.fullmatch(name) for name in columns)
        if not genes_in_columns and len(columns) > MAX_SAMPLES:
            raise ValueError(f"Use human Ensembl gene IDs and at most {MAX_SAMPLES} samples.")
        limit = MAX_SAMPLES if genes_in_columns else MAX_GENES
        rows, labels = [], []
        for row in reader:
            if not row:
                continue
            if len(row) != len(columns) + 1 or len(rows) >= limit:
                raise ValueError(f"Check row lengths and the {MAX_SAMPLES}-sample, {MAX_GENES:,}-gene limits.")
            labels.append(row[0].strip())
            rows.append(row[1:])
    if not rows:
        raise ValueError("The matrix has no measurements.")
    samples, genes = (labels, columns) if genes_in_columns else (columns, labels)
    if len(set(samples)) != len(samples) or any(not SAMPLE.fullmatch(s) for s in samples):
        raise ValueError("Use unique sample IDs of up to 80 characters, starting with a letter, digit or underscore.")
    identifiers = []
    for gene in genes:
        match = GENE.fullmatch(gene)
        if not match:
            raise ValueError("Use human Ensembl gene IDs such as ENSG00000100097. Version suffixes are optional.")
        identifiers.append(match[1])
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("Gene IDs must be unique after removing Ensembl version suffixes.")
    try:
        numbers = np.array([[float(v) if v.strip().upper() not in {"", "NA", "NAN"} else np.nan
                             for v in row] for row in rows], dtype=np.float64)
    except ValueError:
        raise ValueError("Use numeric expression values. Leave missing entries empty or use NA.") from None
    if not genes_in_columns:
        numbers = numbers.T
    maximum = {"tpm": 1e6, "ln1p-tpm": np.log1p(1e6), "log2p1-tpm": np.log2(1e6 + 1)}[unit]
    if np.isinf(numbers).any() or (numbers < 0).any() or (numbers > maximum + 1e-4).any():
        raise ValueError("Expression values are outside the range for the selected RNA unit.")
    data = pd.DataFrame(numbers.astype("f4"), index=samples, columns=identifiers)
    data = data.loc[:, data.columns.isin(panel)]
    counts = data.notna().sum(axis=1)
    if counts.min() < minimum:
        raise ValueError(f"Each profile needs {minimum:,} measured reference genes. "
                         f"The lowest coverage in this file is {counts.min():,}.")
    if (data.max(axis=1) == data.min(axis=1)).any():
        raise ValueError("Each sample must have variation in its measured expression values.")
    if unit == "tpm":
        return np.log1p(data)
    if unit == "log2p1-tpm":
        return data * np.float32(np.log(2.0))
    return data


def example_tsv(genes):
    rng = np.random.default_rng(2417)
    expression = rng.lognormal(2.0, 1.2, size=(len(genes), 2))
    values = np.log1p(expression / expression.sum(axis=0) * 1e6)
    table = pd.DataFrame(values, index=genes, columns=["Example_1", "Example_2"])
    return table.to_csv(sep="\t", index_label="gene_id", float_format="%.8g")
