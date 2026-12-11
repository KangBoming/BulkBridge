"""Generate deterministic synthetic inputs for the documented CLI example."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out",type=Path)
    ap.add_argument("--vocabulary",type=Path,help="Optional original BulkFormer bulkformer_gene_info.csv for all genes")
    args=ap.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output directory")
    genes=(pd.read_csv(args.vocabulary)["ensg_id"].tolist() if args.vocabulary
           else Path(__file__).with_name("genes.txt").read_text().splitlines())
    targets=["ENSG00000172757","ENSG00000100097"]
    if not set(targets).issubset(genes):
        raise ValueError("Example targets are missing from the gene list")
    rng=np.random.default_rng(2417)
    ids=[f"reference_{i:03d}" for i in range(1,66)]+["query_001","query_002"]
    expr=rng.lognormal(2.0,.72,size=(len(ids),len(genes)))
    tpm=expr / expr.sum(axis=1,keepdims=True) * 1e6
    table=pd.DataFrame(np.log1p(tpm),index=ids,columns=genes)
    phen=pd.DataFrame({t:0.45*table[t]+.35*table.iloc[:,i]+rng.normal(0,.2,len(ids))
                       for i,t in enumerate(targets)},index=ids)
    args.out.mkdir(parents=True)
    table.iloc[:-2].to_csv(args.out/"reference.tsv",sep="\t",index_label="sample_id",float_format="%.8g")
    table.iloc[-2:].to_csv(args.out/"query.tsv",sep="\t",index_label="sample_id",float_format="%.8g")
    phen.iloc[:-2].to_csv(args.out/"protein.tsv",sep="\t",index_label="sample_id",float_format="%.8g")
    (args.out/"targets.txt").write_text("\n".join(targets)+"\n")
    print("Created 65 paired reference samples, two query profiles and two protein targets.")


if __name__=="__main__":
    main()
