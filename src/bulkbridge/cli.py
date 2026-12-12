import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from .encoder import encode
from .predict import predict
from .preprocessing import read_matrix, read_rna, rna_scores


def sample_groups(path, samples):
    if path is None:
        return samples.to_numpy(str)
    data = pd.read_csv(path, sep="\t", dtype=str)
    if list(data.columns) != ["sample_id", "group_id"] or data.isna().any().any() or data["sample_id"].duplicated().any():
        raise ValueError("The groups TSV requires unique sample_id values and one group_id per sample")
    series = data.set_index("sample_id")["group_id"].reindex(samples)
    if series.isna().any():
        raise ValueError("Missing reference group identifier")
    return series.to_numpy(str)


def main():
    cli = argparse.ArgumentParser(description="Train and evaluate BulkBridge RNA-to-protein predictors")
    actions = cli.add_subparsers(dest="task", required=True)
    enc = actions.add_parser("encode",help="Extract the target-gene vectors from frozen BulkFormer-147M")
    enc.add_argument("--rna",required=True)
    enc.add_argument("--targets",required=True,help="One unversioned Ensembl gene ID per line")
    enc.add_argument("--bulkformer-dir",required=True)
    enc.add_argument("--checkpoint",required=True)
    enc.add_argument("--out",required=True,help="New context directory")
    project = actions.add_parser("project",help="Fit reference PCA and project both reference and query")
    project.add_argument("--rank",type=int,required=True)
    project.add_argument("--mode",choices=["cell-line","patient"],default="cell-line")
    project.add_argument("--backend",choices=["numpy","cuda"],default="numpy",help="Cell-line PCA; patient mode uses cuML")
    fit = actions.add_parser("predict",help="Condition on paired reference data and predict query protein z scores")
    fit.add_argument("--protein",required=True)
    fit.add_argument("--reference-context",required=True)
    fit.add_argument("--query-context",required=True)
    fit.add_argument("--pca",required=True)
    fit.add_argument("--checkpoint",required=True)
    fit.add_argument("--seed",type=int,default=20261021,help="Seed for the cell-line full-reference fit")
    fit.add_argument("--device",default="cuda")
    fp = actions.add_parser("fold-pca", help="Fit and cache the RNA projection separately in each training fold")
    fp.add_argument("--backend", choices=["cuda", "numpy"], default="cuda")
    cv = actions.add_parser("train-oof", help="Fit protein-specific regressors and predict held-out samples")
    cv.add_argument("--context", required=True, help="Context cache from bulkbridge encode")
    cv.add_argument("--pca-dir", required=True, help="Directory created by fold-pca")
    cv.add_argument("--checkpoint", required=True, help="TabPFN-3.5 regression checkpoint")
    cv.add_argument("--targets", help="Optional target subset, one Ensembl gene ID per line")
    cv.add_argument("--device", default="cuda")
    pool = actions.add_parser("pool-oof", help="Assemble ten held-out folds on the common scoring mask")
    pool.add_argument("--runs", required=True, help="Directory created by train-oof")
    for parser in (fp, cv, pool):
        parser.add_argument("--data", required=True, help="Cohort directory built by data/prepare.py")
        parser.add_argument("--out", required=True)
    for parser in (fp, cv):
        parser.add_argument("--fold", type=int, choices=range(1, 11), help="One outer fold; default runs all ten")
    units = ["tpm", "log2p1-tpm", "ln1p-tpm", "counts", "rpkm", "fpkm"]
    for parser in (enc,project,fit):
        parser.add_argument("--unit",choices=units,default="ln1p-tpm",
                            help="Gene-level human bulk RNA-seq only. Microarray intensities are unsupported.")
    for parser in (project,fit):
        parser.add_argument("--query-unit", choices=units, help="Override --unit for the query RNA only")
        parser.add_argument("--reference-rna",required=True)
        parser.add_argument("--query-rna",required=True)
        parser.add_argument("--groups",help="Reference sample_id / group_id TSV")
        parser.add_argument("--out",required=True)
    args = cli.parse_args()
    if args.task in {"fold-pca", "train-oof", "pool-oof"}:
        from .training import fold_pca, pool_oof, train_oof
        if args.task == "fold-pca":
            fold_pca(args.data, args.out, args.fold, args.backend)
        elif args.task == "train-oof":
            train_oof(args.data, args.context, args.pca_dir, args.checkpoint, args.out,
                      args.fold, args.targets, args.device)
        else:
            pool_oof(args.data, args.runs, args.out)
        return
    if args.task == "encode":
        targets = [s.strip() for s in Path(args.targets).read_text().splitlines() if s.strip()]
        encode(read_rna(args.rna,args.unit),targets,args.bulkformer_dir,args.checkpoint,args.out)
        return
    source = read_rna(args.reference_rna,args.unit)
    query = read_rna(args.query_rna, args.query_unit or args.unit)
    groups = sample_groups(args.groups, source.index)
    out = Path(args.out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    if args.task == "project":
        r,q = rna_scores(source,query,groups,args.rank,args.mode,args.backend)
        with out.open("xb") as stream:
            np.savez_compressed(stream, reference_pca=r,query_pca=q,reference_samples=np.asarray(source.index,dtype=str),
                                query_samples=np.asarray(query.index,dtype=str),group_ids=np.asarray(groups,dtype=str),mode=args.mode)
        return
    table = predict(source,query,read_matrix(args.protein),groups,args.reference_context,args.query_context,
                    args.pca,args.checkpoint,args.seed,args.device)
    table.to_csv(out,sep="\t",index_label="sample_id",na_rep="NA")


if __name__ == "__main__":
    main()
