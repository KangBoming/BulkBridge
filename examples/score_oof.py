"""Summarize pooled held-out predictions on the training-reference z scale."""
import argparse
import numpy as np
from bulkbridge.cli import sample_groups
from bulkbridge.preprocessing import read_matrix, group_weights


def scores(y,p,w):
    if len(y)<2:
        return np.nan,np.nan
    a=y-np.average(y,weights=w)
    b=p-np.average(p,weights=w)
    denom=np.sqrt(np.sum(w*a*a)*np.sum(w*b*b))
    total=np.sum(w*y*y)
    return (np.sum(w*a*b)/denom if denom>0 else np.nan,
            1-np.sum(w*(y-p)**2)/total if total>0 else np.nan)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("--measured",required=True,help="Training-fold standardized protein values")
    args.add_argument("--predicted",required=True,help="OOF predictions on the same scale")
    args.add_argument("--groups",help="Reference sample_id / group_id TSV")
    opt=args.parse_args()
    y=read_matrix(opt.measured); pred=read_matrix(opt.predicted)
    if set(y.index)!=set(pred.index) or set(y.columns)!=set(pred.columns):
        raise ValueError("The measured and predicted axes must match")
    mat=y.to_numpy(dtype=float);phat=pred.loc[y.index,y.columns].to_numpy(dtype=float)
    mask=np.isfinite(mat)&np.isfinite(phat)
    groups=sample_groups(opt.groups,y.index)
    by_gene=[]
    for j,keep in enumerate(mask.T):
        if len(np.unique(groups[keep]))>=20:
            by_gene.append(scores(mat[keep,j],phat[keep,j],group_weights(groups[keep])))
    by_cell=[]
    for j,keep in enumerate(mask):
        by_cell.append(scores(mat[j,keep],phat[j,keep],np.ones(keep.sum())))
    if not by_gene:
        raise ValueError("No protein has at least 20 paired identities")
    print("axis\tpearson_r\tQ2")
    m=np.nanmean(np.asarray(by_gene),axis=0)
    print(f"across_samples\t{m[0]:.6f}\t{m[1]:.6f}")
    mat=np.asarray(by_cell)
    value=[]
    for a in mat.T:
        keep=np.isfinite(a)
        value.append(np.average(a[keep],weights=group_weights(groups[keep])) if keep.any() else np.nan)
    print(f"within_sample\t{value[0]:.6f}\t{value[1]:.6f}")


if __name__=="__main__":
    main()
