import numpy as np
import pandas as pd
import pytest
from bulkbridge.preprocessing import rna_scores, protein_reference
from bulkbridge.encoder import Context, BULKFORMER_SHA256
import json


def test_single_query_equals_batch_projection():
    rng=np.random.default_rng(24)
    ref=pd.DataFrame(rng.normal(size=(64,39)))
    query=pd.DataFrame(rng.normal(size=(4,39)))
    ref.iloc[1,0]=np.nan
    query.iloc[0,2]=np.nan
    a,b=rna_scores(ref,query,ref.index,17)
    c,d=rna_scores(ref,query.iloc[[0]],ref.index,17)
    np.testing.assert_allclose(a,c,atol=2e-6)
    np.testing.assert_allclose(b[0],d[0],atol=2e-6)
    with pytest.raises(ValueError,match="rank"):
        rna_scores(ref,query,ref.index,64)


def test_identity_weighted_protein_and_target_mask():
    groups=np.r_[np.arange(60),0]
    y=np.r_[np.arange(60,dtype=float),0]
    y[2]=np.nan
    observed,z=protein_reference(y,groups,np.ones(61,bool),"cell-line")
    ids=groups[observed]
    _,inv,n=np.unique(ids,return_inverse=True,return_counts=True)
    assert abs(np.average(z,weights=1/n[inv]))<1e-6
    assert not observed[2]
    assert protein_reference(y,groups,np.zeros(61,bool),"cell-line") is None


def test_context_checks_row_order(tmp_path):
    (tmp_path/"axes.json").write_text(json.dumps({"samples":["a","b"],"targets":["g"],"encoder_sha256":BULKFORMER_SHA256}))
    np.save(tmp_path/"context.npy",np.zeros((2,1,640),dtype="f4"))
    assert Context(tmp_path,["a","b"]).target("g").shape==(2,640)
    with pytest.raises(ValueError,match="order"):
        Context(tmp_path,["b","a"])
