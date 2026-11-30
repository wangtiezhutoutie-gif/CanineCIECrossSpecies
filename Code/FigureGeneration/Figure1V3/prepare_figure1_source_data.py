from __future__ import annotations
import argparse
import hashlib
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import IncrementalPCA
from umap import UMAP
import anndata as ad

SEED = 20261130

def stable_level1(value):
    value = str(value)
    return value if value in {"Epithelial", "T", "Myeloid"} else "Other"

def csr_chunk(group, indptr, row0, row1, n_vars):
    start, stop = int(indptr[row0]), int(indptr[row1])
    data, indices = group["data"][start:stop], group["indices"][start:stop]
    ptr = indptr[row0:row1 + 1].astype(np.int64, copy=True) - start
    return sp.csr_matrix((data, indices, ptr), shape=(row1 - row0, n_vars))

def extract_dog(path, out):
    a = ad.read_h5ad(path, backed="r")
    obs, coords = a.obs.copy(), np.asarray(a.obsm["X_umap"])
    frame = pd.DataFrame({"cell_id": obs.index.astype(str), "donor_id": obs["donor_id"].astype(str),
        "condition": obs["condition"].astype(str), "tissue": obs["tissue"].astype(str),
        "author_level1": obs["level1"].astype(str),
        "display_level1": [stable_level1(x) for x in obs["level1"]],
        "UMAP_1": coords[:,0], "UMAP_2": coords[:,1],
        "coordinate_source": "frozen_X_umap_in_dog_GSE254005_annotated.h5ad"})
    frame.to_csv(out, sep="	", index=False, compression="gzip", float_format="%.7g")

def build_human(path, out, temp):
    backed = ad.read_h5ad(path, backed="r")
    obs = backed.obs.copy()
    eligible = obs["primary_contrast_eligible"].astype(str).eq("YES_SELECTED").to_numpy()
    selected = obs.loc[eligible].copy()
    if len(selected) != 132041 or selected["donor"].astype(str).nunique() != 27:
        raise RuntimeError("Frozen human inclusion checks failed")
    temp.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "r") as handle:
        group = handle["X"]
        n_obs, n_vars = map(int, group.attrs["shape"])
        indptr = group["indptr"][:]
        sums = np.zeros(n_vars); sumsq = np.zeros(n_vars); n_selected = 0
        for row0 in range(0, n_obs, 4096):
            row1 = min(row0 + 4096, n_obs); keep = eligible[row0:row1]
            if not keep.any(): continue
            x = csr_chunk(group, indptr, row0, row1, n_vars)[keep]
            sums += np.asarray(x.sum(axis=0)).ravel(); sumsq += np.asarray(x.power(2).sum(axis=0)).ravel(); n_selected += x.shape[0]
        mean = sums / n_selected; var = np.maximum(sumsq / n_selected - mean * mean, 0)
        hvg = np.argsort(var / np.maximum(mean, 1e-8))[-1000:]; hvg.sort()
        ipca = IncrementalPCA(n_components=30, batch_size=4096)
        pending=[]; pending_n=0
        for row0 in range(0, n_obs, 4096):
            row1=min(row0+4096,n_obs); keep=eligible[row0:row1]
            if not keep.any(): continue
            arr=csr_chunk(group,indptr,row0,row1,n_vars)[keep][:,hvg].toarray().astype(np.float32)
            pending.append(arr); pending_n += arr.shape[0]
            if pending_n >= 4096:
                ipca.partial_fit(np.vstack(pending)); pending=[]; pending_n=0
        if pending: ipca.partial_fit(np.vstack(pending))
        pcs=np.empty((n_selected,30),dtype=np.float32); cursor=0
        for row0 in range(0,n_obs,4096):
            row1=min(row0+4096,n_obs); keep=eligible[row0:row1]
            if not keep.any(): continue
            arr=csr_chunk(group,indptr,row0,row1,n_vars)[keep][:,hvg].toarray().astype(np.float32)
            tr=ipca.transform(arr).astype(np.float32); pcs[cursor:cursor+len(tr)]=tr; cursor += len(tr)
    reducer=UMAP(n_neighbors=30,n_components=2,metric="euclidean",min_dist=0.35,spread=1.0,
                 random_state=SEED,transform_seed=SEED,init="spectral",low_memory=True)
    coords=reducer.fit_transform(pcs).astype(np.float32)
    frame=pd.DataFrame({"cell_id":selected.index.astype(str),"participant_id":selected["donor"].astype(str),
        "disease_group":selected["disease_group"].astype(str),"region":selected["region"].astype(str),
        "author_level1":selected["human_level1"].astype(str),
        "display_level1":[stable_level1(x) for x in selected["human_level1"]],
        "UMAP_1":coords[:,0],"UMAP_2":coords[:,1],
        "coordinate_source":"single_fixed_seed_visualization_only_umap_seed_20261130",
        "analysis_inclusion":"frozen_primary_contrast_eligible"})
    frame.to_csv(out,sep="	",index=False,compression="gzip",float_format="%.7g")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dog-h5ad",type=Path,required=True); ap.add_argument("--human-h5ad",type=Path,required=True)
    ap.add_argument("--output-dir",type=Path,required=True); args=ap.parse_args(); args.output_dir.mkdir(parents=True,exist_ok=True)
    extract_dog(args.dog_h5ad,args.output_dir/"Dog_UMAP_Source_Data.tsv.gz")
    build_human(args.human_h5ad,args.output_dir/"Human_UMAP_Source_Data.tsv.gz",args.output_dir/"temp")

if __name__ == "__main__": main()
