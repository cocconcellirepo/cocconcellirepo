# =============================================================================
# SCARLET inputs: queries and references as .h5ad
# Author: Gaia Cocconcelli
# SCARLET (scarlet-sc, github.com/matteo14c/scarlet-sc) reads raw counts
# (cells x genes) and looks only at whether a gene is detected in a cell.
# Queries: the QC-passed singlets of each timepoint, CTT and PAT together
#   (results/celltypist/joint_T<t>, written by ../celltypist/scripts/01_export_for_celltypist.R).
# References: the Kanton timecourse (results/celltypist/ref_kanton_cluster)
#   cut and merged with the same rules as the two CellTypist models
#   (../celltypist/scripts/02_celltypist_annotation.py):
#     pre1M   (for T0-T2): iPSCs, EB, Neuroectoderm, Neuroepithelium
#     early1M (for T3-T4): the same stages + Organoid-1M
#   subclusters that differ only by a trailing number are merged, NSC/radial
#   glia is given to NSC, cell types with fewer than 50 reference cells are left out.
# Output: results/celltypist/scarlet/input/T<t>_query.h5ad,
#         kanton_pre1M.h5ad, kanton_early1M.h5ad (column 'label_merged')
# =============================================================================
import os
import re
import numpy as np
import pandas as pd
import scipy.io
import anndata as ad

ct_path = os.path.join("results", "celltypist")
out_path = os.path.join(ct_path, "scarlet", "input")
os.makedirs(out_path, exist_ok=True)


def read_counts(folder, id_col):
    # counts.mtx is genes x cells (written by R), AnnData wants cells x genes
    X = scipy.io.mmread(os.path.join(folder, "counts.mtx")).T.tocsr()
    genes = open(os.path.join(folder, "genes.txt")).read().splitlines()
    cells = pd.read_csv(os.path.join(folder, "cells.csv"))
    cells.index = cells[id_col].astype(str)
    assert X.shape == (cells.shape[0], len(genes)), (X.shape, cells.shape, len(genes))
    # SCARLET needs raw counts: non-negative whole numbers
    assert X.data.min() >= 0 and np.array_equal(X.data, np.round(X.data))
    a = ad.AnnData(X=X.astype(np.float32), obs=cells, var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    return a


## ---- queries ----
for t in range(5):
    q = read_counts(os.path.join(ct_path, f"joint_T{t}"), "barcode")
    q.obs["sample"] = q.obs["sample"].astype(str)
    print(f"T{t}: {q.n_obs} cells, cells per sample:", q.obs["sample"].value_counts().to_dict())
    q.write_h5ad(os.path.join(out_path, f"T{t}_query.h5ad"), compression="gzip")

## ---- references ----
ref_all = read_counts(os.path.join(ct_path, "ref_kanton_cluster"), "cell")
for col in ["label", "stage_group", "line"]:
    ref_all.obs[col] = ref_all.obs[col].astype(str)
print(f"Kanton timecourse: {ref_all.n_obs} cells, {ref_all.obs['label'].nunique()} clusters")

stages = {"pre1M": ["iPSCs", "EB", "Neuroectoderm", "Neuroepithelium"],
          "early1M": ["iPSCs", "EB", "Neuroectoderm", "Neuroepithelium", "Organoid-1M"]}
rename = {"NSC/radial glia": "NSC"}
min_cells = 50

for name, keep_stages in stages.items():
    ref = ref_all[ref_all.obs["stage_group"].isin(keep_stages)].copy()
    lab = [re.sub(r"\s+\d+$", "", x) for x in ref.obs["label"]]
    ref.obs["label_merged"] = [rename.get(x, x) for x in lab]
    n = ref.obs["label_merged"].value_counts()
    kept = sorted(n[n >= min_cells].index)
    print(f"\n{name}: {ref.n_obs} cells after the stage filter; left out (< 50 cells):", n[n < min_cells].to_dict())
    ref = ref[ref.obs["label_merged"].isin(kept)].copy()
    print(f"kept: {ref.n_obs} cells, {len(kept)} identities")
    print(ref.obs["label_merged"].value_counts().to_string())
    ref.write_h5ad(os.path.join(out_path, f"kanton_{name}.h5ad"), compression="gzip")
