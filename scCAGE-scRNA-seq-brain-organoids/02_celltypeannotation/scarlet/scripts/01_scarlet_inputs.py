# =============================================================================
# SCARLET inputs: two references cut from the Kanton et al. 2019 timecourse and
# one query per library, as .h5ad
# Author: Gaia Cocconcelli
# Input: the files written by ../../celltypist/scripts/01_export_for_celltypist.R
# in results/celltypist/ (ref_kanton_cluster: the whole atlas, 23 clusters in
# 'label'; joint_T<t>: QC-passed singlets of each timepoint, CTT and PAT
# together, column 'sample').
# SCARLET reads raw counts (cells x genes) and only looks at whether a gene is
# detected in a cell.
# References, built with the same rules as the two CellTypist models:
#   pre1M   (for T0-T2): iPSCs, EB, Neuroectoderm, Neuroepithelium
#   early1M (for T3-T4): the same stages plus Organoid-1M
#   a trailing number marks a subcluster of the same identity, so it is dropped
#   and the subclusters are merged (stem cells 1/2/3 -> stem cells);
#   "NSC/radial glia" is given to NSC; identities with fewer than 50 reference
#   cells are left out. Column 'label_merged'.
# Queries: one per library (CTT0 ... PAT4), so that each transfer, and its
# report, covers one sample only.
# Output (results/celltypist/scarlet/input/): kanton_pre1M.h5ad,
#   kanton_early1M.h5ad, <sample>_query.h5ad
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


## ---- references ----
ref_all = read_counts(os.path.join(ct_path, "ref_kanton_cluster"), "cell")
for col in ["label", "stage_group", "line"]:
    ref_all.obs[col] = ref_all.obs[col].astype(str)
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
    print(f"{name}: left out (< 50 cells): {n[n < min_cells].to_dict()}")
    ref = ref[ref.obs["label_merged"].isin(kept)].copy()
    print(f"{name}: {ref.n_obs} cells, {len(kept)} identities")
    print(ref.obs["label_merged"].value_counts().to_string())
    ref.write_h5ad(os.path.join(out_path, f"kanton_{name}.h5ad"), compression="gzip")

## ---- one query per library ----
for t in range(5):
    q = read_counts(os.path.join(ct_path, f"joint_T{t}"), "barcode")
    q.obs["sample"] = q.obs["sample"].astype(str)
    for s in sorted(q.obs["sample"].unique()):
        a = q[q.obs["sample"] == s].copy()
        det = np.diff(a.X.tocsr().indptr)  # genes detected per cell
        print(f"{s}: {a.n_obs} cells x {a.n_vars} genes, median genes detected per cell {int(np.median(det))}")
        a.write_h5ad(os.path.join(out_path, f"{s}_query.h5ad"), compression="gzip")
