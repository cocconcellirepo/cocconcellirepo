# =============================================================================
# Cell types with CellTypist: two models trained on the Kanton timecourse
# Author: Gaia Cocconcelli
# Input: the files written by 01_export_for_celltypist.R in results/celltypist/
# The Kanton timecourse runs from iPSCs to 4-month organoids, our samples stop
# at day 20. With the full reference, "best match" has no "none of the above",
# and many of our cells were given types that Kanton only has in older
# organoids. So the reference is cut to the stages each sampling window can
# match, and one model is trained per window:
#   pre1M   : iPSCs, EB, Neuroectoderm, Neuroepithelium -> used for T0, T1, T2
#   early1M : the same stages + Organoid-1M             -> used for T3, T4
# With the 1-month stage in the training, the model gave 1-month types (e.g.
# midbrain/hindbrain) to small groups of cells at T1-T2, days at which these
# identities cannot be there; pre1M only has what the reference has before
# 1 month.
# Both models follow the same rules: Kanton subclusters that differ only by a
# trailing number are merged, NSC/radial glia is given to NSC, cell types with
# fewer than 50 reference cells are not trained.
# One label per cell, no majority voting (it would relabel the cells by cluster).
# Output: results/celltypist/<model>/model_Kanton_Cluster_<model>.pkl,
#         T<t>_CellTypist_Cluster_labels_<model>.csv,
#         T<t>_CellTypist_Cluster_probabilities_<model>.csv
# =============================================================================

## ---- Step 0: setup ----
import os
import re
import numpy as np
import pandas as pd
import scipy.io
import anndata as ad
import scanpy as sc
import celltypist

ct_path = os.path.join("results", "celltypist")
n_jobs = 8
min_cells = 50

models = {
    "pre1M":   {"stages": ["iPSCs", "EB", "Neuroectoderm", "Neuroepithelium"],
                "timepoints": [0, 1, 2]},
    "early1M": {"stages": ["iPSCs", "EB", "Neuroectoderm", "Neuroepithelium", "Organoid-1M"],
                "timepoints": [3, 4]},
}

# Kanton labels one cluster "NSC/radial glia". It is a cluster of its own, not
# the union of two, so it cannot be split; its cells go to NSC, which keeps NSC
# and radial glia as two identities. Our choice, not a grouping made by Kanton.
# It has no cells before 1 month, so it only changes the early1M model.
rename = {"NSC/radial glia": "NSC"}

def read_export(folder):
    # counts.mtx is genes x cells (as written by R), AnnData wants cells x genes
    X = scipy.io.mmread(os.path.join(folder, "counts.mtx")).T.tocsr().astype(np.float32)
    genes = open(os.path.join(folder, "genes.txt")).read().splitlines()
    cells = pd.read_csv(os.path.join(folder, "cells.csv"))
    cells.index = cells.iloc[:, 0].astype(str)
    adata = ad.AnnData(X=X, obs=cells, var=pd.DataFrame(index=genes))
    adata.var_names_make_unique()
    # CellTypist input: counts scaled to 10,000 per cell, then log1p, on ALL genes
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata

# genes present in the reference and in all five joint objects
genes = open(os.path.join(ct_path, "genes_common.txt")).read().splitlines()

ref_all = read_export(os.path.join(ct_path, "ref_kanton_cluster"))
print(f"reference as exported: {ref_all.n_obs} cells, {ref_all.obs['label'].nunique()} cell types")

for name, m in models.items():
    out_path = os.path.join(ct_path, name)
    os.makedirs(out_path, exist_ok=True)
    print(f"\n================ model {name} ================")

    ## ---- Step 1: reference, restricted and merged ----
    # normalize_total works on one cell at a time, so taking the subset after it
    # gives the same values as taking it before
    ref = ref_all[ref_all.obs["stage_group"].isin(m["stages"])].copy()
    print(f"after the stage filter: {ref.n_obs} cells")
    print(ref.obs["stage_group"].value_counts().reindex(m["stages"]))

    # a trailing number marks a subcluster of the same identity in Kanton, so
    # the number is dropped and the subclusters are merged, then the rename
    lab = [re.sub(r"\s+\d+$", "", x) for x in ref.obs["label"]]
    ref.obs["label_merged"] = [rename.get(x, x) for x in lab]
    merged = pd.crosstab(ref.obs["label"], ref.obs["label_merged"])
    for new in merged.columns:
        old = sorted(merged.index[merged[new] > 0])
        if old != [new]:
            print(f"merged into '{new}': {', '.join(old)}")

    # a class trained on a handful of cells gives unstable coefficients
    n_per_type = ref.obs["label_merged"].value_counts()
    kept_types = sorted(n_per_type[n_per_type >= min_cells].index)
    dropped = n_per_type[n_per_type < min_cells]
    print(f"\ncell types with at least {min_cells} reference cells: {len(kept_types)}")
    print(n_per_type[kept_types].sort_values(ascending=False))
    print(f"dropped ({int(dropped.sum())} cells in total):")
    print(dropped)
    ref = ref[ref.obs["label_merged"].isin(kept_types)].copy()

    ## ---- Step 2: train the model ----
    # The genes are subset after the normalization, so the cells no longer sum
    # to 10,000: check_expression=False skips that check.
    # feature_selection=True: a first fit on all genes, then a second fit on the
    # top 300 genes of each cell type (CellTypist default).
    ref = ref[:, genes].copy()
    print(f"\ntraining on {ref.n_obs} cells x {ref.n_vars} genes")
    model = celltypist.train(ref, labels="label_merged", check_expression=False,
                             feature_selection=True, n_jobs=n_jobs)
    model.write(os.path.join(out_path, f"model_Kanton_Cluster_{name}.pkl"))
    print(f"{len(model.cell_types)} cell types, {len(model.features)} features")
    print(model.cell_types)

    ## ---- Step 3: annotate CTT and PAT ----
    # "best match": the cell type with the highest probability.
    # "prob match", p_thres 0.5: "Unassigned" when no type reaches 0.5.
    # The probabilities are one per cell type (one-vs-rest), they do not sum to 1.
    for tp in m["timepoints"]:
        q = read_export(os.path.join(ct_path, f"joint_T{tp}"))
        best = celltypist.annotate(q, model=model, mode="best match")
        prob = celltypist.annotate(q, model=model, mode="prob match", p_thres=0.5)
        out = q.obs[["cell_index", "barcode", "sample"]].copy()
        out["CellTypist"] = best.predicted_labels["predicted_labels"].values
        out["CellTypist_prob"] = best.probability_matrix.max(axis=1).values
        out["CellTypist_probmatch"] = prob.predicted_labels["predicted_labels"].values
        out.to_csv(os.path.join(out_path, f"T{tp}_CellTypist_Cluster_labels_{name}.csv"), index=False)
        best.probability_matrix.to_csv(
            os.path.join(out_path, f"T{tp}_CellTypist_Cluster_probabilities_{name}.csv"))
        print("")
        print(f"T{tp}: best match, cells per sample")
        print(pd.crosstab(out["CellTypist"], out["sample"]))
        print(f"T{tp}: cells with no type at probability >= 0.5")
        print(out.groupby("sample")["CellTypist_probmatch"].apply(lambda x: (x == "Unassigned").sum()))
