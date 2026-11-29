# Paths and sample table used by all the R scripts (edit here only).
# All the scripts are run from this folder.
data_root   <- "data"     # one folder per library, with the Cell Ranger filtered_feature_bc_matrix
kanton_rds  <- file.path(data_root, "timecourse_human_singlecells_GRCh38.rds") # Kanton et al. 2019 timecourse
results_dir <- "results"  # all outputs are written here

pp_path    <- file.path(results_dir, "preprocessing")
joint_path <- file.path(results_dir, "shared_embedding")
ct_path    <- file.path(results_dir, "celltypist")
ct2_path   <- file.path(ct_path, "labels_2models")   # labels of the two retrained CellTypist models
tsne_path  <- file.path(results_dir, "tSNE")
pt_path    <- file.path(results_dir, "monocle3")
sling_path <- file.path(results_dir, "slingshot")
marker_path <- file.path(results_dir, "marker_dotplot")
velo_path  <- file.path(results_dir, "velocity")
scafe_path <- file.path(results_dir, "scafe")
tcre_path  <- file.path(results_dir, "tCRE_embedding")
harmony_path <- file.path(results_dir, "harmony")   # Harmony sensitivity analysis (step 3)
cond_path  <- file.path(results_dir, "condiments")   # slingshot fits and condiments tests (step 7)

samples <- read.csv("samples.csv", stringsAsFactors = FALSE)
samples$data_dir <- file.path(data_root, samples$label, "filtered_feature_bc_matrix")
