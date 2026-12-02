# Mesoderm rescue analysis from the manuscript.
# The source dataset has four states; the original rescue analysis fit PCA
# after selecting only WT, TAX2_vehicle, and TAX2.
# Usage: Rscript scripts/transcriptional_state_meso.R input_seurat.rds output_dir

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript scripts/transcriptional_state_meso.R input_seurat.rds output_dir")
}
source("R/rescue_core.R")
source("R/seurat_rescue.R")

meso_analysis <- readRDS(args[1L])
if (!inherits(meso_analysis, "Seurat")) stop("Input must be a Seurat object")
meta <- meso_analysis[[]]
if (!all(c("integration_group", "CellTypeNEW") %in% names(meta))) {
  stop("Expected integration_group and CellTypeNEW metadata columns")
}
meso_analysis$State <- as.character(meso_analysis$integration_group)
# The working mesoderm script explicitly converted RNA to a Seurat v5 assay.
if (!inherits(meso_analysis[["RNA"]], "Assay5")) {
  meso_analysis[["RNA"]] <- as(meso_analysis[["RNA"]], "Assay5")
}

result <- run_rescue_by_celltype(
  meso_analysis,
  states = c(reference = "WT", disease = "TAX2_vehicle", treatment = "TAX2"),
  min_cells = 15L, max_cells_per_state = 3000L,
  nfeatures = 2000L, n_pcs = 30L, seed = 123L
)
save_rescue_outputs(result, args[2L], disease_label = "TAX2_vehicle",
                    include_global = TRUE)
print(result$metrics)
