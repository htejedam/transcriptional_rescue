# Maxilla rescue analysis using three states for balancing and PCA.
# This is a revised analysis: the original manuscript script fit PCA with four
# states. Rerun and compare the rescue output with the submitted figure.
# From the repository root, either run:
#   Rscript scripts/transcriptional_state_maxilla.R input_seurat.rds output_dir
# or load maxilla_merged in RStudio and source this file from the repository root.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2L) {
  maxilla_analysis <- readRDS(args[1L])
  output_dir <- args[2L]
} else if (length(args) == 0L &&
           exists("maxilla_merged", envir = .GlobalEnv, inherits = FALSE)) {
  maxilla_analysis <- get("maxilla_merged", envir = .GlobalEnv)
  output_dir <- "results/maxilla_3state"
} else {
  stop("Provide input_seurat.rds and output_dir, or load maxilla_merged and source from the repository root")
}
source("R/rescue_core.R")
source("R/seurat_rescue.R")

if (!inherits(maxilla_analysis, "Seurat")) stop("Input must be a Seurat object")
meta <- maxilla_analysis[[]]
if (!all(c("integration_group", "CellTypeNEW") %in% names(meta))) {
  stop("Expected integration_group and CellTypeNEW metadata columns")
}
maxilla_analysis$State <- as.character(maxilla_analysis$integration_group)
maxilla_analysis <- subset(
  maxilla_analysis,
  subset = !CellTypeNEW %in% c("Low Q", "Low Q Cycling erythroid progenitors")
)

result <- run_rescue_by_celltype(
  maxilla_analysis,
  states = c(reference = "Maxilla_WT", disease = "TAX2_vehicle",
             treatment = "TAX2"),
  min_cells = 14L, max_cells_per_state = 3000L,
  nfeatures = 2000L, n_pcs = 30L, seed = 123L
)
save_rescue_outputs(result, output_dir, disease_label = "TAX2_vehicle")
print(result$metrics)
