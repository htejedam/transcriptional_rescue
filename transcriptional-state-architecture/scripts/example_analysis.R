source("R/state_architecture.R")
source("R/plotting_functions.R")

set.seed(42)
states <- c("WT", "JAK2V617F", "Vehicle", "TAX2")
celltypes <- c("Fibroblast", "Myeloid")
cells_per_group <- 30L
genes <- paste0("gene_", seq_len(80L))
metadata <- expand.grid(state = states, cell_type = celltypes,
                        replicate_cell = seq_len(cells_per_group),
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
metadata$cell_id <- paste0("cell_", seq_len(nrow(metadata)))
rownames(metadata) <- metadata$cell_id
names(metadata)[names(metadata) == "state"] <- "State"
names(metadata)[names(metadata) == "cell_type"] <- "CellType"
expression <- matrix(rnorm(length(genes) * nrow(metadata), sd = 0.6),
                     nrow = length(genes), dimnames = list(genes, metadata$cell_id))
disease_gene_effect <- c(rep(1.0, 15L), rep(0, 65L))
for (i in seq_len(nrow(metadata))) {
  state <- metadata$State[i]
  amount <- switch(state, WT = 0, JAK2V617F = 0.4, Vehicle = 1, TAX2 = 0.45)
  expression[, i] <- expression[, i] + amount * disease_gene_effect
  if (state == "TAX2") expression[16:25, i] <- expression[16:25, i] + 0.5
  if (metadata$CellType[i] == "Myeloid") expression[26:35, i] <- expression[26:35, i] + 0.7
}

results <- calculate_state_architecture(
  expression, metadata, n_pcs = 10L, min_cells_per_state = 20L,
  n_permutations = 99L, seed = 7L
)
stopifnot(nrow(results$metrics) == length(celltypes),
          all(is.finite(results$metrics$rescue_fraction)),
          nrow(results$mds) == 4L * length(celltypes))
dir.create("example_output", showWarnings = FALSE)
write.csv(results$metrics, "example_output/metrics.csv", row.names = FALSE)
write.csv(results$dispersion, "example_output/dispersion.csv", row.names = FALSE)
write.csv(results$pairwise_distances, "example_output/pairwise_distances.csv", row.names = FALSE)
write.csv(results$mds, "example_output/mds.csv", row.names = FALSE)
write.csv(results$sampled_cells, "example_output/sampled_cells.csv", row.names = FALSE)

pdf("example_output/displacement_dispersion.pdf"); plot_displacement_dispersion(results); dev.off()
pdf("example_output/rescue.pdf"); plot_rescue(results); dev.off()
pdf("example_output/intermediate_position.pdf"); plot_intermediate_position(results); dev.off()
pdf("example_output/four_state_mds.pdf"); plot_four_state_mds(results, "Fibroblast"); dev.off()
print(results$metrics)
