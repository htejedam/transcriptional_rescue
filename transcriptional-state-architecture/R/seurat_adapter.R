# Optional adapter. Source state_architecture.R separately before analysis.

input_from_seurat <- function(object, assay = "RNA", layer = "data", slot = NULL) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("Install SeuratObject to read a Seurat object")
  }
  if (!inherits(object, "Seurat")) stop("object must be a Seurat object")
  args <- list(object = object, assay = assay)
  if (is.null(slot)) args$layer <- layer else args$slot <- slot
  expression <- do.call(SeuratObject::GetAssayData, args)
  expression <- as.matrix(expression)
  metadata <- object[[]]
  if (!all(colnames(expression) %in% rownames(metadata))) {
    stop("Seurat assay cells do not match metadata")
  }
  list(expression = expression, metadata = metadata)
}
