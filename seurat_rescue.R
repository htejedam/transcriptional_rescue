# Shared Seurat preprocessing and rescue plots for the mesoderm and maxilla scripts.
# Source R/rescue_core.R before this file.

calculate_rescue_for_celltype <- function(
    object, celltype, states, state_col = "State", celltype_col = "CellTypeNEW",
    assay = "RNA", n_pcs = 30L, nfeatures = 2000L,
    max_cells_per_state = 3000L, min_cells = 15L, seed = 123L) {
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Install Seurat first")
  if (!inherits(object, "Seurat")) stop("object must be a Seurat object")
  if (!all(c("reference", "disease", "treatment") %in% names(states)) ||
      length(states) != length(unique(states)) ||
      length(states) != 3L) {
    stop("states needs exactly three distinct names: reference, disease, treatment")
  }
  meta <- object[[]]
  if (!all(c(state_col, celltype_col) %in% names(meta))) {
    stop("State and cell-type columns are missing from Seurat metadata")
  }
  labels <- as.character(meta[[state_col]])
  types <- as.character(meta[[celltype_col]])
  cells <- rownames(meta)[!is.na(types) & types == celltype &
                          !is.na(labels) & labels %in% unname(states)]
  counts <- table(factor(labels[match(cells, rownames(meta))], levels = unname(states)))
  if (any(counts < min_cells)) {
    stop(sprintf("fewer than %d cells in at least one required state", min_cells))
  }
  n_use <- min(as.integer(counts), max_cells_per_state)
  set.seed(seed)
  balanced_cells <- unlist(lapply(unname(states), function(s) {
    sample(cells[labels[match(cells, rownames(meta))] == s], n_use,
           replace = FALSE)
  }), use.names = FALSE)

  x <- subset(object, cells = balanced_cells)
  Seurat::DefaultAssay(x) <- assay
  # Seurat v5 may hold each sample in a separate layer.
  if (inherits(x[[assay]], "Assay5")) {
    x[[assay]] <- SeuratObject::JoinLayers(x[[assay]])
  }
  x <- Seurat::NormalizeData(x, verbose = FALSE)
  x <- Seurat::FindVariableFeatures(x, selection.method = "vst",
                                    nfeatures = nfeatures, verbose = FALSE)
  features <- Seurat::VariableFeatures(x)
  if (length(features) < 2L) stop("fewer than two variable features")
  x <- Seurat::ScaleData(x, features = features, verbose = FALSE)
  x <- Seurat::RunPCA(x, features = features, npcs = n_pcs, verbose = FALSE)
  pcs <- Seurat::Embeddings(x, "pca")
  pcs <- pcs[, seq_len(min(n_pcs, ncol(pcs))), drop = FALSE]
  selected_meta <- x[[]]
  selected_labels <- as.character(selected_meta[rownames(pcs), state_col])
  centroids <- t(vapply(unname(states), function(s) {
    colMeans(pcs[selected_labels == s, , drop = FALSE])
  }, numeric(ncol(pcs))))
  rownames(centroids) <- unname(states)
  colnames(centroids) <- colnames(pcs)

  metrics <- rescue_from_centroids(centroids, states[["reference"]],
                                   states[["disease"]], states[["treatment"]])
  data <- data.frame(CellType = celltype, cells_per_state = n_use,
                     pcs_used = ncol(pcs), as.list(metrics), check.names = FALSE)
  list(metrics = data, centroids = centroids,
       sampled_cells = data.frame(CellType = celltype,
                                  State = labels[match(balanced_cells, rownames(meta))],
                                  cell_id = balanced_cells))
}

run_rescue_by_celltype <- function(object, states, state_col = "State",
                                   celltype_col = "CellTypeNEW", ..., min_cells = 15L) {
  meta <- object[[]]
  if (!celltype_col %in% names(meta)) stop("cell-type column is missing")
  celltypes <- sort(unique(stats::na.omit(as.character(meta[[celltype_col]]))))
  results <- setNames(lapply(celltypes, function(ct) {
    tryCatch(calculate_rescue_for_celltype(
      object, ct, states, state_col = state_col, celltype_col = celltype_col,
      min_cells = min_cells, ...
    ), error = function(e) {
      message("Skipping ", ct, ": ", conditionMessage(e))
      NULL
    })
  }), celltypes)
  results <- Filter(Negate(is.null), results)
  if (!length(results)) stop("No cell types passed the required state counts")
  list(metrics = do.call(rbind, lapply(results, `[[`, "metrics")),
       sampled_cells = do.call(rbind, lapply(results, `[[`, "sampled_cells")),
       centroids = lapply(results, `[[`, "centroids"))
}

plot_rescue_fraction <- function(metrics, disease_label) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first")
  z <- metrics[is.finite(metrics$rescue_fraction), , drop = FALSE]
  if (!nrow(z)) stop("No finite rescue fractions to plot")
  z$CellType <- stats::reorder(z$CellType, z$rescue_fraction)
  ggplot2::ggplot(z, ggplot2::aes(x = rescue_fraction, y = CellType)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 1, linetype = "dotted") +
    ggplot2::geom_point(size = 3, color = "#239D8F") +
    ggplot2::labs(x = paste("Fraction of WT-to-", disease_label,
                            " disease axis reversed by TAX2", sep = ""),
                  y = NULL, title = "Transcriptional rescue") +
    ggplot2::theme_classic()
}

plot_rescue_offaxis <- function(metrics) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first")
  p <- ggplot2::ggplot(metrics, ggplot2::aes(
    x = rescue_distance, y = orthogonal_treatment_distance, label = CellType
  )) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(size = 3, color = "#239D8F") +
    ggplot2::labs(x = "TAX2 movement toward WT along disease axis (PC distance)",
                  y = "Treatment movement orthogonal to disease axis (PC distance)") +
    ggplot2::theme_classic()
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(max.overlaps = Inf)
  } else {
    p + ggplot2::geom_text(vjust = -0.5, check_overlap = TRUE)
  }
}

plot_global_rescue <- function(metrics) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first")
  z <- metrics[is.finite(metrics$global_rescue_fraction), , drop = FALSE]
  if (!nrow(z)) stop("No finite global rescue fractions to plot")
  z$CellType <- stats::reorder(z$CellType, z$global_rescue_fraction)
  ggplot2::ggplot(z, ggplot2::aes(x = global_rescue_fraction, y = CellType)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 1, linetype = "dotted") +
    ggplot2::geom_point(size = 3, color = "#239D8F") +
    ggplot2::labs(x = "Global rescue: 1 - (TAX2-to-WT / vehicle-to-WT)",
                  y = NULL) +
    ggplot2::theme_classic()
}

save_rescue_outputs <- function(result, output_dir, disease_label,
                                include_global = FALSE) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(result$metrics, file.path(output_dir, "rescue_metrics.csv"),
                   row.names = FALSE)
  utils::write.csv(result$sampled_cells,
                   file.path(output_dir, "sampled_cells.csv"), row.names = FALSE)
  p_fraction <- plot_rescue_fraction(result$metrics, disease_label)
  p_offaxis <- plot_rescue_offaxis(result$metrics)
  ggplot2::ggsave(file.path(output_dir, "rescue_fraction.pdf"), p_fraction,
                  width = 8, height = 5)
  ggplot2::ggsave(file.path(output_dir, "rescue_fraction.png"), p_fraction,
                  width = 8, height = 5, dpi = 180)
  ggplot2::ggsave(file.path(output_dir, "rescue_offaxis.pdf"), p_offaxis,
                  width = 8, height = 5)
  ggplot2::ggsave(file.path(output_dir, "rescue_offaxis.png"), p_offaxis,
                  width = 8, height = 5, dpi = 180)
  plots <- list(rescue_fraction = p_fraction, rescue_offaxis = p_offaxis)
  if (include_global) {
    p_global <- plot_global_rescue(result$metrics)
    ggplot2::ggsave(file.path(output_dir, "global_rescue.pdf"), p_global,
                    width = 8, height = 5)
    ggplot2::ggsave(file.path(output_dir, "global_rescue.png"), p_global,
                    width = 8, height = 5, dpi = 180)
    plots$global_rescue <- p_global
  }
  invisible(plots)
}
