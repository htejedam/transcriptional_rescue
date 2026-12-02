# Base-R transcriptional state architecture analysis.

calculate_state_architecture <- function(
    expression, metadata, state_col = "State", celltype_col = "CellType",
    reference_state = "WT", intermediate_state = "JAK2V617F",
    disease_state = "Vehicle", treatment_state = "TAX2",
    n_pcs = 20L, min_cells_per_state = 20L,
    n_permutations = 199L, seed = 1L) {
  if (!is.matrix(expression) || !is.numeric(expression)) {
    stop("expression must be a numeric genes-by-cells matrix")
  }
  if (is.null(colnames(expression)) || anyDuplicated(colnames(expression))) {
    stop("expression needs unique cell IDs as column names")
  }
  if (any(!is.finite(expression))) stop("expression contains non-finite values")
  if (!is.data.frame(metadata) || is.null(rownames(metadata)) ||
      anyDuplicated(rownames(metadata))) {
    stop("metadata needs unique cell IDs as row names")
  }
  if (!all(c(state_col, celltype_col) %in% names(metadata))) {
    stop("state_col and celltype_col must exist in metadata")
  }
  states <- c(reference_state, intermediate_state, disease_state, treatment_state)
  if (anyDuplicated(states)) stop("The four state names must be distinct")
  if (!all(colnames(expression) %in% rownames(metadata))) {
    stop("Every expression cell must have a metadata row")
  }
  if (length(n_pcs) != 1L || !is.finite(n_pcs) || n_pcs < 2 || n_pcs != as.integer(n_pcs)) {
    stop("n_pcs must be an integer of at least 2")
  }
  if (length(min_cells_per_state) != 1L || !is.finite(min_cells_per_state) ||
      min_cells_per_state < 2 || min_cells_per_state != as.integer(min_cells_per_state)) {
    stop("min_cells_per_state must be an integer of at least 2")
  }
  if (length(n_permutations) != 1L || !is.finite(n_permutations) ||
      n_permutations < 0 || n_permutations != as.integer(n_permutations)) {
    stop("n_permutations must be a nonnegative integer")
  }
  if (length(seed) != 1L || !is.finite(seed) || seed != as.integer(seed)) {
    stop("seed must be an integer")
  }
  metadata <- metadata[colnames(expression), , drop = FALSE]
  metadata[[state_col]] <- as.character(metadata[[state_col]])
  metadata[[celltype_col]] <- as.character(metadata[[celltype_col]])
  celltypes <- sort(unique(stats::na.omit(metadata[[celltype_col]])))
  if (length(celltypes) == 0L) stop("No cell types found")

  # Keep caller's RNG state intact, including when a cell type fails.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)

  metrics <- list(); dispersions <- list(); pairs <- list(); mds <- list()
  centroids <- list(); sampled_cells <- list(); pca <- list()
  for (ct in celltypes) {
    ct_meta <- metadata[!is.na(metadata[[celltype_col]]) &
                        metadata[[celltype_col]] == ct, , drop = FALSE]
    counts <- table(factor(ct_meta[[state_col]], levels = states))
    if (any(counts < min_cells_per_state)) {
      warning(sprintf("Skipping %s: fewer than %d cells in at least one state",
                      ct, min_cells_per_state), call. = FALSE)
      next
    }
    n <- min(counts)
    ids <- unlist(lapply(states, function(s) {
      candidates <- rownames(ct_meta)[!is.na(ct_meta[[state_col]]) & ct_meta[[state_col]] == s]
      sample(candidates, n)
    }), use.names = FALSE)
    names(ids) <- rep(states, each = n)
    x <- t(expression[, ids, drop = FALSE])
    varying <- apply(x, 2L, stats::var) > 0
    x <- x[, varying, drop = FALSE]
    if (ncol(x) < 2L) {
      warning(sprintf("Skipping %s: fewer than two varying genes", ct), call. = FALSE)
      next
    }
    fit <- stats::prcomp(x, center = TRUE, scale. = FALSE,
                         rank. = min(n_pcs, nrow(x) - 1L, ncol(x)))
    scores <- fit$x
    if (ncol(scores) < 2L) {
      warning(sprintf("Skipping %s: fewer than two PCA dimensions", ct), call. = FALSE)
      next
    }
    labels <- rep(states, each = n)
    center <- t(vapply(states, function(s) colMeans(scores[labels == s, , drop = FALSE]),
                       numeric(ncol(scores))))
    rownames(center) <- states
    colnames(center) <- colnames(scores)
    D <- center[disease_state, ] - center[reference_state, ]
    T <- center[treatment_state, ] - center[disease_state, ]
    disease_distance <- sqrt(sum(D^2))
    if (disease_distance <= sqrt(.Machine$double.eps)) {
      warning(sprintf("Skipping %s: WT and disease centroids coincide", ct), call. = FALSE)
      next
    }
    rescue <- -sum(T * D) / disease_distance
    orthogonal <- T - sum(T * D) / sum(D^2) * D
    intermediate <- center[intermediate_state, ] - center[reference_state, ]
    null <- numeric(n_permutations)
    if (n_permutations > 0L) {
      two <- scores[labels %in% c(reference_state, disease_state), , drop = FALSE]
      for (i in seq_len(n_permutations)) {
        perm <- sample.int(nrow(two))
        null[i] <- sqrt(sum((colMeans(two[perm[seq_len(n)], , drop = FALSE]) -
                             colMeans(two[perm[n + seq_len(n)], , drop = FALSE]))^2))
      }
    }
    metrics[[ct]] <- data.frame(
      cell_type = ct, cells_per_state = n, pcs = ncol(scores),
      disease_displacement = disease_distance,
      displacement_null_p = if (n_permutations > 0L)
        (1 + sum(null >= disease_distance)) / (n_permutations + 1) else NA_real_,
      rescue_distance = rescue, rescue_fraction = rescue / disease_distance,
      orthogonal_treatment_distance = sqrt(sum(orthogonal^2)),
      treatment_distance = sqrt(sum(T^2)),
      intermediate_axis_position = sum(intermediate * D) / sum(D^2)
    )
    dispersions[[ct]] <- do.call(rbind, lapply(states, function(s) {
      delta <- sweep(scores[labels == s, , drop = FALSE], 2L, center[s, ])
      data.frame(cell_type = ct, state = s,
                 dispersion = sqrt(mean(rowSums(delta^2))), cells = n)
    }))
    combinations <- utils::combn(states, 2L)
    pairs[[ct]] <- data.frame(
      cell_type = ct, state_1 = combinations[1L, ], state_2 = combinations[2L, ],
      distance = apply(combinations, 2L, function(z)
        sqrt(sum((center[z[1L], ] - center[z[2L], ])^2)))
    )
    # Euclidean classical MDS is the PCA of the centered centroid matrix.
    # SVD retains a zero-valued second axis even when centroids are collinear.
    centered <- scale(center, center = TRUE, scale = FALSE)
    decomposition <- svd(centered, nu = 2L, nv = 0L)
    position <- sweep(decomposition$u[, 1:2, drop = FALSE], 2L,
                      decomposition$d[1:2], `*`)
    rownames(position) <- states
    mds[[ct]] <- data.frame(cell_type = ct, state = rownames(position),
                            MDS1 = position[, 1L], MDS2 = position[, 2L],
                            row.names = NULL)
    centroids[[ct]] <- center
    sampled_cells[[ct]] <- data.frame(cell_type = ct, state = labels, cell_id = ids,
                                      row.names = NULL)
    pca[[ct]] <- fit
  }
  if (length(metrics) == 0L) stop("No cell types passed the analysis requirements")
  list(metrics = do.call(rbind, metrics), dispersion = do.call(rbind, dispersions),
       pairwise_distances = do.call(rbind, pairs), mds = do.call(rbind, mds),
       centroids = centroids, sampled_cells = do.call(rbind, sampled_cells), pca = pca)
}
