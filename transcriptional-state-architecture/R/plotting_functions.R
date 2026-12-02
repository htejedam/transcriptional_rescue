# Base-R plots for calculate_state_architecture() output.

plot_displacement_dispersion <- function(results) {
  m <- results$metrics
  d <- results$dispersion
  mean_disp <- aggregate(d$dispersion, list(cell_type = d$cell_type), mean)
  names(mean_disp)[2L] <- "mean_dispersion"
  z <- merge(m, mean_disp, by = "cell_type")
  plot(z$disease_displacement, z$mean_dispersion,
       xlab = "WT–Vehicle centroid displacement",
       ylab = "Mean within-state dispersion", pch = 19, col = "#26708A")
  text(z$disease_displacement, z$mean_dispersion, labels = z$cell_type, pos = 3)
  invisible(z)
}

plot_rescue <- function(results) {
  m <- results$metrics
  barplot(m$rescue_fraction, names.arg = m$cell_type, las = 2,
          ylab = "Rescue fraction", col = "#549B83")
  abline(h = 0, lty = 2)
  invisible(m)
}

plot_intermediate_position <- function(results) {
  m <- results$metrics
  dotchart(m$intermediate_axis_position, labels = m$cell_type,
           xlab = "Intermediate position on WT–Vehicle axis", pch = 19,
           col = "#A56369")
  abline(v = c(0, 1), lty = 2, col = "grey50")
  invisible(m)
}

plot_four_state_mds <- function(results, cell_type) {
  z <- results$mds[results$mds$cell_type == cell_type, , drop = FALSE]
  if (nrow(z) != 4L) stop("cell_type must identify a result with four states")
  plot(z$MDS1, z$MDS2, type = "n", xlab = "MDS 1", ylab = "MDS 2",
       main = cell_type)
  points(z$MDS1, z$MDS2, pch = 19, col = c("#26708A", "#A56369", "#555555", "#549B83"))
  text(z$MDS1, z$MDS2, labels = z$state, pos = 3)
  invisible(z)
}
