# Geometry used by both manuscript analyses. No Seurat dependency.

rescue_from_centroids <- function(centroids, reference_state, disease_state,
                                  treatment_state) {
  if (!is.matrix(centroids) || !is.numeric(centroids) ||
      is.null(rownames(centroids)) || any(!is.finite(centroids))) {
    stop("centroids must be a finite numeric matrix with state row names")
  }
  states <- c(reference_state, disease_state, treatment_state)
  if (anyDuplicated(states) || !all(states %in% rownames(centroids))) {
    stop("reference, disease and treatment must be distinct rows in centroids")
  }
  reference <- centroids[reference_state, ]
  disease <- centroids[disease_state, ]
  treatment <- centroids[treatment_state, ]
  D <- disease - reference
  T <- treatment - disease
  disease_distance <- sqrt(sum(D^2))
  if (!is.finite(disease_distance) || disease_distance < 1e-12) {
    stop("Reference and disease centroids overlap: rescue axis is undefined")
  }
  treatment_distance <- sqrt(sum(T^2))
  rescue_distance <- -sum(T * D) / disease_distance
  orthogonal_vector <- T + rescue_distance * D / disease_distance
  treatment_to_reference <- sqrt(sum((treatment - reference)^2))
  c(
    disease_distance = disease_distance,
    treatment_distance = treatment_distance,
    rescue_distance = rescue_distance,
    rescue_fraction = rescue_distance / disease_distance,
    orthogonal_treatment_distance = sqrt(sum(orthogonal_vector^2)),
    treatment_direction_cosine = if (treatment_distance > 0)
      rescue_distance / treatment_distance else NA_real_,
    fraction_treatment_on_disease_axis = if (treatment_distance > 0)
      abs(rescue_distance) / treatment_distance else NA_real_,
    treatment_to_reference_distance = treatment_to_reference,
    residual_disease_fraction = treatment_to_reference / disease_distance,
    global_rescue_fraction = 1 - treatment_to_reference / disease_distance
  )
}
