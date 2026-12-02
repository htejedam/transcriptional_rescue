source("R/rescue_core.R")

centroids <- rbind(WT = c(0, 0), TAX2_vehicle = c(10, 0), TAX2 = c(5, 3))
actual <- rescue_from_centroids(centroids, "WT", "TAX2_vehicle", "TAX2")
stopifnot(
  isTRUE(all.equal(unname(actual["disease_distance"]), 10)),
  isTRUE(all.equal(unname(actual["rescue_distance"]), 5)),
  isTRUE(all.equal(unname(actual["rescue_fraction"]), 0.5)),
  isTRUE(all.equal(unname(actual["orthogonal_treatment_distance"]), 3)),
  isTRUE(all.equal(unname(actual["global_rescue_fraction"]), 1 - sqrt(34) / 10))
)

cat("Rescue geometry checks passed.\n")
