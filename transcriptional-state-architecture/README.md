# Transcriptional State Architecture

An R workflow for comparing cell-state centroids in a shared, cell-type-specific PCA space. It measures disease-associated displacement, within-state dispersion, treatment movement toward the reference state, treatment movement orthogonal to the disease axis, and four-state geometry.

This repository is a **starter implementation** based on the method discussed in the linked conversation. It uses synthetic data and does not contain study data or claim to reproduce the original analysis. Review the preprocessing, sampling, and inference choices against your study before using results in a manuscript.

## States and definitions

The example uses `WT`, `JAK2V617F`, `Vehicle`, and `TAX2`. The function accepts other names. For each cell type, it draws the same number of cells from every state, then fits one PCA to those cells. All comparisons for that cell type use that PCA space.

Let `mu_s` be the centroid of state `s` in PCA coordinates. Define:

```text
D = mu_Vehicle - mu_WT                  disease-associated vector
T = mu_TAX2 - mu_Vehicle               treatment vector
d_rescue = T · (-D / ||D||)            signed rescue distance
f_rescue = d_rescue / ||D||            rescue fraction
T_orth = T - (T · D / ||D||²) D         orthogonal treatment vector
d_orth = ||T_orth||                    orthogonal treatment distance
```

Positive rescue points toward WT along the disease axis; negative rescue points farther away. A fraction of `1` spans the full WT-to-Vehicle distance **along that axis**, even if orthogonal movement leaves TAX2 far from WT. The JAK2 position is the projection of `mu_JAK2V617F - mu_WT` onto `D`, divided by `||D||²`; `0` is WT and `1` is Vehicle on that axis.

Dispersion is the root mean squared Euclidean distance of cells from their own state centroid in PCA space. Displacement is `||D||`. A label-permutation null for WT versus Vehicle is included as a descriptive cell-level comparison. It is **not** a biological-replicate significance test; cells from the same donor or sample are dependent.

## Requirements

- R 4.1 or later (base R only for the core analysis and plots)
- A numeric gene-by-cell expression matrix and cell metadata
- Preferably normalized and transformed expression appropriate for PCA; choose genes before running the function

No package lockfile is included because package versions for the original study were not available. The optional Seurat adapter uses an installed Seurat package.

## Run the synthetic example

From the repository root:

```sh
Rscript scripts/example_analysis.R
```

It generates synthetic data, writes metrics to `example_output/`, and saves four PDF plots. These files are ignored by Git.

## Use your own data

```r
source("R/state_architecture.R")

results <- calculate_state_architecture(
  expression = my_expression_matrix,   # genes x cells
  metadata = my_metadata,               # row names = cell IDs
  state_col = "State",
  celltype_col = "CellType",
  reference_state = "WT",
  intermediate_state = "JAK2V617F",
  disease_state = "Vehicle",
  treatment_state = "TAX2",
  n_pcs = 20,
  min_cells_per_state = 20,
  n_permutations = 199,
  seed = 1
)

results$metrics
results$dispersion
results$pairwise_distances
results$mds
```

The function samples down to the smallest state **within each cell type**. `sampled_cells` records the selected cell IDs. For production analysis, assess sampling stability across seeds and perform inference at the donor or sample level.

### Seurat object

`R/seurat_adapter.R` extracts an expression matrix and metadata; it does not rerun Seurat integration. Check that the selected assay and layer/slot represent the expression values you intend to compare.

```r
source("R/seurat_adapter.R")
input <- input_from_seurat(seurat_object, assay = "RNA", layer = "data")
results <- calculate_state_architecture(input$expression, input$metadata)
```

For Seurat v4, use `slot = "data"` instead of `layer`. The adapter requires a single matrix for the requested layer or slot.

## Output columns

- `metrics`: disease displacement, permutation p value, rescue distance/fraction, orthogonal distance, treatment distance, and intermediate-state axial position.
- `dispersion`: root mean squared distance to each state centroid.
- `pairwise_distances`: Euclidean distances among all state centroids.
- `mds`: two-dimensional classical MDS coordinates of the four centroids. MDS is for display; calculations use the full retained PCA space.
- `centroids`, `sampled_cells`, `pca`: additional per-cell-type results for inspection.

## Study-specific decisions to review

The original pipeline may have used particular integration, features, PC count, replicate handling, and null models. Those choices were not specified in the accessible conversation. This implementation fits PCA independently per cell type from the supplied expression matrix. Confirm those decisions and add your study's provenance before publishing this as a reproducible analysis.

## License and citation

Add a license and author/citation metadata once you choose the terms and know the correct author information. No license is granted by this starter repository as written.
