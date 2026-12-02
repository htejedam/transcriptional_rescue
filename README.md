# Transcriptional State Architecture

An R workflow for quantifying transcriptional differences between experimental states in single-cell RNA-seq data.

For each cell type, the workflow places cells from four states into a shared PCA space and calculates:

- Disease-associated transcriptional displacement
- Within-state transcriptional dispersion
- Treatment movement back toward the reference state
- Treatment effects orthogonal to the disease axis
- Pairwise distances and four-state geometry

## Example states

The example uses:

1. WT
2. JAK2V617F
3. Vehicle
4. TAX2

State names can be changed when calling the analysis function.

## Method

Let $\mu_s$ be the centroid of state $s$ in PCA space.

The disease-associated vector is:

$$
D = \mu_{\mathrm{Vehicle}} - \mu_{\mathrm{WT}}
$$

The treatment vector is:

$$
T = \mu_{\mathrm{TAX2}} - \mu_{\mathrm{Vehicle}}
$$

The signed rescue distance is the projection of the treatment vector toward WT:

$$
d_{\mathrm{rescue}} = T \cdot \left(-\frac{D}{\lVert D\rVert}\right)
$$

The rescue fraction compares that distance with the full WT-to-Vehicle displacement:

$$
f_{\mathrm{rescue}} = \frac{d_{\mathrm{rescue}}}{\lVert D\rVert}
$$

A positive rescue fraction indicates movement toward WT along the disease axis. It does not imply that the treated state is identical to WT, because treatment may also move cells in other directions.

## Run the example

The example uses synthetic data and requires R:

```bash
Rscript scripts/example_analysis.R
```

Results and PDF figures are written to `example_output/`.

## Use your own data

Supply a numeric gene-by-cell expression matrix and a metadata table whose row names match the cell IDs:

```r
source("R/state_architecture.R")

results <- calculate_state_architecture(
  expression = my_expression_matrix,
  metadata = my_metadata,
  state_col = "State",
  celltype_col = "CellType",
  reference_state = "WT",
  intermediate_state = "JAK2V617F",
  disease_state = "Vehicle",
  treatment_state = "TAX2"
)

results$metrics
results$dispersion
results$pairwise_distances
results$mds
```

An optional Seurat adapter is provided in `R/seurat_adapter.R`.

## Repository contents

- `R/state_architecture.R` — analysis functions
- `R/plotting_functions.R` — plots
- `R/seurat_adapter.R` — optional Seurat data extraction
- `scripts/example_analysis.R` — runnable synthetic example

## Scope

This repository is a starter implementation of the method. The included data are synthetic. Before using it for a study, confirm that the preprocessing, features, PCA settings, sampling, and statistical approach match the original analysis. Cell-level permutation results should not be treated as donor-level significance tests.


## Related publication

The disease-axis rescue analysis and associated rescue plots were used in the bioRxiv preprint [*Spatial stromal injury programs uncouple bone formation and resorption in myeloproliferative neoplasms*](https://www.biorxiv.org/content/10.64898/2026.03.19.712939v1).

The synthetic data provided is not part from the preprint, and therefore, this repository does not reproduce the full published analysis.
