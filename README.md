# Transcriptional rescue analysis

Cleaned R scripts for the **rescue component** of the mesoderm and maxilla transcriptional-state analyses. Both scripts now select the same three states for cell balancing, feature selection, and PCA before calculating rescue. This repository does not present the full displacement, dispersion, null-model, or MDS workflows from the original working scripts.

The associated preprint is [*Spatial stromal injury programs uncouple bone formation and resorption in myeloproliferative neoplasms*](https://www.biorxiv.org/content/10.64898/2026.03.19.712939v1).

## What the scripts do

Each script requires a Seurat object with `integration_group` and `CellTypeNEW` metadata columns. For each cell type with all required states, it:

1. Samples an equal number of cells per state, up to 3,000 per state (`set.seed(123)`).
2. Uses the RNA assay, joins Seurat v5 layers when applicable, normalizes expression, selects 2,000 variable features by `vst`, scales those features, and fits a 30-PC PCA.
3. Calculates state centroids in that cell-type-specific PCA space.
4. Calculates rescue metrics and writes the rescue-fraction and off-axis treatment plots.

Both datasets contain four biological states, but the rescue analysis uses three: WT, `TAX2_vehicle`, and TAX2. The mesoderm script uses `WT`; the maxilla script uses `Maxilla_WT`. The mesoderm script requires at least 15 cells per state and the maxilla script at least 14. The fourth state is excluded before balancing, feature selection, and PCA in **both** scripts.

**Change from the original maxilla working script:** it included `Maxilla_JAK2V617F` when balancing cells and fitting PCA. Excluding that state can change the selected cells, variable genes, PCA coordinates, and rescue estimates. Rerun the revised maxilla script on the study object and compare its output with the submitted figure before using it as the manuscript analysis.

Maxilla cells labeled `Low Q` or `Low Q Cycling erythroid progenitors` are excluded, matching the original working script.

## Rescue definitions

For state centroids in PC space, let:

```text
D = centroid(TAX2_vehicle) - centroid(WT)
T = centroid(TAX2) - centroid(TAX2_vehicle)

rescue_distance = T · (-D / ||D||)
rescue_fraction = rescue_distance / ||D||
orthogonal_treatment_distance = norm(T + rescue_distance * D / norm(D))
global_rescue_fraction = 1 - ||centroid(TAX2) - centroid(WT)|| / ||D||
```

Positive `rescue_fraction` means movement toward WT along the WT-to-vehicle axis. The off-axis distance records movement perpendicular to that axis. `global_rescue_fraction` compares full Euclidean distances to WT; the mesoderm script also plots it.

## Requirements

- R 4.1 or later
- Seurat 5 (including SeuratObject); the mesoderm script uses `Assay5`
- ggplot2
- ggrepel is optional for non-overlapping labels on the off-axis plot

No study data or Seurat object is included.

## Run

Run from the repository root, passing your own `.rds` Seurat object and an output directory:

```sh
Rscript scripts/transcriptional_state_meso.R path/to/meso_analysis.rds results/meso
Rscript scripts/transcriptional_state_maxilla.R path/to/maxilla_merged.rds results/maxilla_3state
```

Alternatively, if `maxilla_merged` is already loaded in RStudio, set the working directory to the repository root and run:

```r
source("scripts/transcriptional_state_maxilla.R")
```

That writes to `results/maxilla_3state/`.

Each script writes `rescue_metrics.csv`, `sampled_cells.csv`, and PDF and PNG versions of `rescue_fraction` and `rescue_offaxis` to its output directory. The mesoderm script also writes `global_rescue` plots, as in the original working script. The CSV of sampled cell IDs records the random balancing step. Input objects must have the state labels listed above in `integration_group`.

## Scope and reproducibility

These are cleaned, shared-code versions of the manuscript's rescue calculations. The state labels, cell-count thresholds, feature count, PC count, and seed follow the supplied working scripts. The revised maxilla workflow intentionally fits PCA on three states instead of the four used in the original working script. The original scripts also calculated displacement, dispersion, and state architecture; those sections are omitted here to match the rescue plots being reported.

The numerical output cannot be verified against the manuscript without the study's Seurat objects and package versions. The small test in `tests/test_rescue_core.R` checks the rescue geometry independently of Seurat. Before claiming that these scripts reproduce the manuscript figures exactly, rerun them on the study objects and compare the resulting metrics and plots with the submitted figures.

## License

No license is included. Add one if you want to grant others permission to reuse the code.
