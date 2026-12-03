# Transcriptional rescue analysis

Scripts for the **rescue component** of the mesoderm and maxilla transcriptional-state analyses. Both scripts use three conditions (WT, disease and treatment) for cell balancing, feature selection, and PCA before calculating rescue. 

The associated preprint is [*Spatial stromal injury programs uncouple bone formation and resorption in myeloproliferative neoplasms*](https://www.biorxiv.org/content/10.64898/2026.03.19.712939v1).

## What the scripts do

Each script requires a Seurat object with the conditions (`integration_group`) and cell annotation (`CellTypeNEW`) metadata columns. For each cell type with all required conditions, it:

1. Samples an equal number of cells per state, up to 3,000 per state.
2. Uses the RNA assay, joins the Seurat layers, normalizes expression, selects 2,000 variable features by `vst`, scales those features, and fits a 30-PC PCA.
3. Calculates state centroids in that cell-type-specific PCA space.
4. Calculates rescue metrics and writes the rescue-fraction and off-axis treatment plots.

The rescue analysis uses three conditions: WT, Jak2vf (Vehicle), and TAX2. 


## Rescue definitions

For state centroids in PC space, let:

```text
D = centroid(TAX2_vehicle) - centroid(WT)
T = centroid(TAX2) - centroid(TAX2_vehicle)

rescue_distance = T · (-D / ||D||)
rescue_fraction = rescue_distance / ||D||
orthogonal_treatment_distance = norm(T + rescue_distance * D / norm(D))
```
![Transcriptional rescue vector schematic](figures/transcriptional_rescue_vectors2.png)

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


Positive `rescue_fraction` means movement toward WT along the WT-to-vehicle axis. The off-axis distance records movement perpendicular to that axis. `global_rescue_fraction` compares full Euclidean distances to WT; the mesoderm script also plots it.

## Maxilla transcriptional rescue (maxilla).

![Maxilla rescue fraction by cell type](figures/rescue_fraction.png)


## Requirements

- R 4.1 or later
- Seurat 5
- ggplot2


## Run

Run from the repository root, passing your own `.rds` Seurat object and an output directory:

```sh
Rscript scripts/transcriptional_state_meso.R path/to/meso_analysis.rds results/meso
Rscript scripts/transcriptional_state_maxilla.R path/to/maxilla_merged.rds results/maxilla_3state
```



Each script writes `rescue_metrics.csv`, `sampled_cells.csv`, and PDF and PNG versions of `rescue_fraction` and `rescue_offaxis` to its output directory. Input objects must have the state labels listed above in `integration_group`.

## Scope and reproducibility

These are the shared-code versions of the manuscript's rescue calculations.

The small test in `tests/test_rescue_core.R` checks the rescue geometry independently of Seurat. 
## License

Please cite in case you reuse the code.
