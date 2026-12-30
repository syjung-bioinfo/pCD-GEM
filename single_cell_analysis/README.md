# Single-Cell Transcriptomic Analysis

Cell-type-resolved validation on the treatment-naive pediatric CD rectal single-cell RNA-seq
cohort (GSE290695; 27 donors — 7 inflamed, 20 non-inflamed — and 64,217 cells across
22 cell types), using donor-level pseudobulk voom/limma and GSVA comparing inflamed versus
non-inflamed mucosa.

## Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `pseudobulk_comparison.R` | Donor pseudobulk voom/limma differential expression, cell-type GSVA and cell-type composition. |
| 2 | `donor_gsva_score.R` | Per-donor glycolysis and fatty acid oxidation (FAO) GSVA scores and batch-adjusted group effects. |
| 3 | `donor_gsva_score_all_celltypes.R` | Extend per-donor glycolysis and FAO GSVA scoring to all 22 cell types. |
| 4 | `gene_set_fold_change.R` | Compute mean voom log2 fold change of glycolysis and FAO genes per cell type. |
| 5 | `pseudobulk_gene_expression.R` | Compute per-donor pseudobulk log2 CPM of the seven candidate genes across cell types. |

## Usage

Run all commands from the repository root:

```bash
Rscript single_cell_analysis/pseudobulk_comparison.R
Rscript single_cell_analysis/donor_gsva_score.R
Rscript single_cell_analysis/donor_gsva_score_all_celltypes.R
Rscript single_cell_analysis/gene_set_fold_change.R
Rscript single_cell_analysis/pseudobulk_gene_expression.R
```

## Inputs and Outputs

- **Inputs**
  - `data/input_data/rectum_treatment_naive_CD.rds` (annotated GSE290695 Seurat object from Zenodo)
- **Outputs (`data/singlecell/results/`)**
  - `pseudobulk_voom_ct22.csv`, `GSVA_ct22.csv`, `celltype_proportion_{donor,group}.csv`
  - `GSVA_scores_donor.csv`, `GSVA_effects.csv`, `GSVA_scores_donor_allcelltypes.csv`
  - `glycolysis_vs_FAO_voom.csv`, `pseudobulk_logCPM_module.csv`
