# Differential Flux Analysis

Differential reaction flux testing, metabolic stratification of Crohn's disease (CD) patients
into CD 1 (non-inflamed-like) and CD 2 (inflamed-like) strata, unimodality testing, pathway
enrichment, and replication on Human-GEM v2.

## Recon 2M.2 (`recon2m2/`)

### Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `recon2m2/cd_control_comparison.py` | CD vs Control differential flux (`p < 0.05`, `|r_rb| > 0.5`), pathway enrichment, flux sum and gene-subsystem flux. |
| 2 | `recon2m2/cd_stratification.py` | Partition CD samples into CD 1 and CD 2 using k-means (`k = 2`) on standardized differential fluxes. |
| 3 | `recon2m2/unimodality_test.py` | Silverman critical-bandwidth test for unimodality along PC1–3 and the CD 1–CD 2 centroid axis. |
| 4 | `recon2m2/stratum_comparison.py` | CD 2 vs CD 1 differential flux, flux sum, gene-subsystem flux, pathway enrichment, PCA and UMAP. |
| — | `recon2m2/stratum_enrichment.py` | *(Optional)* Re-run only the differential reaction and pathway enrichment step of `stratum_comparison.py`. |

### Usage

Run all commands from the repository root:

```bash
python differential_flux/recon2m2/cd_control_comparison.py
python differential_flux/recon2m2/cd_stratification.py
python differential_flux/recon2m2/unimodality_test.py
python differential_flux/recon2m2/stratum_comparison.py
```

---

## Human-GEM v2 (`human2/`)

Run after the Recon 2M.2 steps above, as these scripts evaluate replication and concordance
against the Recon 2M.2 strata and differential reactions.

### Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `human2/flux_comparison.py` | CD vs Control and CD 2 vs CD 1 differential flux, k-means stratification, marker genes and Recon 2M.2 recovery. |
| 2 | `human2/fdr_correction.py` | Add Benjamini–Hochberg FDR values to the `flux_comparison.py` tables. |
| 3 | `human2/direction_concordance.py` | Test reaction-level direction concordance between Human-GEM v2 and Recon 2M.2. |

### Usage

```bash
python differential_flux/human2/flux_comparison.py
python differential_flux/human2/fdr_correction.py
python differential_flux/human2/direction_concordance.py
```

## Inputs and Outputs

- **Inputs**
  - `data/recon2m2/cd_vs_control/{flux1.csv,flux2.csv}`
  - `data/human2/results/pediatric_GSE117993/ftinit_lad/flux_{Control,CD}.csv`
  - `data/input_data/GSE117993_expression_matrix.csv.gz` (marker genes in `human2/flux_comparison.py`)
  - `data/recon2m2/cd2_vs_cd1/enriched_pathway_reactions_CD.csv` (from Zenodo, for `direction_concordance.py`)
- **Outputs**
  - `data/recon2m2/cd_vs_control/`: `Differential_fluxes.csv`, pathway enrichment, flux sum and gene-subsystem tables
  - `data/recon2m2/cd2_vs_cd1/`: `CD_cluster_rxn_flux.csv`, `flux_cluster{1,2}.csv`, stratum differential fluxes, PCA/UMAP embeddings
  - `data/human2/results/pediatric_GSE117993/ftinit_lad/analysis/`: Human-GEM v2 comparison tables, FDR-corrected tables and direction concordance
