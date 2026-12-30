# In Silico Knockdown Simulation

Destination-based single-gene knockout (KO) and graded knockdown (KD) screening on the 40
inflamed-like (CD 2) Recon 2M.2 models using GPR-constrained MOMA, followed by pathway-level
and reaction-level proximity scoring toward the non-inflamed-like (CD 1) state.

## Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `moma_simulation.py` | Run GPR-based MOMA KO (`r = 0`) and KD (`r = 0.1`–`0.9`) simulations on all 40 CD 2 models. |
| 2 | `pathway_flux_summary.py` | Aggregate per-sample pathway-level fluxes across CD 1, CD 2 WT and MOMA KO/KD runs. |
| 3 | `proximity_score_calculation.py` | Compute self-excluded pathway proximity scores across candidate genes. |
| 4 | `reaction_proximity_score.py` | Compute reaction-level flux and proximity scores for a single candidate gene (default: `PGK1`). |
| — | `moma_utils.py` | Shared utility module (path conventions, cohort references and `rho` calculation). |

## Usage

Run all commands from the repository root:

```bash
python knockdown_simulation/moma_simulation.py
python knockdown_simulation/pathway_flux_summary.py
MOMA_MODE=KD_r0.1 python knockdown_simulation/proximity_score_calculation.py
MOMA_MODE=KD_r0.1 MOMA_GENE=PGK1 python knockdown_simulation/reaction_proximity_score.py
```

Environment variables:
- `MOMA_MODE`: simulation mode to score (e.g., `KO`, `KD_r0.1`–`KD_r0.6`; default `KD_r0.1`).
- `MOMA_GENE`: target gene symbol for `reaction_proximity_score.py` (default `PGK1`).

## Inputs and Outputs

- **Inputs**
  - `data/recon2m2/cd_vs_control/condition2/{reconstructed_models,splited_omics_data}`
  - `data/recon2m2/cd2_vs_cd1/{CD_cluster_rxn_flux.csv,flux_cluster1.csv,flux_cluster2.csv}`
  - `data/recon2m2/cd2_vs_cd1/{enriched_pathway_DF_genes_CD.csv,enriched_pathway_reactions_CD.csv}` (from Zenodo)
- **Outputs (`data/recon2m2/cd2_vs_cd1/`)**
  - `targeting_results_gpr/`: KO flux matrices, per-sample GPR maps (`*_gpr_map.csv`) and lethal lists (`*_lethal.csv`)
  - `targeting_results_kd_gpr/r<x>/`: graded KD flux matrices per sample
  - `pathway_flux_plots_gpr/`: per-gene pathway flux tables, `pathway_proximity_scores_selfex_<MODE>.csv`, `<gene>_ko_flux_<MODE>.csv`
