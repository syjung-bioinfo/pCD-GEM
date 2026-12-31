# Genome-Scale Metabolic Model Reconstruction

Sample-specific genome-scale metabolic model (GEM) reconstruction and LAD flux prediction for
the 147 rectal biopsy samples (55 controls, 92 CD) on two independent human reference models:
Recon 2M.2 (`recon2m2/`) and Human-GEM v2.0.1 (`human2/`). Both arms can be run independently.

## Recon 2M.2 (`recon2m2/`)

### Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `recon2m2/tinit_lad_reconstruction.sh` | Run sample-specific tINIT reconstruction and LAD flux fitting via `tf_metabolism.py`. |

### Usage

```bash
sh gem_reconstruction/recon2m2/tinit_lad_reconstruction.sh
```

---

## Human-GEM v2 (`human2/`)

### Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `human2/input_id_mapping.py` | Translate expression matrices and pipeline resources to Human-GEM v2 identifiers. |
| 2 | `human2/sample_input_preparation.py` | Prepare per-sample metabolic gene expression inputs for ftINIT. |
| 3 | `human2/matlab/ftinit_preparation.m` | Build `prepData.mat` from Human-GEM v2 and essential metabolic tasks. |
| 4 | `human2/matlab/prepdata_id_fix.m` | Add the missing `id` field required by RAVEN's `ftINIT` to `prepData.mat`. |
| 5 | `human2/matlab/ftinit_reconstruction.m` | Run per-sample ftINIT and task gap-filling (calls `failed_task_gap_filling.m`). |
| 6 | `human2/matlab/essential_task_check.m` | *(Optional)* Verify that all reconstructed models pass the 57 essential tasks (uses `task_balance_netting.m`). |
| 7 | `human2/model_viability_check.py` | Rebuild SBML models (`functional_*.xml`) from ftINIT reaction lists and verify growth. |
| 8 | `human2/human2_pipeline.py` | Fit LAD reaction fluxes (`flux`) and pool per-condition flux matrices (`collect`). |

### Usage

Run all commands from the repository root:

```bash
python gem_reconstruction/human2/input_id_mapping.py
python gem_reconstruction/human2/sample_input_preparation.py pediatric_GSE117993/ftinit_lad

matlab -batch "run('gem_reconstruction/human2/matlab/ftinit_preparation.m')"
matlab -batch "run('gem_reconstruction/human2/matlab/prepdata_id_fix.m')"
HUMAN2_COND=Control matlab -batch "run('gem_reconstruction/human2/matlab/ftinit_reconstruction.m')"
HUMAN2_COND=CD      matlab -batch "run('gem_reconstruction/human2/matlab/ftinit_reconstruction.m')"
# Optional task check:
matlab -batch "run('gem_reconstruction/human2/matlab/essential_task_check.m')"

python gem_reconstruction/human2/model_viability_check.py --condition Control
python gem_reconstruction/human2/model_viability_check.py --condition CD
python gem_reconstruction/human2/human2_pipeline.py flux --condition Control
python gem_reconstruction/human2/human2_pipeline.py flux --condition CD
python gem_reconstruction/human2/human2_pipeline.py collect
```

## Inputs and Outputs

- **Inputs**
  - `data/input_data/{Control,CD}_entrez_tpm.csv.gz`
  - `tf_metabolism/data/Recon2M.2_Entrez_Gene_BIGG.xml` (Recon 2M.2)
  - `data/human2/reference/Human-GEM/` (Human-GEM v2.0.1), `RAVEN/`, and Gurobi (`GUROBI_HOME` or MATLAB path) (Human-GEM v2)
- **Outputs**
  - `data/recon2m2/cd_vs_control/`: sample-specific Recon 2M.2 SBML models and LAD fluxes (`flux1.csv`, `flux2.csv`)
  - `data/human2/results/pediatric_GSE117993/ftinit_lad/`: Human-GEM v2 SBML models (`models_{Control,CD}/`) and pooled fluxes (`flux_{Control,CD}.csv`)
