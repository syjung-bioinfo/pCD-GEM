# Gene Regulatory Network Analysis

Gene regulatory network (GRN) inference and master regulator analysis on the pediatric Crohn's
disease (CD) rectal biopsy cohort (GSE117993) using ARACNe-AP and msVIPER.

## Scripts

| Step | Script | Description |
|---|---|---|
| 1 | `expression_split.py` | Split the GSE117993 TPM matrix into Control and CD expression matrices. |
| 2 | `aracne_network_inference.sh` | Infer Control and CD regulatory networks with ARACNe-AP (100 bootstraps, `p < 1e-8`). |
| 3 | `regulon_construction.R` | Build VIPER regulons and compute regulator out-degree (hub) tables. |
| 4 | `msviper_analysis.R` | Score differential regulator activity (CD vs Control) with 100 bootstrap signatures. |
| 5 | `master_regulator_selection.R` | Prioritize key CD master regulators using Open Targets CD association scores. |

## Usage

Run all commands from the repository root:

```bash
python gene_regulatory_network/expression_split.py
bash gene_regulatory_network/aracne_network_inference.sh
Rscript gene_regulatory_network/regulon_construction.R
Rscript gene_regulatory_network/msviper_analysis.R
Rscript gene_regulatory_network/master_regulator_selection.R
```

## Inputs and Outputs

- **Inputs**
  - `data/input_data/GSE117993_expression_matrix.csv.gz`, `Control_entrez_tpm.csv.gz`, `CD_entrez_tpm.csv.gz`
  - `gene_regulatory_network/data/regulators.txt`, `open_targets_CD.json`
  - `ARACNe-AP/aracne.jar` (Java 8)
- **Outputs (`data/grn/`)**
  - `tpm_matrix_{Control,CD}.txt`, `network_{Control,CD}.txt`
  - `outputs/regulon_{Control,CD}.rds`, `outputs/hub_{Control,CD}.csv`
  - `msviper_results_CD_vs_Control.csv`, `high_nes_regulators_top200_targets_CD.csv`
