# pCD-GEM

This repository contains the analysis code for genome-scale metabolic modeling of rectal biopsy
transcriptomes from pediatric Crohn's disease (CD).

## Requirements

- Python 3.9 with the packages in `environment.yml`
- R 4.4.2 with the packages in `r-packages.txt`
- [Gurobi](https://www.gurobi.com) 12.0.2, which requires a license (free for academic use)
- MATLAB R2026a with [RAVEN](https://github.com/SysBioChalmers/RAVEN) 2.11.3
- [ARACNe-AP](https://github.com/califano-lab/ARACNe-AP) with Java 8

RAVEN and ARACNe-AP are expected at the repository root (`RAVEN/`, `ARACNe-AP/`). For the
Human-GEM v2 MATLAB scripts, set `GUROBI_HOME` (or add Gurobi's `matlab/` directory to the
MATLAB path).

## Installation

```bash
git clone https://github.com/syjung-bioinfo/pCD-GEM.git
cd pCD-GEM
conda env create -f environment.yml
conda activate ibd-gem
patch -p1 -d "$(python -c 'import cobra, os; print(os.path.dirname(os.path.dirname(cobra.__file__)))')" < patches/cobra-0.5.4.patch
```

cobra 0.5.4 needs the two fixes in `patches/` (see `patches/README.md`).

## Data

The input expression matrices are provided in `data/input_data/`. From Zenodo
(https://doi.org/10.5281/zenodo.25778066), extract the GSE290695 Seurat object
(`rectum_treatment_naive_CD.rds`, in `input_data.zip`) into `data/input_data/` and the knockdown
target tables (`Recon2M2_GEMs/knockdown_targets/*.csv`, in `Recon2M2_GEMs.zip`) into
`data/recon2m2/cd2_vs_cd1/`. Human-GEM v2.0.1 goes into `data/human2/reference/Human-GEM`.

```bash
git clone --branch v2.0.1 https://github.com/SysBioChalmers/Human-GEM.git data/human2/reference/Human-GEM
```

Recon 2M.2 is provided in `tf_metabolism/data/Recon2M.2_Entrez_Gene_BIGG.xml`, with pathways
assigned to 143 of the 520 reactions annotated as "Unassigned"; pathway enrichment uses this
annotation.

The models, fluxes and knockdown simulations reported in the paper are archived in the same
Zenodo record.

## Repository structure

```
gene_regulatory_network/   ARACNe-AP networks, msVIPER and master regulators
gem_reconstruction/        sample-specific GEMs on Recon 2M.2 and Human-GEM v2, LAD flux
differential_flux/         differential flux, CD strata and pathway enrichment
knockdown_simulation/      MOMA knockdown and proximity scores
single_cell_analysis/      GSE290695 donor pseudobulk, voom and GSVA
tf_metabolism/             tINIT, LAD and MOMA implementation used by the scripts
```

## Usage

Scripts are run from the repository root, folder by folder in the order listed above (see each
folder's `README.md` for script execution order). Results are written to `data/` (see
`data/README.md`).

## License

This project is licensed under the GNU Affero General Public License v3.0. See `LICENSE`.
