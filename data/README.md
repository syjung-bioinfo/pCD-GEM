# Data

`input_data/` holds the inputs. `rectum_treatment_naive_CD.rds` and the knockdown target tables
in `recon2m2/cd2_vs_cd1/` come from Zenodo, and Human-GEM v2.0.1 goes in
`human2/reference/Human-GEM`. Everything else is written by the scripts.

    data/
    ├── input_data/          expression matrices, GSE290695 Seurat object
    ├── grn/                 gene regulatory network
    ├── recon2m2/
    │   ├── cd_vs_control/   Recon 2M.2 models and flux, Control vs CD
    │   └── cd2_vs_cd1/      CD 1 vs CD 2, knockdown simulation
    ├── human2/
    │   ├── reference/       Human-GEM v2.0.1
    │   └── results/         Human-GEM v2 models and flux
    └── singlecell/          single-cell analysis
