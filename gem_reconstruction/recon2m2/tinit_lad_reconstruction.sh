#!/bin/sh
# tINIT reconstruction and LAD flux fitting on Recon 2M.2. Run from the repository root.
python tf_metabolism.py \
    -o data/recon2m2/cd_vs_control \
    -c1 data/input_data/Control_entrez_tpm.csv.gz \
    -c2 data/input_data/CD_entrez_tpm.csv.gz
