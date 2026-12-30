"""Split the GSE117993 TPM matrix into the control and CD matrices read by ARACNe-AP and VIPER."""
import os

import pandas as pd

OUT = 'data/grn'

full = pd.read_csv('data/input_data/GSE117993_expression_matrix.csv.gz', index_col=0)
os.makedirs(OUT, exist_ok=True)
for group in ('Control', 'CD'):
    samples = set(pd.read_csv('data/input_data/%s_entrez_tpm.csv.gz' % group, index_col=0, nrows=0).columns)
    columns = [c for c in full.columns if c in samples]
    full[columns].to_csv(os.path.join(OUT, 'tpm_matrix_%s.txt' % group), sep='\t', index_label='Gene')
