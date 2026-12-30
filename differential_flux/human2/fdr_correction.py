"""Add a Benjamini-Hochberg FDR column (statsmodels fdrcorrection on P) to the comparison
tables of flux_comparison.py, which statistical_comparison does not return.

  python differential_flux/human2/fdr_correction.py
"""

import os
import sys

import pandas as pd
from statsmodels.stats.multitest import fdrcorrection

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flux_comparison import OUT  # noqa: E402

TABLES = ['All_flux_comparison_CD2_vs_CD1', 'All_flux_comparison']

for name in TABLES:
    src = os.path.join(OUT, '%s.csv' % name)
    if not os.path.isfile(src):
        print('%s: missing, skipped' % name)
        continue
    df = pd.read_csv(src, index_col=0)
    _, fdr = fdrcorrection(df['P'].values)
    df['FDR'] = fdr
    dst = os.path.join(OUT, '%s_fdr.csv' % name)
    df.to_csv(dst)
    print('%s -> %s  (%d rows, FDR<0.05: %d)' % (name, os.path.basename(dst), len(df), int((fdr < 0.05).sum())))
