#!/usr/bin/env python3
"""Reaction-level flux and proximity score under one gene's knockdown (MOMA_GENE, default PGK1).

  CD1  = mean of flux_cluster1 (non-inflamed-like)
  WT   = mean of flux_cluster2 (inflamed-like)
  MOMA = mean over the 40 CD 2 models of the knockdown simulation

    g(r)     = WT(r) - CD1(r)
    score(r) = 1 - |mean_s rho(s,r)|,  rho(s,r) = [flux_MOMA(s,r) - CD1(r)] / g(r)
    |g(r)| < 1e-6 gives NA

Output: pathway_flux_plots_gpr/<gene>_ko_flux_<MODE>.csv (Reaction, CD1, WT, MOMA, rho, score)
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from moma_utils import (  # noqa: E402
    PLOTD, cohort_reference, collect_moma, load_flux_clusters, mean_abs,
    reaction_rho)

# MOMA_MODE='KD_r0.1' (90% inhibition, default) or 'KO', the same switch as the other scripts.
MODE = os.environ.get("MOMA_MODE", "KD_r0.1")
GENE = os.environ.get("MOMA_GENE", "PGK1")
GENE_ID = {"PGK1": "5230", "GAPDH": "2597", "TPI1": "7167", "GK": "2710",
           "PHGDH": "26227", "PSAT1": "29968", "PSPH": "5723"}[GENE]
OUT = os.path.join(PLOTD, f"{GENE.lower()}_ko_flux_{MODE}.csv")

RXNS = ["GAPD", "PGK", "TPI", "PGCD", "PSERT", "PSP_L", "GLYK", "r0245",
        "FAS100COA", "FAS120COA", "FAS140COA", "FAS160COA",
        "ACYP", "DPGM", "DPGase", "G3PD1", "ACCOAC", "FAS80COA_L",
        "r0615", "r0616", "r0617", "r0618",
        # Glycerate shunt and methylglyoxal, which open under GAPDH/TPI1/GK perturbation
        "r0246", "r0393", "r0339", "r0340", "r0926", "GLYCK2", "MGSA"]

def main():
    f1, f2 = load_flux_clusters()
    # All three conditions are cohort means of |flux|, the same convention as the
    # pathway level, so the two levels stay comparable.
    C, W, gap = cohort_reference(f1, f2, RXNS)
    moma = collect_moma(MODE, list(f2.columns), RXNS, [GENE_ID])
    if GENE_ID not in moma:
        raise SystemExit(f"{GENE}({GENE_ID}) has no MOMA result — check whether the column was dropped as lethal")

    M = mean_abs(moma[GENE_ID])
    # rho is signed: 1 unchanged, 0 at CD 1, < 0 past CD 1, > 1 further away than CD 2.
    rho = reaction_rho(M, C, gap)
    df = pd.DataFrame(dict(Reaction=RXNS, CD1=C.values, WT=W.values, MOMA=M.values,
                           rho=rho.values, score=1 - np.abs(rho.values)))
    df.to_csv(OUT, index=False)
    print(f"Saved: {OUT}  ({moma[GENE_ID].shape[1]} MOMA samples)")
    print(df.round(3).to_string(index=False))

if __name__ == "__main__":
    main()
