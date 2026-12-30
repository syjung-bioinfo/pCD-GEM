#!/usr/bin/env python3
"""Shared layer for reading the KO/KD MOMA output — path rules, cohort references, rho.

For all three conditions (CD 1 / CD 2 WT / CD 2 MOMA) the per-reaction summary is the mean
of |flux|.
"""
import os

import numpy as np
import pandas as pd

BASE = "data/recon2m2/cd2_vs_cd1"

# Where CD 1 and CD 2 coincide the denominator of rho is zero and the ratio is meaningless.
SHIFT_MIN = 1e-6

# MOMA_VARIANT='gpr' (default) reads moma_simulation.py, which assigns reactions by GPR plus
# the expression call. '' reads the knockout output of tf_metabolism, which has no GPR.
VARIANT = os.environ.get("MOMA_VARIANT", "gpr")
SUFFIX = f"_{VARIANT}" if VARIANT else ""
PLOTD = os.path.join(BASE, f"pathway_flux_plots{SUFFIX}")


def moma_location(mode):
    """(directory, file prefix). mode is of the form 'KO' or 'KD_r0.1'."""
    if mode == "KO":
        return f"targeting_results{SUFFIX}", "MOMA_target_results_"
    r = mode.split("_r")[1]
    return os.path.join(f"targeting_results_kd{SUFFIX}", f"r{r}"), f"MOMA_KD_r{r}_"


def moma_path(mode, gsm):
    d, prefix = moma_location(mode)
    return os.path.join(BASE, d, f"{prefix}{gsm}.csv")


def load_flux_clusters():
    """Reaction x sample flux for CD 1 (52 samples) and CD 2 WT (40 samples)."""
    f1 = pd.read_csv(os.path.join(BASE, "flux_cluster1.csv"), index_col=0)
    f2 = pd.read_csv(os.path.join(BASE, "flux_cluster2.csv"), index_col=0)
    return f1, f2


def mean_abs(df):
    """Mean |flux| over the sample axis. NaN (reaction absent from that model) is excluded."""
    return np.abs(df).mean(axis=1, skipna=True)


def cohort_reference(f1, f2, rxns):
    """Per reaction (CD 1 mean, CD 2 WT mean, gap the disease moved)."""
    C = mean_abs(f1.reindex(rxns))
    W = mean_abs(f2.reindex(rxns))
    return C, W, W - C


def collect_moma(mode, samples, rxns, gene_ids):
    """{gene_id: DataFrame(reaction x sample)} of signed raw values.

    The MOMA files run to about 40 MB, so usecols reads only the gene columns needed.
    Samples lacking that gene column, for instance because the knockdown was lethal, drop
    out, so the number of samples can differ between genes.
    """
    per_gene = {g: {} for g in gene_ids}
    for gsm in samples:
        p = moma_path(mode, gsm)
        if not os.path.exists(p):
            continue
        head = pd.read_csv(p, nrows=0)
        cols = [c for c in gene_ids if c in head.columns]
        if not cols:
            continue
        d = pd.read_csv(p, index_col=0, usecols=[head.columns[0]] + cols).reindex(rxns)
        for c in cols:
            per_gene[c][gsm] = d[c]
    return {g: pd.DataFrame(v) for g, v in per_gene.items() if v}


def reaction_rho(M, C, gap):
    """rho(r) = [M(r) - C(r)] / gap(r). The three arguments are Series on the same index.

      1  = unchanged (still at CD 2 WT)
      0  = reaches CD 1
      <0 = overshoots CD 1
      >1 = worse (further away than CD 2 WT)

    The reaction score is 1 - |rho| and the pathway score is its arithmetic mean, so the
    two levels agree.
    """
    return ((M - C) / gap).where(np.isfinite(gap) & (gap.abs() > SHIFT_MIN))
