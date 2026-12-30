#!/usr/bin/env python3
"""Pathway-level flux per sample in CD 1, CD 2 and CD 2 after each knockdown (KO and KD).

Input
  CD 1        flux_cluster1.csv                      (52 samples)
  CD 2 (WT)   flux_cluster2.csv                      (40 samples)
  CD 2 (MOMA) KO  targeting_results_gpr/MOMA_target_results_<GSM>.csv
              KD  targeting_results_kd_gpr/r<x>/MOMA_KD_r<x>_<GSM>.csv

Output  pathway_flux_plots_gpr/<MODE>/flux_plot_data_<GENE>.csv
        score = per sample, the mean |flux| of a pathway's DF reactions, missing values skipped
"""
import os
import sys
import numpy as np
import pandas as pd

BASE = "data/recon2m2/cd2_vs_cd1"

# MOMA_VARIANT='gpr' (default) reads moma_simulation.py, which assigns reactions by GPR plus
# the expression call. '' reads the knockout output of tf_metabolism, which has no GPR, and
# writes to a separate directory.
VARIANT = os.environ.get("MOMA_VARIANT", "gpr")
SUFFIX = f"_{VARIANT}" if VARIANT else ""
OUTROOT = os.path.join(BASE, f"pathway_flux_plots{SUFFIX}")
KO_DIRNAME = f"targeting_results{SUFFIX}"
KD_DIRNAME = f"targeting_results_kd{SUFFIX}"
# Whatever r directories exist are used, so extending the KD grid needs no edit here.
_kd_root = os.path.join(BASE, KD_DIRNAME)
KD_RATIOS = sorted((d[1:] for d in os.listdir(_kd_root) if d.startswith("r")),
                   key=float, reverse=True) if os.path.isdir(_kd_root) else []

CTRL, WT, MOMA = "CD 1", "CD 2 (WT)", "CD 2 (MOMA)"


def load_inputs():
    ep_all = pd.read_csv(os.path.join(BASE, "enriched_pathway_DF_genes_CD.csv"))
    # DF reactions per pathway, taken only from rows that carry a Reaction
    ep = ep_all[ep_all["Reaction"].notna() &
                (ep_all["Reaction"].astype(str).str.strip() != "")]
    f1 = pd.read_csv(os.path.join(BASE, "flux_cluster1.csv"), index_col=0)
    f2 = pd.read_csv(os.path.join(BASE, "flux_cluster2.csv"), index_col=0)

# Pathways are defined by the 28 reactions from the enrichment test. The median TPM >= 3
# filter selects knockdown targets only, so it is not applied here.
    pr = pd.read_csv(os.path.join(BASE, "enriched_pathway_reactions_CD.csv"))
    rxpw = {pw: sorted(set(g["Reaction"])) for pw, g in pr.groupby("Pathway")}

    # Gene -> Entrez ID (the column names in the MOMA files).
    # These must come from ep_all. Some genes carry no DF reaction of their own yet belong
    # to an enriched pathway and are simulated (PSAT1, for instance, with Reaction=NaN).
    # They still move the pathway score through other reactions, so they cannot be dropped.
    gmap = (ep_all[["Symbol", "EntrezID"]].dropna().drop_duplicates()
            .assign(EntrezID=lambda d: d["EntrezID"].astype(int).astype(str)))
    gene2id = dict(zip(gmap["Symbol"], gmap["EntrezID"]))
    return ep, f1, f2, rxpw, gene2id


def moma_path(mode, gsm):
    if mode == "KO":
        return os.path.join(BASE, KO_DIRNAME, f"MOMA_target_results_{gsm}.csv")
    r = mode.split("_r")[1]
    return os.path.join(BASE, KD_DIRNAME, f"r{r}", f"MOMA_KD_r{r}_{gsm}.csv")


def collect_moma(mode, samples, df_rxns, gene_ids):
    """Collect just the DF reactions x genes from each sample's MOMA file.

    The files run to about 40 MB, so usecols reads only the gene columns needed.
    A reaction absent from that sample's model becomes NaN on reindex, which na.rm drops.
    """
    out = {}
    for i, gsm in enumerate(samples, 1):
        p = moma_path(mode, gsm)
        if not os.path.exists(p):
            print(f"    [skip] {gsm}: file missing", flush=True)
            continue
        head = pd.read_csv(p, nrows=0)
        idxcol = head.columns[0]
        cols = [c for c in gene_ids if c in head.columns]
        d = pd.read_csv(p, index_col=0, usecols=[idxcol] + cols)
        out[gsm] = d.reindex(df_rxns)
        if i % 10 == 0:
            print(f"    {mode}: {i}/{len(samples)} samples", flush=True)
    return out


def pathway_scores(mat_by_sample, rxns, samples):
    """Per-sample mean |flux| (na.rm). mat_by_sample[gsm] = Series(reaction -> flux)."""
    vals = {}
    for gsm in samples:
        if gsm not in mat_by_sample:
            continue
        v = np.abs(mat_by_sample[gsm].reindex(rxns).astype(float))
        vals[gsm] = np.nan if v.notna().sum() == 0 else v.mean(skipna=True)
    return vals


def main():
    ep, f1, f2, rxpw, gene2id = load_inputs()
    df_rxns = sorted({r for rr in rxpw.values() for r in rr})
    genes = sorted(gene2id)
    gene_ids = [gene2id[g] for g in genes]
    modes = ["KO"] + [f"KD_r{r}" for r in KD_RATIOS]
    only = sys.argv[1:] or None
    if only:
        genes = [g for g in genes if g in only]
        print(f"restricted to genes: {genes}")

    print(f"{len(genes)} genes | {len(df_rxns)} DF reactions | "
          f"CD1 {f1.shape[1]} / CD2 {f2.shape[1]} samples", flush=True)

    # CD1 and CD2 (WT) do not depend on the gene, so they are computed once
    base_rows = []
    for pw, rr in rxpw.items():
        rr1 = [r for r in rr if r in f1.index]
        rr2 = [r for r in rr if r in f2.index]
        for cond, fx, rrx in ((CTRL, f1, rr1), (WT, f2, rr2)):
            s = np.abs(fx.loc[rrx]).mean(axis=0, skipna=True)
            base_rows += [dict(Pathway=pw, Condition=cond, Score=v, Sample=k)
                          for k, v in s.items()]
    base = pd.DataFrame(base_rows)

    for mode in modes:
        outdir = os.path.join(OUTROOT, mode)
        os.makedirs(outdir, exist_ok=True)
        print(f"\n=== {mode} — collecting MOMA flux …", flush=True)
        moma = collect_moma(mode, list(f2.columns), df_rxns, gene_ids)
        if not moma:
            print(f"  [warn] {mode}: no MOMA files — skipped", flush=True)
            continue

        for gene in genes:
            gid = gene2id[gene]
            per_sample = {gsm: d[gid] for gsm, d in moma.items() if gid in d.columns}
            if not per_sample:
                print(f"  [warn] {mode}/{gene}: no MOMA column — skipped", flush=True)
                continue
            rows = []
            for pw, rr in rxpw.items():
                sc = pathway_scores(per_sample, rr, list(per_sample))
                rows += [dict(Pathway=pw, Condition=MOMA, Score=v, Sample=k)
                         for k, v in sc.items()]
            out = pd.concat([base, pd.DataFrame(rows)], ignore_index=True)
            out = out[out["Score"].notna()]
            out.to_csv(os.path.join(outdir, f"flux_plot_data_{gene}.csv"), index=False)
        print(f"  {mode}: {len(genes)} genes written → {outdir}", flush=True)

    print("\ndone", flush=True)


if __name__ == "__main__":
    main()
