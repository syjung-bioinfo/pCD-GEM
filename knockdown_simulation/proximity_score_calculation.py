#!/usr/bin/env python3
"""Pathway proximity score with each gene's directly constrained reactions excluded.

Which reactions a knockdown constrains directly is read from the per-sample GPR calls
written by moma_simulation.py (*_gpr_map.csv), and they are removed before aggregation.

Output (pathway x gene, the heatmap input)
  pathway_proximity_scores_selfex_<MODE>.csv
  pathway_proximity_glyph_selfex_<MODE>.csv    "worse" or blank
  pathway_proximity_stats_selfex_<MODE>.csv    long: score/move/cos/n_capped
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from moma_utils import (  # noqa: E402
    BASE, PLOTD, cohort_reference, load_flux_clusters, mean_abs, moma_location,
    moma_path, reaction_rho)

MODE = os.environ.get("MOMA_MODE", "KD_r0.1")

# A cell is marked "worse" when it moved away from CD 1 (cos < 0) by at least this score.
GLYPH_SCORE_MAX = -0.05

# Below this, every rho is 1 and cos is 0/0, so the direction is undefined.
MOVE_MIN = 1e-4

REPRESENTATIVE_GENES = [
    "PHGDH", "EHHADH", "PSPH", "CPT1B", "GGT5", "GGT7", "GK",
    "ELOVL5", "GGT1", "CPT2", "FASN", "SLC25A20", "PYCR1", "ELOVL6",
    "PYCR2", "AKR1B1", "CPT1A", "GGT6", "HADH", "ACAA1", "HADHB",
    "ECHS1", "HADHA", "ACAA2", "AKR1A1", "PGK1", "TPI1", "GAPDH", "PSAT1",
]

def load_inputs():
    ep_all = pd.read_csv(os.path.join(BASE, "enriched_pathway_DF_genes_CD.csv"))
    ep = ep_all[ep_all["Reaction"].notna() &
                (ep_all["Reaction"].astype(str).str.strip() != "")]
# Pathways are defined by the 28 reactions from the enrichment test. The median TPM >= 3
# filter selects knockdown targets only, so it is not applied here.
    pr = pd.read_csv(os.path.join(BASE, "enriched_pathway_reactions_CD.csv"))
    rxpw = {pw: sorted(set(g["Reaction"])) for pw, g in pr.groupby("Pathway")}
    gmap = (ep_all[["Symbol", "EntrezID"]].dropna().drop_duplicates()
            .assign(EntrezID=lambda d: d["EntrezID"].astype(int).astype(str)))
    return rxpw, dict(zip(gmap["Symbol"], gmap["EntrezID"]))

def collect(mode, samples, rxns, gene_ids):
    per = {g: {} for g in gene_ids}
    for gsm in samples:
        p = moma_path(mode, gsm)
        if not os.path.exists(p):
            continue
        head = pd.read_csv(p, nrows=0)
        cols = [c for c in gene_ids if c in head.columns]
        if not cols:
            continue
        d = pd.read_csv(p, index_col=0,
                        usecols=[head.columns[0]] + cols).reindex(rxns)
        for c in cols:
            per[c][gsm] = d[c]
    return {g: pd.DataFrame(v) for g, v in per.items() if v}

def gpr_targets(rxns):
    """{gene_id: set of directly constrained reactions}. The per-sample GPR calls written by
    moma_simulation.py are read and only reactions blocked in more than half of the 40 models
    are kept. KO and KD use the same ko_map, so the map left by a KO run is valid for
    both modes."""
    d, _ = moma_location("KO")
    files = sorted(glob.glob(os.path.join(BASE, d, "*_gpr_map.csv")))
    if not files:
        raise SystemExit(
            f"no GPR map at {os.path.join(BASE, d)}/*_gpr_map.csv. "
            "Run moma_simulation.py first.")
    tally = {}
    for f in files:
        df = pd.read_csv(f)
        for gene, blocked in zip(df["gene"].astype(str), df["blocked"]):
            if not isinstance(blocked, str):
                continue
            per = tally.setdefault(gene, {})
            for rid in blocked.split(";"):
                if rid in rxns:
                    per[rid] = per.get(rid, 0) + 1
    half = len(files) / 2
    return {g: {r for r, c in per.items() if c >= half} for g, per in tally.items()}

def main():
    rxpw, gene2id = load_inputs()
    rxns = sorted({r for rr in rxpw.values() for r in rr})
    genes = [g for g in REPRESENTATIVE_GENES if g in gene2id]
    ids = [gene2id[g] for g in genes]

    f1, f2 = load_flux_clusters()
    C, W, gap = cohort_reference(f1, f2, rxns)
    targets = gpr_targets(set(rxns))
    moma = collect(MODE, list(f2.columns), rxns, ids)

    pathways = list(rxpw)
    score = pd.DataFrame(index=pathways, columns=genes, dtype=float)
    glyph = pd.DataFrame("", index=pathways, columns=genes, dtype=object)
    long = []
    for g, gid in zip(genes, ids):
        if gid not in moma:
            continue
        M = moma[gid]
        capped = targets.get(gid, set())
        rho_all = reaction_rho(mean_abs(M), C, gap)
        for pw, rr in rxpw.items():
            rho = rho_all.reindex(rr).dropna()
            keep = rho[[r for r in rho.index if r not in capped]]
            n_cap = len(rho) - len(keep)
            if not len(keep):
                # Every DF reaction of the pathway is a direct target of this gene. No
                # reaction is left to measure the indirect effect, so it is not scored.
                long.append(dict(Pathway=pw, Gene=g, score=np.nan, move=np.nan,
                                 cos_align=np.nan, rho_bar=np.nan,
                                 n_rxn=0, n_capped=n_cap, n_all=len(rho)))
                continue
            v = keep.values
            s = 1 - np.abs(v).mean()
            move = np.sqrt(((v - 1.0) ** 2).mean())
            cos = (1.0 - v).mean() / move if move > MOVE_MIN else np.nan
            score.loc[pw, g] = s
            if pd.notna(cos) and cos < 0 and s <= GLYPH_SCORE_MAX:
                glyph.loc[pw, g] = "worse"
            long.append(dict(Pathway=pw, Gene=g, score=s, move=move,
                             cos_align=cos, rho_bar=v.mean(), n_rxn=len(v),
                             n_capped=n_cap, n_all=len(rho)))

    score = score.dropna(axis=1, how="all")
    glyph = glyph[score.columns]
    score.index.name = glyph.index.name = "Pathway"
    score.to_csv(os.path.join(PLOTD, f"pathway_proximity_scores_selfex_{MODE}.csv"))
    glyph.to_csv(os.path.join(PLOTD, f"pathway_proximity_glyph_selfex_{MODE}.csv"))
    L = pd.DataFrame(long)
    L.to_csv(os.path.join(PLOTD, f"pathway_proximity_stats_selfex_{MODE}.csv"),
             index=False)

    print(f"cells: {len(L)}  ({score.shape[0]} pathways x {score.shape[1]} genes)")
    print(f"  score undefined (all reactions self-constrained): {int(L.score.isna().sum())}")
    print(f"  cells that had included self-constrained reactions: {int((L.n_capped > 0).sum())}")
    print(f"  no movement (move < {MOVE_MIN:g}): {int((L.move < MOVE_MIN).sum())}")
    print(f"  glyphs (cos < 0 & score <= {GLYPH_SCORE_MAX}): {int((glyph == 'worse').sum().sum())}")
    print(f"  score range: {L.score.min():.3f} to {L.score.max():.3f}")

if __name__ == "__main__":
    main()
