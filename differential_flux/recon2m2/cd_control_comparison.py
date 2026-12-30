#!/usr/bin/env python3
"""Differential flux, CD versus control, on Recon 2M.2.

Differential reactions: Wilcoxon rank-sum p < 0.05 and |rank-biserial| > 0.5. Pathway
enrichment of the up and down sets against the GPR-annotated tested reactions, then flux sum
and gene-subsystem flux. Writes to data/recon2m2/cd_vs_control.
"""
import os
import sys
import warnings
import logging

warnings.filterwarnings('ignore')
logging.basicConfig(format='%(levelname)s: %(message)s', level=logging.INFO)

sys.path.insert(0, '.')

import pandas as pd
from cobra.io import read_sbml_model

from tf_metabolism.statistical_analysis import statistical_comparison, enrichment
from tf_metabolism.metabolic_simulation import flux_sum as flux_sum_mod

OUT_DIR = 'data/recon2m2/cd_vs_control'
MODEL   = 'tf_metabolism/data/Recon2M.2_Entrez_Gene_BIGG.xml'

logging.info('Loading cobra model ...')
with warnings.catch_warnings():
    warnings.simplefilter('ignore')
    cobra_model = read_sbml_model(MODEL)
logging.info(f'  {len(cobra_model.reactions)} reactions, {len(cobra_model.metabolites)} metabolites')

gpr_rxns = {r.id for r in cobra_model.reactions if r.gene_reaction_rule.strip()}
logging.info(f'  GPR-annotated reactions: {len(gpr_rxns)}')

flux1_csv = os.path.join(OUT_DIR, 'flux1.csv')
flux2_csv = os.path.join(OUT_DIR, 'flux2.csv')

flux1_df = pd.read_csv(flux1_csv, index_col=0)
flux2_df = pd.read_csv(flux2_csv, index_col=0)
logging.info(f'  flux1 (control): {flux1_df.shape}')
logging.info(f'  flux2 (CD):      {flux2_df.shape}')

common_idx = flux1_df.index.intersection(flux2_df.index)
combined   = flux1_df.loc[common_idx].join(flux2_df.loc[common_idx], lsuffix='_c1', rsuffix='_c2')
# Reactions with zero flux in every sample are dropped. fillna(0) first: NaN marks a reaction
# absent from a model, and NaN != 0 would keep an all-zero reaction that one model lacks.
nonzero    = (combined.fillna(0) != 0).any(axis=1)
keep_idx   = nonzero[nonzero].index
flux1_df   = flux1_df.loc[flux1_df.index.intersection(keep_idx)]
flux2_df   = flux2_df.loc[flux2_df.index.intersection(keep_idx)]
logging.info(f'  After zero-flux filter: {nonzero.sum()} / {len(nonzero)} reactions kept')

# Differential reactions
logging.info('  Running DF comparison (Wilcoxon rank-sum, raw_p < 0.05, rbc_cutoff=0.5) ...')
diff_flux_df = statistical_comparison.two_grouped_data_comparison(
    flux1_df, flux2_df,
    p_value_cutoff=0.05,
    filter_by='raw_p',
    force_non_parametric=True,
    rbc_cutoff=0.5
)
diff_flux_df.to_csv(os.path.join(OUT_DIR, 'Differential_fluxes.csv'))
n_up   = int((diff_flux_df['Status'] == 'UP').sum())
n_down = int((diff_flux_df['Status'] == 'DOWN').sum())
logging.info(f'  DF reactions: {len(diff_flux_df)}  (UP={n_up}, DOWN={n_down})')

# All reactions, unfiltered
logging.info('  Running all-flux comparison (Wilcoxon rank-sum, no filter) ...')
all_flux_df = statistical_comparison.two_grouped_data_comparison(
    flux1_df, flux2_df,
    p_value_cutoff=0.05,
    filter_by='None',
    force_non_parametric=True
)
all_flux_df.to_csv(os.path.join(OUT_DIR, 'All_flux_comparison.csv'))
logging.info(f'  All flux: {len(all_flux_df)} reactions tested')

# Pathway enrichment
# The background is the reactions the comparison could return.
background = [r for r in all_flux_df.index if r in gpr_rxns]

# Reversed reactions have no single direction and are left out.
diff_gpr_all = diff_flux_df[diff_flux_df.index.isin(gpr_rxns)]
n_rev = (diff_gpr_all['Status'] == 'Reversed').sum()
diff_gpr = diff_gpr_all[diff_gpr_all['Status'] != 'Reversed']
if n_rev:
    logging.info(f'  Excluded {n_rev} Reversed reactions from enrichment')
logging.info(f'  GPR background: {len(background)}, DF in GPR: {len(diff_gpr)}')

up_df   = diff_gpr[diff_gpr['Status'] == 'UP']
down_df = diff_gpr[diff_gpr['Status'] == 'DOWN']

up_path   = enrichment.pathway_enrichment_analysis(cobra_model, list(up_df.index),   background)
down_path = enrichment.pathway_enrichment_analysis(cobra_model, list(down_df.index), background)

logfc_col = 'log2 (condition2/condition1)'
for path_df, src_df in [(up_path, up_df), (down_path, down_df)]:
    logfc_map = {}
    for pathway in path_df.index:
        rxns = [r.id for r in cobra_model.reactions
                if r.subsystem.split(';')[0].strip() == pathway
                and r.id in src_df.index]
        vals = src_df.loc[src_df.index.intersection(rxns), logfc_col].dropna()
        logfc_map[pathway] = float(vals.mean()) if len(vals) > 0 else float('nan')
    pos = list(path_df.columns).index('Adjusted P-value') + 1
    path_df.insert(pos, 'log2FC', pd.Series(logfc_map))

up_path.to_csv(os.path.join(OUT_DIR, 'Up_regulated_pathways.csv'))
down_path.to_csv(os.path.join(OUT_DIR, 'Down_regulated_pathways.csv'))

sig_up   = up_path[up_path['Adjusted P-value'] < 0.05]   if 'Adjusted P-value' in up_path.columns   else up_path.iloc[0:0]
sig_down = down_path[down_path['Adjusted P-value'] < 0.05] if 'Adjusted P-value' in down_path.columns else down_path.iloc[0:0]
logging.info(f'  UP pathways:   OR>1={len(up_path)},   FDR<0.05={len(sig_up)}')
logging.info(f'  DOWN pathways: OR>1={len(down_path)}, FDR<0.05={len(sig_down)}')

# Flux sum
logging.info('  Running flux-sum analysis ...')
fsdf = flux_sum_mod.calculate_flux_sum(
    cobra_model, flux1_csv, flux2_csv,
    flux_fillna=False, p_value_cutoff=0.05, filter_by='None',
    force_non_parametric=True
)
fsdf.to_csv(os.path.join(OUT_DIR, 'flux_sum_results.csv'))
logging.info(f'  flux_sum_results: {len(fsdf)} metabolites')

# Gene-subsystem flux
logging.info('  Running gene_subsystem_flux ...')
c1_dir = os.path.join(OUT_DIR, 'condition1')
c2_dir = os.path.join(OUT_DIR, 'condition2')
gene_expr1 = pd.read_csv(os.path.join(c1_dir, 'metabolic_gene_expression.csv'), index_col=0)
gene_expr2 = pd.read_csv(os.path.join(c2_dir, 'metabolic_gene_expression.csv'), index_col=0)
expressed_genes = set(str(g) for g in gene_expr1.index) | set(str(g) for g in gene_expr2.index)

gsf = flux_sum_mod.generate_gene_subsystem_flux(
    cobra_model, flux1_csv, flux2_csv,
    flux_fillna=False, expressed_genes=expressed_genes,
    force_non_parametric=True
)
gsf.to_csv(os.path.join(OUT_DIR, 'gene_subsystem_flux.csv'), index=False)
logging.info(f'  gene_subsystem_flux: {len(gsf)} rows')

logging.info(f'\nDone. Output: {OUT_DIR}')
