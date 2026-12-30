#!/usr/bin/env python3
"""Differential flux, CD 2 versus CD 1 (condition1 = CD 1, condition2 = CD 2).

  1. Split the CD flux matrix by stratum
  2. Differential reactions
  3. Flux sum
  4. Gene-subsystem flux
  5. Pathway enrichment
  6. PCA and UMAP of all and of the differential reactions
"""

import importlib
import logging
import os
import sys
import warnings

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from tf_metabolism.statistical_analysis.statistical_comparison import two_grouped_data_comparison
from tf_metabolism.metabolic_simulation.flux_sum import calculate_flux_sum, generate_gene_subsystem_flux
from tf_metabolism.__main__ import predict_enriched_metabolic_pathways
from tf_metabolism.utils import run_umap

logging.basicConfig(format='%(levelname)s: %(message)s', level=logging.INFO)
logging.getLogger('cobra').setLevel(logging.ERROR)

CD_VS_CONTROL = 'data/recon2m2/cd_vs_control'
CD2_VS_CD1    = 'data/recon2m2/cd2_vs_cd1'

def _data(fname):
    mod = importlib.import_module('tf_metabolism')
    return os.path.join(os.path.dirname(os.path.abspath(mod.__file__)), 'data', fname)

GENERIC_MODEL = _data('Recon2M.2_Entrez_Gene_BIGG.xml')

CONFIG = {
    'flux2':        os.path.join(CD_VS_CONTROL, 'flux2.csv'),
    'cluster_csv':  os.path.join(CD2_VS_CD1, 'CD_cluster_rxn_flux.csv'),
    'output_dir':   CD2_VS_CD1,
    'gene_expr_c1': os.path.join(CD_VS_CONTROL, 'condition2', 'metabolic_gene_expression.csv'),
    'gene_expr_c2': os.path.join(CD_VS_CONTROL, 'condition2', 'metabolic_gene_expression.csv'),
    'c1_cluster':  1,
    'c2_cluster':  2,
    'c1_label':    'CD 1',
    'c2_label':    'CD 2',
    'force_non_parametric': True,  # Wilcoxon rank-sum
}

def load_generic_model():
    from cobra.io import read_sbml_model
    logging.info('Loading generic model …')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        model = read_sbml_model(GENERIC_MODEL)
    logging.info(f'  {len(model.reactions)} reactions, {len(model.metabolites)} metabolites')
    return model

def load_cluster_flux(cfg):
    """Split flux2.csv into flux_cluster1.csv (CD 1) and flux_cluster2.csv (CD 2)."""
    cluster_df = pd.read_csv(cfg['cluster_csv'])
    flux_df    = pd.read_csv(cfg['flux2'], index_col=0)

    c1_ids = cluster_df.loc[cluster_df['cluster'] == cfg['c1_cluster'], 'GSM_ID'].tolist()
    c2_ids = cluster_df.loc[cluster_df['cluster'] == cfg['c2_cluster'], 'GSM_ID'].tolist()

    c1_ids = [s for s in c1_ids if s in flux_df.columns]
    c2_ids = [s for s in c2_ids if s in flux_df.columns]

    logging.info(f'  Control ({cfg["c1_label"]}): {len(c1_ids)} samples  |  '
                 f'Test ({cfg["c2_label"]}): {len(c2_ids)} samples')

    out_dir = cfg['output_dir']
    c1_path = os.path.join(out_dir, 'flux_cluster1.csv')
    c2_path = os.path.join(out_dir, 'flux_cluster2.csv')
    flux_df[c1_ids].to_csv(c1_path)
    flux_df[c2_ids].to_csv(c2_path)

    return c1_path, c2_path

def run_flux_comparison(c1_path, c2_path, cfg):
    c1_df = pd.read_csv(c1_path, index_col=0)
    c2_df = pd.read_csv(c2_path, index_col=0)
    out_dir = cfg['output_dir']
    force_non_parametric = cfg.get('force_non_parametric', False)

    # Reactions with zero flux in every sample are dropped. fillna(0) first: NaN marks a
    # reaction absent from a model, and NaN != 0 would keep an all-zero reaction that one
    # model lacks.
    common_idx = c1_df.index.intersection(c2_df.index)
    combined   = c1_df.loc[common_idx].join(c2_df.loc[common_idx], lsuffix='_c1', rsuffix='_c2')
    nonzero    = (combined.fillna(0) != 0).any(axis=1)
    c1_df = c1_df.loc[nonzero]
    c2_df = c2_df.loc[nonzero]

    all_df = two_grouped_data_comparison(
        c1_df, c2_df,
        related=False, p_value_cutoff=0.05, filter_by='None',
        force_non_parametric=force_non_parametric
    )
    all_df.to_csv(os.path.join(out_dir, 'All_flux_comparison.csv'))

    diff_flux_df = two_grouped_data_comparison(
        c1_df, c2_df,
        related=False, p_value_cutoff=0.05, filter_by='raw_p',
        force_non_parametric=force_non_parametric,
        rbc_cutoff=0.5
    )
    diff_flux_df.to_csv(os.path.join(out_dir, 'Differential_fluxes.csv'))

    logging.info(f'  Flux comparison: {len(all_df)} total, {len(diff_flux_df)} significant (raw p<0.05, |rbc|>0.5)')
    return c1_df, c2_df, diff_flux_df, all_df

def run_flux_sum(cobra_model, c1_path, c2_path, out_dir):
    logging.info('  Running flux-sum …')
    result_df = calculate_flux_sum(
        cobra_model, c1_path, c2_path,
        flux_fillna=False,
        remove_zero_flux_sum=False,
        related=False, p_value_cutoff=0.05,
        filter_by='None',
        result_info=['name', 'related reaction', 'flux-sum']
    )
    result_df.to_csv(os.path.join(out_dir, 'flux_sum_results.csv'))
    logging.info(f'  Flux-sum: {len(result_df)} metabolites')

def load_expressed_genes(cfg):
    """Union of the gene IDs in both metabolic_gene_expression.csv files, as in
    tf_metabolism/__main__.py; empty if the files are missing."""
    genes = set()
    for key in ('gene_expr_c1', 'gene_expr_c2'):
        path = cfg.get(key, '')
        if os.path.exists(path):
            df = pd.read_csv(path, index_col=0)
            genes |= {str(g) for g in df.index}
        else:
            logging.warning(f'  metabolic_gene_expression not found: {path}')
    logging.info(f'  Expressed genes loaded: {len(genes)}')
    return genes

def run_gene_subsystem_flux(cobra_model, c1_path, c2_path, out_dir, expressed_genes=None, force_non_parametric=False):
    logging.info('  Running gene-subsystem flux …')
    if expressed_genes is None:
        expressed_genes = {gene.id for gene in cobra_model.genes}
    result_df = generate_gene_subsystem_flux(
        cobra_model, c1_path, c2_path,
        flux_fillna=False,
        expressed_genes=expressed_genes,
        related=False, p_value_cutoff=0.05,
        force_non_parametric=force_non_parametric
    )
    result_df.to_csv(os.path.join(out_dir, 'gene_subsystem_flux.csv'), index=False)
    logging.info(f'  Gene-subsystem flux: {len(result_df)} rows')

def run_enrichment(cobra_model, c1_df, c2_df, diff_flux_df, all_df, out_dir):
    if diff_flux_df.empty:
        logging.warning('  diff_flux_df is empty — skipping pathway enrichment.')
        return
    logging.info('  Running pathway enrichment …')

    # Reversed reactions have no single direction and are left out.
    n_before = len(diff_flux_df)
    diff_flux_df = diff_flux_df[diff_flux_df['Status'] != 'Reversed']
    n_reversed = n_before - len(diff_flux_df)
    if n_reversed:
        logging.info(f'  Excluded {n_reversed} Reversed reactions from enrichment')

    gpr_rxns = {r.id for r in cobra_model.reactions if r.gene_reaction_rule.strip()}
    # The background is the reactions the comparison could return; reactions never tested
    # would inflate the odds ratio.
    background_rxns = [r for r in all_df.index if r in gpr_rxns]
    diff_flux_df_gpr = diff_flux_df[diff_flux_df.index.isin(gpr_rxns)]
    logging.info(f'  GPR filter: background {len(set(c1_df.index)|set(c2_df.index))} → {len(background_rxns)}, '
                 f'DF {len(diff_flux_df)} → {len(diff_flux_df_gpr)}')

    if diff_flux_df_gpr.empty:
        logging.warning('  No GPR-containing DF reactions — skipping pathway enrichment.')
        return

    predict_enriched_metabolic_pathways(
        output_dir=out_dir,
        cobra_model=cobra_model,
        diff_flux_df=diff_flux_df_gpr,
        background_reactions=background_rxns,
        flux1_df=c1_df,
        flux2_df=c2_df
    )
    logging.info('  Pathway enrichment done.')

def link_flux_aliases(cfg):
    """run_umap reads flux1.csv / flux2.csv, so they are linked to flux_cluster{1,2}.csv."""
    out_dir = cfg['output_dir']
    for alias, src_name in [('flux1.csv', 'flux_cluster1.csv'),
                             ('flux2.csv', 'flux_cluster2.csv')]:
        dst = os.path.join(out_dir, alias)
        if not os.path.lexists(dst):
            os.symlink(src_name, dst)

def run_umap_embeddings(cfg):
    """PCA + UMAP coordinates for all reactions and for the DF reactions."""
    out_dir = cfg['output_dir']
    viz_dir = os.path.join(out_dir, 'viz')
    os.makedirs(viz_dir, exist_ok=True)

    df_file = os.path.join(out_dir, 'Differential_fluxes.csv')
    if not os.path.exists(df_file):
        logging.error('  Differential_fluxes.csv not found — skipping UMAP.')
        return

    if pd.read_csv(df_file, index_col=0).empty:
        logging.warning('  No differential reactions — skipping UMAP.')
        return

    logging.info('  [Step 7.1] UMAP, all reactions …')
    run_umap(None, out_dir, viz_dir, df_file, mode='all')

    logging.info('  [Step 7.2] UMAP, DF reactions …')
    df_reactions = run_umap(None, out_dir, viz_dir, df_file, mode='df')
    logging.info(f'  DF reactions for UMAP: {len(df_reactions)}')

def main():
    cobra_model = load_generic_model()
    cfg = CONFIG

    logging.info(f'\n{"="*60}')
    logging.info(f'  Control={cfg["c1_label"]}  Test={cfg["c2_label"]}')
    logging.info(f'{"="*60}')

    out_dir = cfg['output_dir']
    os.makedirs(out_dir, exist_ok=True)

    logging.info('Step 1: Splitting flux …')
    c1_path, c2_path = load_cluster_flux(cfg)

    logging.info('Step 2: Flux comparison …')
    c1_df, c2_df, diff_flux_df, all_df = run_flux_comparison(c1_path, c2_path, cfg)

    logging.info('Step 3: Flux sum …')
    run_flux_sum(cobra_model, c1_path, c2_path, out_dir)

    logging.info('Step 4: Gene-subsystem flux …')
    expressed_genes = load_expressed_genes(cfg)
    force_np = cfg.get('force_non_parametric', False)
    run_gene_subsystem_flux(cobra_model, c1_path, c2_path, out_dir, expressed_genes,
                            force_non_parametric=force_np)

    logging.info('Step 5: Pathway enrichment …')
    run_enrichment(cobra_model, c1_df, c2_df, diff_flux_df, all_df, out_dir)

    logging.info('Step 7: UMAP …')
    link_flux_aliases(cfg)
    run_umap_embeddings(cfg)

    logging.info(f'Done → {out_dir}')

if __name__ == '__main__':
    main()
