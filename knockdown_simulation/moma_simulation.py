#!/usr/bin/env python3
"""MOMA KO and KD simulations, using each sample's own CD 2 WT flux as wild_flux.

The reactions to perturb are decided by GPR (see gpr_knockout_map below).
KO:  flux_constraints = {rxn: [0, 0]}                    for rxn in GPR-blocked
KD:  flux_constraints = {rxn: [-r*|v_WT|, r*|v_WT|]}     for rxn in GPR-blocked
Every perturbation also carries biomass >= 0.01. With no solution the knockout is lethal
and is recorded in {out}_lethal.csv.

For each CD 2 sample x perturbation:
  model     = that sample's reconstructed model (tINIT, from cd_vs_control)
  wild_flux = that sample's CD 2 WT flux (flux_cluster2.csv)
  MOMA: min sum (v[r] - v_WT[r])^2  subject to S.v = 0 and the bounds

Output  KO  targeting_results_gpr/MOMA_target_results_{GSM_ID}.csv
        KD  targeting_results_kd_gpr/r{x}/MOMA_KD_r{x}_{GSM_ID}.csv
"""

import os
import sys
import logging
import warnings
import multiprocessing as mp
import random
import time

import pandas as pd
import tqdm

warnings.filterwarnings('ignore')
logging.basicConfig(level=logging.INFO, format='%(message)s')

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cobra.io import read_sbml_model
from cobra.core.Gene import parse_gpr, eval_gpr
from tf_metabolism.metabolic_simulation.Simulator import Simulator  # type: ignore
from tf_metabolism.omics_integration import omics_score_calculation  # type: ignore

# Residual activity, the counterpart of titrating an inhibitor dose. Only complete KO
# (r=0) is lethal and the models survive down to r=0.05, so the range a drug could reach
# is what gets swept.
KD_RESIDUALS = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]

# KD runs the full residual grid over the target genes, plus 200 null genes at a single
# residual.
KD_NULL_RESIDUAL = 0.1
KD_NULL_N = 200

# WT flux was fitted under biomass >= 0.01, so the perturbed solution is held in the same
# feasible set. A lethal knockout then falls out as infeasible (FASN, ELOVL5/6).
MIN_BIOMASS = 0.01
BIOMASS_RXN = 'biomass_reaction'

# A gene counts as absent when its clipped rank score is 0 (bottom 25%), the criterion
# that produced the WT flux. Without it an unexpressed isozyme rescues the reaction.
ABSENT_SCORE = 0.0

CD_VS_CONTROL = 'data/recon2m2/cd_vs_control'
CD2_VS_CD1    = 'data/recon2m2/cd2_vs_cd1'

CONFIG = {
    'cluster_csv':    os.path.join(CD2_VS_CD1, 'CD_cluster_rxn_flux.csv'),
    'flux_c2':        os.path.join(CD2_VS_CD1, 'flux_cluster2.csv'),
    'model_base':     os.path.join(CD_VS_CONTROL, 'condition2', 'reconstructed_models'),
    'output_ko_dir':  os.path.join(CD2_VS_CD1, 'targeting_results_gpr'),
    'output_kd_base': os.path.join(CD2_VS_CD1, 'targeting_results_kd_gpr'),
    'enriched_csv':   os.path.join(CD2_VS_CD1, 'enriched_pathway_DF_genes_CD.csv'),
    'omics_base':     os.path.join(CD_VS_CONTROL, 'condition2', 'splited_omics_data'),
    'c2_cluster':     2,
}

N_WORKERS = 2

def load_flux2(flux_c2_path):
    """Return DataFrame (reactions × samples) for CD2 WT flux."""
    df = pd.read_csv(flux_c2_path, index_col=0)
    return df.fillna(0)  # type: ignore[return-value]

def clamp(v, lo=-1000.0, hi=1000.0):
    return max(lo, min(hi, v))

def gpr_knockout_map(cobra_model, omics_path):
    """Gene -> the reactions that actually stop when that gene is removed.

    The GPR gives only the structure (AND means a complex, so losing one subunit stops it;
    OR means a substitute exists). Evaluating that structure requires knowing whether each
    gene is present in this tissue, which is taken from the expression data by
    ABSENT_SCORE.

    Returns (ko_map, absent, baseline_dead).
    """
    omics = pd.read_csv(omics_path, index_col=0)
    raw_score = omics_score_calculation.calculate_rank_based_expression_score(omics)
    score = {str(k): max(float(v), 0.0) for k, v in raw_score.items()}
    # Genes with no measurement count as absent, as in the reaction weights of the flux fit.
    absent = {g.id for g in cobra_model.genes
              if score.get(g.id, 0.0) <= ABSENT_SCORE}

    compiled = {}
    for rxn in cobra_model.reactions:
        try:
            compiled[rxn.id] = parse_gpr(rxn.gene_reaction_rule)[0]
        except Exception:
            compiled[rxn.id] = None

    # Reactions already false from the absent genes alone belong to no gene's knockout and
    # are left unblocked; blocking them would make v_WT infeasible.
    baseline_dead = {rid for rid, expr in compiled.items()
                     if expr is not None and not eval_gpr(expr, absent)}

    ko_map = {}
    for gene in cobra_model.genes:
        ko_map[gene.id] = [
            rxn.id for rxn in gene.reactions
            if rxn.id not in baseline_dead
            and compiled.get(rxn.id) is not None
            and not eval_gpr(compiled[rxn.id], absent | {gene.id})
        ]
    return ko_map, absent, baseline_dead

def run_sample_moma(args):
    """Run MOMA KO and all pending KD residuals for one CD 2 sample, with its own WT flux as
    wild_flux. Returns (gsm_id, {perturbation_label: shape or None})."""
    (gsm_id, model_path, omics_path, sample_wt_flux,
     out_ko_path, out_kd_paths, kd_gene_ids) = args

    # A lethal gene has no solution at biomass >= 0.01 and only its name is kept in
    # {out}_lethal.csv. Its flux is not re-solved, since that is a different feasible set.
    out_lethal_path = out_ko_path.replace('.csv', '_lethal.csv')

    run_ko     = not os.path.isfile(out_ko_path)
    pending_kd = [r for r, p in out_kd_paths.items() if not os.path.isfile(p)]

    if not run_ko and not pending_kd:
        logging.info(f'  [skip] {gsm_id} — all done')
        return gsm_id, {}

    try:
        cobra_model = read_sbml_model(model_path)
    except Exception as e:
        logging.error(f'  [error] {gsm_id}: cannot load model — {e}')
        return gsm_id, {'ko': None, **{r: None for r in pending_kd}}

    # Only measured reactions enter the objective. Including the 632 exchange reactions
    # missing from the flux file would make v_WT itself infeasible.
    wild_flux    = {rxn.id: sample_wt_flux[rxn.id]
                    for rxn in cobra_model.reactions if rxn.id in sample_wt_flux}
    non_boundary = {rxn.id for rxn in cobra_model.reactions if not rxn.boundary}

    orig_lb = {rxn.id: clamp(rxn.lower_bound) for rxn in cobra_model.reactions}
    orig_ub = {rxn.id: clamp(rxn.upper_bound) for rxn in cobra_model.reactions}

    sim = Simulator()
    sim.load_cobra_model(cobra_model)

    ko_map, absent, baseline_dead = gpr_knockout_map(cobra_model, omics_path)
    n_silent = sum(1 for v in ko_map.values() if not v)
    logging.info(f'  [gpr] {gsm_id}: absent {len(absent)}/{len(cobra_model.genes)} genes, '
                 f'baseline-dead {len(baseline_dead)} rxns, '
                 f'no-effect {n_silent}/{len(ko_map)} genes')
    pd.DataFrame([{'gene': g, 'n_reactions': len(cobra_model.genes.get_by_id(g).reactions),
                   'n_blocked': len(r), 'blocked': ';'.join(sorted(r))}
                  for g, r in sorted(ko_map.items())]).to_csv(
        out_ko_path.replace('.csv', '_gpr_map.csv'), index=False)

    # A gene that blocks no reaction under the GPR leaves biomass as the only constraint,
    # which is the same problem as no perturbation at all. It is solved once and reused
    # (this covers 60% of the genes).
    _, _, base_perturbed = sim.run_MOMA(
        wild_flux=wild_flux,
        flux_constraints={BIOMASS_RXN: [MIN_BIOMASS, 1000.0]},
    )
    if base_perturbed is False:
        logging.error(f'  [error] {gsm_id}: WT infeasible under biomass >= {MIN_BIOMASS}')
        return gsm_id, {'ko': None, **{r: None for r in pending_kd}}
    base_flux = {rxn: v for rxn, v in base_perturbed.items() if rxn in non_boundary}

    summary = {}

    # Knockout
    if run_ko:
        ko_results = {}
        lethal = []
        for gene in tqdm.tqdm(cobra_model.genes,
                               desc=f'{gsm_id} KO', leave=False, ncols=80):
            blocked = ko_map[gene.id]
            if not blocked:
                ko_results[gene.id] = base_flux
                continue
            flux_constraints = {rid: [0.0, 0.0] for rid in blocked}
            flux_constraints[BIOMASS_RXN] = [MIN_BIOMASS, 1000.0]
            _, _, perturbed = sim.run_MOMA(
                wild_flux=wild_flux,
                flux_constraints=flux_constraints,
            )
            if perturbed is not False:
                ko_results[gene.id] = {rxn: v for rxn, v in perturbed.items()
                                        if rxn in non_boundary}
            else:
                # No solution satisfies biomass >= 0.01, so this knockout cannot be survived.
                lethal.append(gene.id)
        pd.DataFrame({'gene': lethal}).to_csv(out_lethal_path, index=False)
        logging.info(f'  [lethal] {gsm_id}: {len(lethal)} / {len(cobra_model.genes)} genes')
        if not ko_results:
            logging.warning(f'  [warn] {gsm_id} KO: no results')
            summary['ko'] = None
        else:
            ko_df = pd.DataFrame.from_dict(ko_results)
            ko_df.to_csv(out_ko_path)
            logging.info(f'  [done] {gsm_id} KO: '
                         f'{ko_df.shape[0]} reactions × {ko_df.shape[1]} genes')
            summary['ko'] = ko_df.shape

    # Knockdown
    genes_by_id = {g.id: g for g in cobra_model.genes}
    null_pool = sorted(set(genes_by_id) - set(kd_gene_ids))
    null_ids = random.Random(0).sample(null_pool, min(KD_NULL_N, len(null_pool)))

    for residual in pending_kd:
        run_ids = [g for g in kd_gene_ids if g in genes_by_id]
        if residual == KD_NULL_RESIDUAL:
            run_ids += null_ids
        kd_results = {}
        infeasible = []
        for gid in tqdm.tqdm(run_ids, desc=f'{gsm_id} r={residual}', leave=False, ncols=80):
            # The reactions to inhibit use the same GPR call as KO. If an isozyme is kept
            # alive by an OR, the reaction's capacity holds under LAD's OR=max semantics,
            # so inhibiting one side alone does not reduce it.
            blocked = ko_map.get(gid, [])
            if not blocked:
                kd_results[gid] = base_flux
                continue
            flux_constraints = {}
            for rid in blocked:
                # Inhibition caps the actual flux, |v| <= r*|v_WT|, not the model bound.
                # Reactions with no known v_WT are left alone, not zeroed.
                if rid not in wild_flux:
                    continue
                cap = abs(wild_flux[rid]) * residual
                flux_constraints[rid] = [max(orig_lb[rid], -cap),
                                         min(orig_ub[rid],  cap)]
            flux_constraints[BIOMASS_RXN] = [MIN_BIOMASS, 1000.0]
            _, _, perturbed = sim.run_MOMA(
                wild_flux=wild_flux,
                flux_constraints=flux_constraints,
            )
            if perturbed is not False:
                kd_results[gid] = {rxn: v for rxn, v in perturbed.items()
                                    if rxn in non_boundary}
            else:
                infeasible.append(gid)
        pd.DataFrame({'gene': infeasible}).to_csv(
            out_kd_paths[residual].replace('.csv', '_lethal.csv'), index=False)
        if not kd_results:
            logging.warning(f'  [warn] {gsm_id} r={residual}: no results')
            summary[residual] = None
            continue
        kd_df = pd.DataFrame.from_dict(kd_results)
        kd_df.to_csv(out_kd_paths[residual])
        logging.info(f'  [done] {gsm_id} r={residual}: '
                     f'{kd_df.shape[0]} reactions × {kd_df.shape[1]} genes')
        summary[residual] = kd_df.shape

    return gsm_id, summary

def run_cohort(cfg):
    logging.info(f'\n{"="*60}')
    logging.info(f'  MOMA KO+KD (CD 2 WT reference)  KD residuals={KD_RESIDUALS}')
    logging.info(f'{"="*60}')

    os.makedirs(cfg['output_ko_dir'], exist_ok=True)
    kd_dirs = {}
    for r in KD_RESIDUALS:
        d = os.path.join(cfg['output_kd_base'], f'r{r}')
        os.makedirs(d, exist_ok=True)
        kd_dirs[r] = d

    # KD targets are the genes involved in the DF reactions of the enriched pathways (29).
    ep = pd.read_csv(cfg['enriched_csv'])
    kd_gene_ids = sorted({str(int(v)) for v in ep['EntrezID'].dropna().unique()})
    logging.info(f'  KD target genes: {len(kd_gene_ids)}  '
                 f'(+{KD_NULL_N} null at r={KD_NULL_RESIDUAL})')

    cluster_df = pd.read_csv(cfg['cluster_csv'])
    c2_ids = cluster_df.loc[cluster_df['cluster'] == cfg['c2_cluster'], 'GSM_ID'].tolist()
    logging.info(f'  Cluster 2 samples: {len(c2_ids)}')

    flux2_df = load_flux2(cfg['flux_c2'])
    logging.info('  CD2 flux loaded: '
                 f'{flux2_df.shape[1]} samples × {flux2_df.shape[0]} reactions')

    args_list = []
    for gsm_id in c2_ids:
        model_path = os.path.join(cfg['model_base'], gsm_id, f'functional_{gsm_id}.xml')
        if not os.path.exists(model_path):
            logging.warning(f'  [skip] {gsm_id}: model not found')
            continue
        if gsm_id not in flux2_df.columns:
            logging.warning(f'  [skip] {gsm_id}: not in flux_cluster2.csv')
            continue
        omics_path = os.path.join(cfg['omics_base'], f'{gsm_id}.csv')
        if not os.path.exists(omics_path):
            logging.warning(f'  [skip] {gsm_id}: omics not found (GPR cannot be evaluated)')
            continue
        sample_wt_flux = flux2_df[gsm_id].to_dict()
        out_ko_path  = os.path.join(cfg['output_ko_dir'], f'MOMA_target_results_{gsm_id}.csv')
        out_kd_paths = {
            r: os.path.join(kd_dirs[r], f'MOMA_KD_r{r}_{gsm_id}.csv')
            for r in KD_RESIDUALS
        }
        args_list.append((gsm_id, model_path, omics_path, sample_wt_flux,
                          out_ko_path, out_kd_paths, kd_gene_ids))

    pending = sum(
        1 for _, _, _, _, ko_p, kd_p, _ in args_list
        if not os.path.isfile(ko_p)
        or any(not os.path.isfile(p) for p in kd_p.values())
    )
    logging.info(f'  Samples with pending work: {pending} / {len(args_list)}')

    if pending == 0:
        logging.info('  All done — skipping.')
        return

    with mp.Pool(processes=N_WORKERS) as pool:
        results = pool.map(run_sample_moma, args_list)

    done = sum(1 for _, s in results if s)
    logging.info(f'  Samples with results: {done}')

def main():
    t0 = time.time()
    run_cohort(CONFIG)
    logging.info(f'\nMOMA KO+KD complete. Elapsed: {(time.time()-t0)/60:.1f} min')

if __name__ == '__main__':
    main()
