"""Driver for the Human-GEM v2 arm. Every algorithm is imported unchanged from the
`tf_metabolism` package that produced the Recon 2M.2 results. Resource files come from
`data/human2/data`, the biomass reaction is `MAR13082`, and reconstruction is sharded so
that a 147-sample run can be resumed. Results are written under
data/human2/results/pediatric_GSE117993/ftinit_lad/.

  python gem_reconstruction/human2/human2_pipeline.py prepare
  python gem_reconstruction/human2/human2_pipeline.py reconstruct --condition Control [--shard i --nshards n] [--limit k]
  python gem_reconstruction/human2/human2_pipeline.py flux --condition Control
  python gem_reconstruction/human2/human2_pipeline.py collect
"""

from __future__ import print_function

import argparse
import copy
import glob
import logging
import os
import sys
import time
import warnings

warnings.filterwarnings('ignore')

import gurobipy
import pandas as pd
from cobra.io import read_sbml_model, write_sbml_model
from cobra.manipulation import delete

sys.path.insert(0, '.')

from tf_metabolism.metabolic_model import model_editing
from tf_metabolism.metabolic_simulation import gap_filling, metabolic_task
from tf_metabolism.omics_integration import (LAD, model_reconstruction,
                                             omics_data_manipulation,
                                             omics_score_calculation)

# LAD on Human-GEM is a degenerate LP whose solution depends on the thread count. The
# deposited fluxes were fitted with two threads.
gurobipy.setParam('Threads', 2)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = 'data/human2'
DATA = os.path.join(ROOT, 'data')
GEM_XML = os.path.join(ROOT, 'reference', 'Human-GEM', 'model', 'Human-GEM.xml')
RESULTS_ROOT = os.path.join(ROOT, 'results')
# Pediatric cohort (GSE117993)
PEDIATRIC = os.path.join(RESULTS_ROOT, 'pediatric_GSE117993')

BIOMASS = 'MAR13082'

# Models extracted by ftINIT with the exchanges open. The medium is applied when the
# reaction lists become models (data/ham_medium_constraints.csv).
ARM = 'ftinit_lad'
MEDIUM = os.path.join(HERE, 'data', 'Human-GEM_Hams_LAD_medium.txt')
RESULTS = os.path.join(PEDIATRIC, ARM)

PRESENT_METABOLITES = os.path.join(DATA, 'Human-GEM_essential_metabolites.txt')
ESSENTIAL_REACTIONS = os.path.join(DATA, 'Human-GEM_essential_reactions.txt')
TASKS = os.path.join(DATA, 'Human-GEM_MetabolicTasks.csv')
EXPANDED_TASKS = os.path.join(RESULTS, 'Human-GEM_MetabolicTasks_expanded.csv')

CONDITIONS = {'Control': 'condition1', 'CD': 'condition2'}
MIN_BIOMASS = 0.01          # same lower bound the manuscript imposes on growth

log = logging.getLogger('human2')

def condition_dir(condition):
    return os.path.join(RESULTS, CONDITIONS[condition])

def load_medium_model():
    model = read_sbml_model(GEM_XML)
    return model_editing.make_medium_model(model, MEDIUM)

def read_list(path):
    return [line.strip() for line in open(path) if line.strip()]

# prepare: per-sample expression files and the expanded task list

def stage_prepare():
    model = load_medium_model()

    for condition in CONDITIONS:
        out = condition_dir(condition)
        if not os.path.isdir(out):
            os.makedirs(out)
        omics_file = os.path.join(DATA, '%s_ensg_tpm.csv' % condition)
        expr_df, coverage = omics_data_manipulation.omics_preprocessing(model, omics_file, False)
        expr_df.to_csv(os.path.join(out, 'metabolic_gene_expression.csv'))
        with open(os.path.join(out, 'expression_data_summary.txt'), 'w') as fp:
            print('Number of metabolic genes\t%s' % len(expr_df.index), file=fp)
            print('Gene coverage\t%s\t' % coverage, file=fp)
        omics_data_manipulation.split_expression_data_by_column(
            os.path.join(out, 'metabolic_gene_expression.csv'),
            os.path.join(out, 'splited_omics_data/'))
        log.info('%s: %d metabolic genes, %d samples, coverage %s',
                 condition, len(expr_df.index), len(expr_df.columns), coverage)

    task_df = metabolic_task.metabolic_task_generation(
        model, read_list(PRESENT_METABOLITES), read_list(ESSENTIAL_REACTIONS), MEDIUM, TASKS)
    task_df.to_csv(EXPANDED_TASKS, index=False)
    log.info('Expanded task list: %d tasks -> %s', len(task_df), EXPANDED_TASKS)

# reconstruct: tINIT per sample, then task-driven gap filling

def reconstruct_one(sample, expression_file, out_root, generic_model, universal_model):
    sample_dir = os.path.join(out_root, 'reconstructed_models', sample)
    functional = os.path.join(sample_dir, 'functional_%s.xml' % sample)
    if os.path.isfile(functional):
        log.info('%s already reconstructed — skipping', sample)
        return

    # Creating the directory is the claim: it is atomic, so several workers can scan the
    # same sample list without ever reconstructing a sample twice. A directory left
    # behind by a killed worker blocks that sample until it is removed.
    try:
        os.makedirs(sample_dir)
    except OSError:
        log.info('%s claimed by another worker — skipping', sample)
        return

    start = time.time()
    expression_df = pd.read_csv(expression_file, index_col=0)
    scores = omics_score_calculation.calculate_rank_based_expression_score(expression_df, 0.25)
    weights = omics_score_calculation.reaction_score_calculation(generic_model, scores)

    status, objective, _, context_model = model_reconstruction.reconstruct_GEM(
        copy.deepcopy(generic_model), weights, read_list(PRESENT_METABOLITES),
        read_list(ESSENTIAL_REACTIONS), BIOMASS)

    if status != 2:
        log.warning('%s: tINIT returned status %s — no model written', sample, status)
        with open(os.path.join(out_root, 'failed_samples.txt'), 'a') as fp:
            fp.write('%s\t%s\n' % (sample, status))
        return

    for met in list(context_model.metabolites):
        if len(met._reaction) == 0:
            met.remove_from_model()
    draft_file = os.path.join(sample_dir, 'draft_%s.xml' % sample)
    write_sbml_model(context_model, draft_file, use_fbc_package=False)

    draft_model = model_editing.make_medium_model(context_model, MEDIUM)
    functional_model, gapfill_df, draft_task_df, failed_task_df = \
        gap_filling.fill_functional_metabolic_gaps(
            copy.deepcopy(universal_model), draft_model, EXPANDED_TASKS)

    gapfill_df.to_csv(os.path.join(sample_dir, 'gap_filling_result.csv'), index=False)
    draft_task_df.to_csv(os.path.join(sample_dir, 'draft_metabolic_task_result.csv'), index=False)
    failed_task_df.to_csv(os.path.join(sample_dir, 'failed_metabolic_task_result.csv'), index=False)

    delete.prune_unused_metabolites(functional_model)
    task_df = metabolic_task.evaluate_metabolic_task(functional_model, EXPANDED_TASKS)
    task_df.to_csv(os.path.join(sample_dir, 'functional_model_metabolic_task_result.csv'), index=False)
    write_sbml_model(functional_model, functional, use_fbc_package=False)

    passed = int((task_df['Task result'] == 'PASSED').sum())
    stats = {'sample': sample, 'objective_value': objective,
             'draft_reactions': len(draft_model.reactions),
             'functional_reactions': len(functional_model.reactions),
             'functional_metabolites': len(functional_model.metabolites),
             'functional_genes': len(functional_model.genes),
             'tasks_passed': passed, 'tasks_total': len(task_df),
             'seconds': round(time.time() - start, 1)}
    pd.DataFrame([stats]).to_csv(os.path.join(sample_dir, 'model_information.csv'), index=False)
    log.info('%s: %d reactions, %d/%d tasks, %.0fs',
             sample, stats['functional_reactions'], passed, len(task_df), stats['seconds'])

def stage_reconstruct(condition, shard, nshards, limit):
    out_root = condition_dir(condition)
    generic_model = load_medium_model()
    universal_model = load_medium_model()

    files = sorted(glob.glob(os.path.join(out_root, 'splited_omics_data', '*.csv')))
    files = [f for i, f in enumerate(files) if i % nshards == shard]
    if limit:
        files = files[:limit]
    log.info('%s shard %d/%d: %d samples', condition, shard, nshards, len(files))

    for path in files:
        sample = os.path.basename(path).rsplit('.csv', 1)[0]
        try:
            reconstruct_one(sample, path, out_root, generic_model, universal_model)
        except Exception as exc:                      # one bad sample must not stop the shard
            log.exception('%s failed: %s', sample, exc)
            with open(os.path.join(out_root, 'failed_samples.txt'), 'a') as fp:
                fp.write('%s\tEXCEPTION\t%s\n' % (sample, exc))

# flux: LAD fit of each sample-specific model

def predict_flux_one(sample, expression_file, model_file, flux_dir, generic_model):
    out_file = os.path.join(flux_dir, 'Flux_prediction_%s.csv' % sample)
    if os.path.isfile(out_file):
        return

    expression_df = pd.read_csv(expression_file, index_col=0)
    raw = omics_score_calculation.calculate_rank_based_expression_score(expression_df)
    scores = dict((k, max(v, 0.0)) for k, v in raw.items())
    weights = omics_score_calculation.reaction_score_calculation(generic_model, scores)

    context_model = read_sbml_model(model_file)
    obj = LAD.LAD()
    obj.load_cobra_model(context_model)

    model_reactions = set(r.id for r in context_model.reactions)
    non_boundary = set(r.id for r in context_model.reactions if not r.boundary)
    targets = dict((k, v) for k, v in weights.items() if k in model_reactions)

    status, _, flux = obj.run_LP_fitting(
        opt_flux=targets, flux_constraints={BIOMASS: [MIN_BIOMASS, 1000.0]})
    if flux is None:
        log.warning('%s: LAD returned status %s', sample, status)
        return

    # The analysis works on internal reactions, as the manuscript does.
    flux = dict((r, v) for r, v in flux.items() if r in non_boundary)
    with open(out_file, 'w') as fp:
        for rxn, value in flux.items():
            fp.write('%s,%s\n' % (rxn, value))

def stage_flux(condition, shard=0, nshards=1):
    out_root = condition_dir(condition)
    flux_dir = os.path.join(RESULTS, 'flux_%s' % condition)
    if not os.path.isdir(flux_dir):
        os.makedirs(flux_dir)
    generic_model = load_medium_model()

    # ftINIT models are written flat under models_<condition> by model_viability_check.py.
    # tINIT models sit one folder per sample, where a repaired model supersedes the
    # functional one, whose biomass tINIT left blocked and which therefore cannot meet
    # MIN_BIOMASS.
    models = sorted(glob.glob(os.path.join(RESULTS, 'models_%s' % condition, 'functional_*.xml')))
    if not models:
        for sample_dir in sorted(glob.glob(os.path.join(out_root, 'reconstructed_models', '*'))):
            models += (glob.glob(os.path.join(sample_dir, 'repaired_*.xml')) or
                       glob.glob(os.path.join(sample_dir, 'functional_*.xml')))
    models = [m for i, m in enumerate(models) if i % nshards == shard]
    log.info('%s: %d models to fit', condition, len(models))
    for model_file in models:
        sample = os.path.basename(model_file)[:-len('.xml')].split('_', 1)[1]
        expression_file = os.path.join(out_root, 'splited_omics_data', '%s.csv' % sample)
        start = time.time()
        try:
            predict_flux_one(sample, expression_file, model_file, flux_dir, generic_model)
            log.info('%s: flux fitted in %.0fs', sample, time.time() - start)
        except Exception as exc:
            log.exception('%s flux failed: %s', sample, exc)

# collect: one flux matrix per condition, plus a reconstruction summary

def stage_collect():
    for condition in CONDITIONS:
        flux_dir = os.path.join(RESULTS, 'flux_%s' % condition)
        profiles = {}
        for path in sorted(glob.glob(os.path.join(flux_dir, 'Flux_prediction_*.csv'))):
            sample = os.path.basename(path).rsplit('.csv', 1)[0].split('Flux_prediction_')[1]
            values = {}
            for line in open(path):
                rxn, value = line.strip().rsplit(',', 1)
                values[rxn] = float(value)
            profiles[sample] = values
        pd.DataFrame.from_dict(profiles).to_csv(os.path.join(RESULTS, 'flux_%s.csv' % condition))
        log.info('%s: flux matrix %s', condition, (len(profiles) and
                 pd.DataFrame.from_dict(profiles).shape))

        stats = [pd.read_csv(p) for p in
                 sorted(glob.glob(os.path.join(condition_dir(condition),
                                               'reconstructed_models', '*', 'model_information.csv')))]
        if stats:
            pd.concat(stats).to_csv(
                os.path.join(RESULTS, 'model_information_%s.csv' % condition), index=False)

def main():
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s',
                        level=logging.INFO, datefmt='%H:%M:%S')
    logging.getLogger('cobra').setLevel(logging.ERROR)

    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['prepare', 'reconstruct', 'flux', 'collect'])
    parser.add_argument('--condition', choices=list(CONDITIONS))
    parser.add_argument('--shard', type=int, default=0)
    parser.add_argument('--nshards', type=int, default=1)
    parser.add_argument('--limit', type=int, default=0)
    args = parser.parse_args()

    if not os.path.isdir(RESULTS):
        os.makedirs(RESULTS)
    log.info('arm=%s medium=%s results=%s', ARM, os.path.basename(MEDIUM), RESULTS)

    if args.stage == 'prepare':
        stage_prepare()
    elif args.stage == 'reconstruct':
        stage_reconstruct(args.condition, args.shard, args.nshards, args.limit)
    elif args.stage == 'flux':
        stage_flux(args.condition, args.shard, args.nshards)
    else:
        stage_collect()

if __name__ == '__main__':
    main()
