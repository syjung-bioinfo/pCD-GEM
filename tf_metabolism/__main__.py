import logging
import os
import glob
import time
import sys
import warnings
import os as _os
def _pkg_files_compat(package):
    import importlib, types
    mod = importlib.import_module(package)
    return _os.path.dirname(_os.path.abspath(mod.__file__))
from cobra.io import read_sbml_model

import numpy as np
import pandas as pd
import tqdm

from tf_metabolism.metabolic_simulation import flux_prediction
from tf_metabolism.metabolic_simulation import flux_sum
from tf_metabolism.omics_integration import tINIT
from tf_metabolism.metabolic_simulation import Simulator

from tf_metabolism.utils import argument_parser
from tf_metabolism.utils import run_umap

from tf_metabolism.statistical_analysis import statistical_comparison
from tf_metabolism.statistical_analysis import enrichment

from tf_metabolism.metabolic_model import model_editing
from tf_metabolism import __version__

def reconstruct_GEM(biomass_reaction, generic_model_file, universal_model_file, medium_file,
                    output_dir, omics_file, present_metabolite_file, essential_reaction_file,
                    metabolic_task_file):
    if not os.path.isdir(output_dir):
        os.mkdir(output_dir)

    reconstructed_models_dir = os.path.join(output_dir, 'reconstructed_models')
    if os.path.isdir(reconstructed_models_dir) and len(glob.glob(reconstructed_models_dir + '/*/functional_*.xml')) > 0:
        logging.info('GEM reconstruction already done for %s — skipping.' % output_dir)
        return

    generic_cobra_model = read_sbml_model(generic_model_file)
    universal_model = read_sbml_model(universal_model_file)
    generic_cobra_model = model_editing.make_medium_model(generic_cobra_model, medium_file)
    universal_model = model_editing.make_medium_model(universal_model, medium_file)

    tINIT.omics_preprocessing(generic_cobra_model, output_dir, omics_file, use_normalization=False)
    tINIT.reconstruct_GEMs(generic_cobra_model, universal_model, biomass_reaction,
                           'INIT', 'rank', present_metabolite_file, essential_reaction_file,
                           metabolic_task_file, medium_file, output_dir)

def predict_metabolic_fluxes(output_dir, flux_output_dir, model_dir, getpra_file, generic_model_file):
    flux_csv = output_dir + '/%s.csv' % os.path.basename(flux_output_dir)
    if os.path.isfile(flux_csv):
        logging.info('Flux prediction already done (%s) — skipping.' % flux_csv)
        return

    if not os.path.isdir(flux_output_dir):
        os.mkdir(flux_output_dir)

    flux_profiles = {}
    for each_dir in glob.glob('%s/reconstructed_models/*' % model_dir):
        each_model_file = glob.glob(each_dir + '/functional_*.xml')[0]
        sample_name = os.path.basename(each_model_file).split('.xml')[0].split('functional_')[1].strip()
        omics_file = '%s/splited_omics_data/%s.csv' % (model_dir, sample_name)
        predicted_flux = flux_prediction.calculate_flux(
            flux_output_dir, omics_file, getpra_file, False, generic_model_file, each_model_file)
        flux_profiles[sample_name] = predicted_flux if not isinstance(predicted_flux, bool) else {}

    output_folder_basename = os.path.basename(flux_output_dir)
    pd.DataFrame.from_dict(flux_profiles).to_csv(output_dir + '/%s.csv' % output_folder_basename)

def predict_enriched_metabolic_pathways(output_dir, cobra_model, diff_flux_df, background_reactions,
                                         flux1_df=None, flux2_df=None):

    def compute_pathway_logfc(pathway_df, selected_df):
        logfc_map = {}
        logfc_col = 'log2 (condition2/condition1)'
        for pathway in pathway_df.index:
            rxns = [r.id for r in cobra_model.reactions
                    if r.subsystem.split(';')[0].strip() == pathway
                    and r.id in selected_df.index]
            if not rxns:
                logfc_map[pathway] = float('nan')
                continue
            # Mean of per-reaction log2FC (already computed, NaN-safe)
            vals = selected_df.loc[selected_df.index.intersection(rxns), logfc_col].dropna()
            logfc_map[pathway] = float(vals.mean()) if len(vals) > 0 else float('nan')
        pos = list(pathway_df.columns).index('Adjusted P-value') + 1
        pathway_df.insert(pos, 'log2FC', pd.Series(logfc_map))
        return pathway_df

    up_df = diff_flux_df[diff_flux_df['Status'] == 'UP']
    up_pathway_df = enrichment.pathway_enrichment_analysis(cobra_model, list(up_df.index), background_reactions)
    up_pathway_df = compute_pathway_logfc(up_pathway_df, up_df)
    up_pathway_df.to_csv(output_dir + '/Up_regulated_pathways.csv')

    down_df = diff_flux_df[diff_flux_df['Status'] == 'DOWN']
    down_pathway_df = enrichment.pathway_enrichment_analysis(cobra_model, list(down_df.index), background_reactions)
    down_pathway_df = compute_pathway_logfc(down_pathway_df, down_df)
    down_pathway_df.to_csv(output_dir + '/Down_regulated_pathways.csv')

def run_targeting_simulation(output_dir, targeting_result_dir):
    for each_folder in glob.glob(output_dir + '/condition2/reconstructed_models/*'):
        basename = os.path.basename(each_folder)
        result_file = targeting_result_dir + '/MOMA_target_results_%s.csv' % basename
        if os.path.isfile(result_file):
            logging.info('MOMA targeting already done for %s — skipping.' % basename)
            continue
        model_file = glob.glob(each_folder + '/functional_%s.xml' % basename)[0]
        flux_file = glob.glob(output_dir + '/flux2/Flux_prediction_%s.csv' % basename)[0]

        flux_dist = {}
        with open(flux_file, 'r') as fp:
            for line in fp:
                sptlist = line.strip().split(',')
                flux_dist[sptlist[0].strip()] = float(sptlist[1].strip())

        cobra_model = read_sbml_model(model_file)
        for rxn in cobra_model.reactions:
            flux_dist.setdefault(rxn.id, 0.0)

        obj = Simulator.Simulator()
        obj.load_cobra_model(cobra_model)
        non_boundary = {rxn.id for rxn in cobra_model.reactions if not rxn.boundary}

        results = {}
        for gene in tqdm.tqdm(cobra_model.genes):
            flux_constraints = {rxn.id: [0.0, 0.0] for rxn in gene.reactions}
            _, _, perturbed = obj.run_MOMA(wild_flux=flux_dist, flux_constraints=flux_constraints)
            if perturbed is not False:
                results[gene.id] = {rxn: v for rxn, v in perturbed.items() if rxn in non_boundary}

        pd.DataFrame.from_dict(results).to_csv(
            targeting_result_dir + '/MOMA_target_results_%s.csv' % basename)

def main():
    start = time.time()
    logging.basicConfig(format='%(levelname)s: %(message)s', level=logging.INFO)
    # Keep cobra/libsbml warnings suppressed throughout the run
    logging.getLogger('cobra').setLevel(logging.ERROR)

    parser = argument_parser(version=__version__)
    options = parser.parse_args()
    output_dir   = options.output_dir
    omics_file1  = options.input_omics_file1
    omics_file2  = options.input_omics_file2

    os.makedirs(output_dir, exist_ok=True)
    output_dir_c1       = '%s/condition1' % output_dir
    output_dir_c2       = '%s/condition2' % output_dir
    output_dir_f1       = '%s/flux1' % output_dir
    output_dir_f2       = '%s/flux2' % output_dir
    output_viz_dir      = '%s/viz' % output_dir
    targeting_result_dir = '%s/targeting_results' % output_dir
    os.makedirs(output_viz_dir, exist_ok=True)
    os.makedirs(targeting_result_dir, exist_ok=True)

    # Resource files
    def _data(fname):
        return _os.path.join(_pkg_files_compat('tf_metabolism'), 'data', fname)

    getpra_file             = _data('GeTPRA.txt')
    metabolic_task_file     = _data('MetabolicTasks_bigg.csv')
    medium_file             = _data('RPMI1640_medium.txt')
    present_metabolite_file = _data('essential_metabolites_bigg.txt')
    essential_reaction_file = _data('essential_reactions.txt')
    generic_model_file      = _data('Recon2M.2_Entrez_Gene_BIGG.xml')

    logging.info('Loading metabolic model …')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        cobra_model = read_sbml_model(generic_model_file)
    logging.info('Model loaded.')

    # Differential expression
    omics1_df = pd.read_csv(omics_file1, index_col=0)
    omics2_df = pd.read_csv(omics_file2, index_col=0)
    statistical_comparison.two_grouped_data_comparison(omics1_df, omics2_df, p_value_cutoff=0.05)\
        .to_csv(output_dir + '/Differentially_expressed_transcripts.csv')

    # GEM reconstruction
    for omics_file, out_dir in [(omics_file1, output_dir_c1), (omics_file2, output_dir_c2)]:
        reconstruct_GEM('biomass_reaction', generic_model_file, generic_model_file, medium_file,
                        out_dir, omics_file, present_metabolite_file, essential_reaction_file,
                        metabolic_task_file)

    # Flux prediction
    predict_metabolic_fluxes(output_dir, output_dir_f1, output_dir_c1, getpra_file, generic_model_file)
    predict_metabolic_fluxes(output_dir, output_dir_f2, output_dir_c2, getpra_file, generic_model_file)

    # Differential flux
    flux_file1 = '%s/flux1.csv' % output_dir
    flux_file2 = '%s/flux2.csv' % output_dir
    flux1_df = pd.read_csv(flux_file1, index_col=0)
    flux2_df = pd.read_csv(flux_file2, index_col=0)

    # Reactions with zero flux in every sample are dropped. fillna(0) first: NaN marks a
    # reaction absent from a model, and NaN != 0 would keep an all-zero reaction that one
    # model lacks.
    common_idx = flux1_df.index.intersection(flux2_df.index)
    combined   = flux1_df.loc[common_idx].join(flux2_df.loc[common_idx],
                                               lsuffix='_c1', rsuffix='_c2')
    keep_idx   = combined.index[(combined.fillna(0) != 0).any(axis=1)]
    flux1_df   = flux1_df.loc[flux1_df.index.intersection(keep_idx)]
    flux2_df   = flux2_df.loc[flux2_df.index.intersection(keep_idx)]

    diff_flux_df = statistical_comparison.two_grouped_data_comparison(
        flux1_df, flux2_df, p_value_cutoff=0.05, filter_by='adaptive',
        rbc_cutoff=0.5)
    # LP solver precision floor, for the differential call only: group means that agree to
    # ~1e-20 with ~0 variance drive Welch's t to infinity. Such reactions stay in the tested
    # set as not different.
    if not diff_flux_df.empty:
        delta = (diff_flux_df['Condition2 mean'] - diff_flux_df['Condition1 mean']).abs()
        diff_flux_df = diff_flux_df[delta >= 1e-9]
    diff_flux_df.to_csv(output_dir + '/Differential_fluxes.csv')
    all_flux_df = statistical_comparison.two_grouped_data_comparison(
        flux1_df, flux2_df, p_value_cutoff=0.05, filter_by='None')
    all_flux_df.to_csv(output_dir + '/All_flux_comparison.csv')

    # Flux sum
    flux_sum.calculate_flux_sum(cobra_model, flux_file1, flux_file2, flux_fillna=False, p_value_cutoff=0.05)\
        .to_csv('%s/flux_sum_results.csv' % output_dir)

    # Gene-subsystem flux
    expressed_genes = (set(str(g) for g in pd.read_csv('%s/metabolic_gene_expression.csv' % output_dir_c1, index_col=0).index) |
                       set(str(g) for g in pd.read_csv('%s/metabolic_gene_expression.csv' % output_dir_c2, index_col=0).index))
    flux_sum.generate_gene_subsystem_flux(cobra_model, flux_file1, flux_file2, flux_fillna=False, expressed_genes=expressed_genes)\
        .to_csv('%s/gene_subsystem_flux.csv' % output_dir, index=False)

    if diff_flux_df.empty:
        logging.warning('No significant reactions found with P < 0.05.')
        logging.info(time.strftime("Elapsed time %H:%M:%S", time.gmtime(time.time() - start)))
        sys.exit(0)

    # Pathway enrichment
    gpr_rxns = {r.id for r in cobra_model.reactions if r.gene_reaction_rule.strip()}
    # The background is the GPR-annotated reactions the comparison could return; reactions
    # never tested would inflate the odds ratio.
    background = [r for r in all_flux_df.index if r in gpr_rxns]
    diff_flux_df_gpr = diff_flux_df[diff_flux_df.index.isin(gpr_rxns)]
    predict_enriched_metabolic_pathways(output_dir, cobra_model, diff_flux_df_gpr, background, flux1_df, flux2_df)

    # MOMA knockout of every gene
    run_targeting_simulation(output_dir, targeting_result_dir)

    # PCA and UMAP of all and of the differential reactions
    run_umap(None, output_dir, output_viz_dir, output_dir + '/Differential_fluxes.csv', mode='all')

    target_reactions_df = run_umap(None, output_dir, output_viz_dir, output_dir + '/Differential_fluxes.csv', mode='df')
    if not target_reactions_df:
        logging.warning('No DF reactions — the DF embedding is empty.')

    logging.info(time.strftime("Elapsed time %H:%M:%S", time.gmtime(time.time() - start)))

if __name__ == '__main__':
    main()
