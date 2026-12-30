"""Human-GEM v2 replication of the Recon 2M.2 results, scored against them.

  1. CD and control differ      -> differential reactions, PCA
  2. CD splits into two strata  -> k-means (k = 2), agreement with the CD 1 / CD 2 labels

Thresholds as on Recon 2M.2: Wilcoxon rank-sum p < 0.05 and |rank-biserial| > 0.5; k-means
with n_init = 50 and random_state = 42 on the standardized pooled matrices.
"""

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, '.')
from tf_metabolism.statistical_analysis import statistical_comparison

ROOT = 'data/human2'
ARM = 'ftinit_lad'
RESULTS = os.path.join(ROOT, 'results', 'pediatric_GSE117993', ARM)
# Optional quantile cap on the clustering features; 0 (default) applies none.
WINSOR_QUANTILE = float(os.environ.get('HUMAN2_WINSOR', '0'))
OUT = os.path.join(RESULTS, 'analysis')

RECON = 'data/recon2m2/cd_vs_control'
RECON_LABELS = 'data/recon2m2/cd2_vs_cd1/CD_cluster_rxn_flux.csv'
# Recon 2M.2 CD 2 versus CD 1 result.
RECON_ACTIVITY = 'data/recon2m2/cd2_vs_cd1'
# The marker panel is mostly non-metabolic, so it has to come from the unfiltered
# symbol-indexed matrix rather than the Human-GEM gene subset used for reconstruction.
FULL_EXPRESSION = 'data/input_data/GSE117993_expression_matrix.csv.gz'

RBC_CUTOFF = 0.5
P_CUTOFF = 0.05
KMEANS = dict(n_clusters=2, n_init=50, random_state=42)

# Marker panel of the Methods; TNF is not part of the inflammatory set.
INFLAMMATORY_MARKERS = ['IL1B', 'CXCL8', 'STAT1', 'CXCL10', 'IFITM1', 'MMP3', 'S100A8']
COLONOCYTE_MARKERS = ['AQP8', 'SLC26A3', 'CA1', 'CA2', 'CDX2', 'HNF4A', 'PPARG']

def drop_all_zero(a, b):
    """Remove reactions carrying zero flux in every sample of both groups, the rule used on
    Recon 2M.2, so that the two reconstructions are tested on the same basis."""
    shared = a.index.intersection(b.index)
    combined = a.loc[shared].join(b.loc[shared], lsuffix='_c1', rsuffix='_c2')
    # fillna(0) first: a reaction absent from a model is NaN, and NaN != 0 is True, so
    # the raw test would keep an all-zero reaction that any one model happens to lack.
    keep = combined.index[(combined.fillna(0) != 0).any(axis=1)]
    return a.loc[a.index.intersection(keep)], b.loc[b.index.intersection(keep)]

def load_flux():
    ctrl = pd.read_csv(os.path.join(RESULTS, 'flux_Control.csv'), index_col=0)
    cd = pd.read_csv(os.path.join(RESULTS, 'flux_CD.csv'), index_col=0)
    return ctrl, cd

def differential_flux(ctrl, cd):
    """Reactions whose flux differs between control and CD, manuscript thresholds."""
    ctrl, cd = drop_all_zero(ctrl, cd)
    diff = statistical_comparison.two_grouped_data_comparison(
        ctrl, cd, p_value_cutoff=P_CUTOFF, filter_by='adaptive',
        rbc_cutoff=RBC_CUTOFF)
    every = statistical_comparison.two_grouped_data_comparison(
        ctrl, cd, p_value_cutoff=P_CUTOFF, filter_by='None')
    diff.to_csv(os.path.join(OUT, 'Differential_fluxes.csv'))
    every.to_csv(os.path.join(OUT, 'All_flux_comparison.csv'))
    return diff, every

def subtype_cd(ctrl, cd, diff):
    """k-means k=2 on the differential-reaction fluxes of the CD samples."""
    reactions = [r for r in diff.index if r in ctrl.index and r in cd.index]
    control = ctrl.loc[reactions].fillna(0.0).T
    disease = cd.loc[reactions].fillna(0.0).T

    # Off by default: on the ftINIT models the split is the same with and without a cap.
    if WINSOR_QUANTILE:
        cap = pd.concat([disease, control], axis=0).quantile(WINSOR_QUANTILE)
        disease = disease.clip(upper=cap, axis=1).clip(lower=-cap, axis=1)
        control = control.clip(upper=cap, axis=1).clip(lower=-cap, axis=1)

    scaler = StandardScaler().fit(pd.concat([disease, control], axis=0))
    disease_scaled = scaler.transform(disease)
    control_scaled = scaler.transform(control)

    km = KMeans(**KMEANS).fit(disease_scaled)
    control_mean = control_scaled.mean(axis=0)
    distances = [np.linalg.norm(km.cluster_centers_[k] - control_mean) for k in (0, 1)]
    # CD 1 is the cluster whose centroid lies closer to the control mean.
    near = int(np.argmin(distances))
    labels = pd.Series(np.where(km.labels_ == near, 1, 2), index=disease.index, name='cluster')
    labels.to_csv(os.path.join(OUT, 'CD_subtypes.csv'))

    pca = PCA(n_components=min(10, disease_scaled.shape[1]))
    scores = pca.fit_transform(np.vstack([control_scaled, disease_scaled]))
    embedding = pd.DataFrame(
        scores[:, :3], columns=['PC1', 'PC2', 'PC3'],
        index=list(control.index) + list(disease.index))
    embedding['group'] = ['Control'] * len(control) + ['CD'] * len(disease)
    embedding['subtype'] = ([''] * len(control) +
                            ['CD %d' % v for v in labels.loc[disease.index]])
    embedding.to_csv(os.path.join(OUT, 'pca_embedding.csv'))

    return labels, reactions, pca.explained_variance_ratio_[:3]

def differential_between_strata(cd, labels):
    """The manuscript's second differential comparison: CD 1 against CD 2.

    Same test and thresholds as the control-versus-CD comparison; condition 1 is CD 1, so
    the reported direction reads as CD 2 relative to CD 1.
    """
    first = cd[[s for s in labels[labels == 1].index if s in cd.columns]]
    second = cd[[s for s in labels[labels == 2].index if s in cd.columns]]

    first, second = drop_all_zero(first, second)
    diff = statistical_comparison.two_grouped_data_comparison(
        first, second, p_value_cutoff=P_CUTOFF, filter_by='adaptive',
        rbc_cutoff=RBC_CUTOFF)
    every = statistical_comparison.two_grouped_data_comparison(
        first, second, p_value_cutoff=P_CUTOFF, filter_by='None')
    diff.to_csv(os.path.join(OUT, 'Differential_fluxes_CD2_vs_CD1.csv'))
    every.to_csv(os.path.join(OUT, 'All_flux_comparison_CD2_vs_CD1.csv'))
    return diff, every

def compare_with_recon(labels):
    """Agreement between the Human-GEM v2 subtypes and the published Recon 2M.2 ones."""
    published = pd.read_csv(RECON_LABELS).set_index('GSM_ID')['cluster']
    shared = labels.index.intersection(published.index)
    if len(shared) == 0:
        return {'shared_samples': 0}

    ours, theirs = labels.loc[shared], published.loc[shared]
    table = pd.crosstab(theirs, ours)
    table.to_csv(os.path.join(OUT, 'subtype_crosstab_vs_recon.csv'))

    agree = float((ours == theirs).mean())
    # The cluster numbering is arbitrary only up to the control-proximity rule, which
    # both runs apply, so the flipped reading is reported but not used as the answer.
    flipped = float((ours == theirs.map({1: 2, 2: 1})).mean())

    a = int(((ours == 1) & (theirs == 1)).sum())
    b = int(((ours == 1) & (theirs == 2)).sum())
    c = int(((ours == 2) & (theirs == 1)).sum())
    d = int(((ours == 2) & (theirs == 2)).sum())
    odds, p = fisher_exact([[a, b], [c, d]])

    n = len(shared)
    p_obs = agree
    p_exp = (((ours == 1).sum() * (theirs == 1).sum() +
              (ours == 2).sum() * (theirs == 2).sum()) / float(n * n))
    kappa = (p_obs - p_exp) / (1 - p_exp) if p_exp < 1 else float('nan')

    return {'shared_samples': n, 'agreement': agree, 'agreement_if_flipped': flipped,
            'cohens_kappa': kappa, 'fisher_odds_ratio': float(odds), 'fisher_p': float(p),
            'contingency': {'ours1_theirs1': a, 'ours1_theirs2': b,
                            'ours2_theirs1': c, 'ours2_theirs2': d},
            'our_sizes': {1: int((ours == 1).sum()), 2: int((ours == 2).sum())},
            'published_sizes': {1: int((theirs == 1).sum()), 2: int((theirs == 2).sum())}}

def marker_check(labels):
    """Are the CD 2 samples the inflamed ones, by the manuscript's marker panel?"""
    expression = pd.read_csv(FULL_EXPRESSION, index_col=0)
    cd1 = [s for s in labels[labels == 1].index if s in expression.columns]
    cd2 = [s for s in labels[labels == 2].index if s in expression.columns]

    rows = []
    for panel, genes in (('inflammatory', INFLAMMATORY_MARKERS),
                         ('colonocyte', COLONOCYTE_MARKERS)):
        for gene in genes:
            if gene not in expression.index:
                rows.append({'panel': panel, 'gene': gene,
                             'status': 'not in the expression matrix'})
                continue
            values = expression.loc[gene]
            g1, g2 = values[cd1].astype(float), values[cd2].astype(float)
            _, p = mannwhitneyu(g2, g1, alternative='two-sided')
            rows.append({'panel': panel, 'gene': gene,
                         'CD1_median': float(np.median(g1)),
                         'CD2_median': float(np.median(g2)),
                         'log2FC_CD2_over_CD1': float(np.log2((np.median(g2) + 1) /
                                                              (np.median(g1) + 1))),
                         'p': float(p), 'status': 'tested'})

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'marker_genes_CD2_vs_CD1.csv'), index=False)
    return df

def compare_differential_reactions(diff, every, published_path=None, out_name=None):
    """Do the two models call the same reactions differential, in the same direction?

    The namespaces differ, so Human-GEM reactions are mapped back to Recon 2M.2 through
    the rxnBiGGID / rxnRecon3DID columns of Human-GEM's own annotation table. Only the
    Recon reactions that have a Human-GEM counterpart at all can be recovered, so the
    denominator is reported alongside the overlap.
    """
    import csv
    from collections import defaultdict

    recon_ids = defaultdict(set)      # Human-GEM reaction -> Recon 2M.2 ids
    path = os.path.join(ROOT, 'reference', 'Human-GEM', 'model', 'reactions.tsv')
    with open(path) as fp:
        for row in csv.DictReader(fp, delimiter='\t'):
            for column in ('rxnBiGGID', 'rxnRecon3DID'):
                for token in (row[column] or '').strip().split(';'):
                    token = token.strip()
                    if token:
                        recon_ids[row['rxns'].strip()].add(token)

    published = pd.read_csv(published_path or os.path.join(RECON, 'Differential_fluxes.csv'),
                            index_col=0)
    recon_flux = pd.read_csv(os.path.join(RECON, 'flux1.csv'), index_col=0)
    recon_tested = set(recon_flux.index)

    ours_mapped = set()
    for rxn in diff.index:
        ours_mapped |= recon_ids.get(rxn, set())
    tested_mapped = set()
    for rxn in every.index:
        tested_mapped |= recon_ids.get(rxn, set())

    published_recoverable = set(published.index) & tested_mapped
    overlap = set(published.index) & ours_mapped

    rows = []
    for rxn in sorted(published.index):
        rows.append({'recon_reaction': rxn,
                     'recon_status': published.loc[rxn, 'Status'],
                     'has_humangem_counterpart': rxn in tested_mapped,
                     'differential_in_humangem': rxn in ours_mapped})
    pd.DataFrame(rows).to_csv(
        os.path.join(OUT, out_name or 'recon_differential_recovery.csv'), index=False)

    return {'humangem_differential': int(len(diff)),
            'humangem_differential_mapped_to_recon': len(ours_mapped),
            'recon_differential': int(len(published)),
            'recon_differential_with_humangem_counterpart': len(published_recoverable),
            'recovered': len(overlap),
            'recovery_rate_of_recoverable': (len(overlap) / len(published_recoverable)
                                             if published_recoverable else None)}

def main():
    os.makedirs(OUT, exist_ok=True)
    ctrl, cd = load_flux()
    summary = {'arm': ARM,
               'n_control': ctrl.shape[1], 'n_cd': cd.shape[1],
               'reactions_control': ctrl.shape[0], 'reactions_cd': cd.shape[0]}

    diff, every = differential_flux(ctrl, cd)
    summary['reactions_tested'] = int(len(every))
    summary['differential_reactions'] = int(len(diff))
    if 'Status' in diff.columns:
        summary['differential_by_status'] = diff['Status'].value_counts().to_dict()

    summary['reaction_level_vs_recon'] = compare_differential_reactions(diff, every)

    labels, reactions, variance = subtype_cd(ctrl, cd, diff)
    summary['clustering_reactions'] = len(reactions)
    summary['clustering_winsor_quantile'] = WINSOR_QUANTILE
    summary['pca_variance_explained'] = [float(v) for v in variance]
    summary['subtype_sizes'] = {1: int((labels == 1).sum()), 2: int((labels == 2).sum())}
    summary['vs_recon_subtypes'] = compare_with_recon(labels)

    strata_diff, strata_every = differential_between_strata(cd, labels)
    summary['strata_differential'] = {
        'reactions_tested': int(len(strata_every)),
        'differential_reactions': int(len(strata_diff)),
        'by_status': (strata_diff['Status'].value_counts().to_dict()
                      if 'Status' in strata_diff.columns else {}),
        'vs_recon': compare_differential_reactions(
            strata_diff, strata_every,
            published_path=os.path.join(RECON_ACTIVITY, 'Differential_fluxes.csv'),
            out_name='recon_strata_differential_recovery.csv'),
    }

    markers = marker_check(labels)
    tested = markers[markers['status'] == 'tested']
    summary['markers'] = {
        'inflammatory_up_in_CD2': int(((tested['panel'] == 'inflammatory') &
                                       (tested['log2FC_CD2_over_CD1'] > 0)).sum()),
        'inflammatory_tested': int((tested['panel'] == 'inflammatory').sum()),
        'colonocyte_down_in_CD2': int(((tested['panel'] == 'colonocyte') &
                                       (tested['log2FC_CD2_over_CD1'] < 0)).sum()),
        'colonocyte_tested': int((tested['panel'] == 'colonocyte').sum()),
    }

    with open(os.path.join(OUT, 'summary.json'), 'w') as fp:
        json.dump(summary, fp, indent=2, default=str)
    print(json.dumps(summary, indent=2, default=str))

if __name__ == '__main__':
    main()
