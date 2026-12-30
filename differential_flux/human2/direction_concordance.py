"""For every reaction the manuscript reports as differential, does its Human-GEM
counterpart move the same way, significant or not?

`Status` is magnitude-based (UP when |mean2| > |mean1|), so it does not depend on the sign
convention, which differs between the two reconstructions for PGK and GAPD. Reactions the
manuscript calls Reversed are reported separately.

  python differential_flux/human2/direction_concordance.py
"""

import csv
import os
import sys
from collections import defaultdict

import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flux_comparison import OUT, RECON, RECON_ACTIVITY, ROOT  # noqa: E402


def recon_to_humangem():
    """Recon 2M.2 reaction id -> the Human-GEM reactions annotated with it."""
    inverse = defaultdict(set)
    path = os.path.join(ROOT, 'reference', 'Human-GEM', 'model', 'reactions.tsv')
    with open(path) as fp:
        for row in csv.DictReader(fp, delimiter='\t'):
            for column in ('rxnBiGGID', 'rxnRecon3DID'):
                for token in (row[column] or '').strip().split(';'):
                    if token.strip():
                        inverse[token.strip()].add(row['rxns'].strip())
    return inverse


def concordance(published, ours, mapping, label, detail=None):
    """Compare the direction of every published reaction against its counterpart."""
    rows, ambiguous = [], 0
    for rxn in published.index:
        theirs = published.loc[rxn, 'Status']
        counterparts = [m for m in mapping.get(rxn, ()) if m in ours.index]
        if not counterparts:
            rows.append((rxn, theirs, None, None, None))
            continue
        # Several Human-GEM reactions can carry one Recon id. Take the best-supported one
        # and record when the counterparts do not agree among themselves.
        sub = ours.loc[counterparts]
        if sub['Status'].nunique() > 1:
            ambiguous += 1
        best = sub['P'].idxmin()
        rows.append((rxn, theirs, best, sub.loc[best, 'Status'], sub.loc[best, 'FDR']))

    df = pd.DataFrame(rows, columns=['recon_reaction', 'recon_status',
                                     'humangem_reaction', 'humangem_status', 'humangem_FDR'])
    tested = df[df['humangem_status'].notna()]
    comparable = tested[(tested['recon_status'].isin(['UP', 'DOWN']))
                        & (tested['humangem_status'].isin(['UP', 'DOWN']))]
    agree = (comparable['recon_status'] == comparable['humangem_status']).sum()
    n = len(comparable)

    print('%s' % label)
    print('   published differential reactions      %d' % len(df))
    print('   with a counterpart tested here        %d' % len(tested))
    print('   comparable (neither side Reversed)    %d   [counterparts disagreeing: %d]'
          % (n, ambiguous))
    if n:
        p = binomtest(agree, n, 0.5).pvalue
        print('   same direction                        %d / %d  (%.1f%%, binomial p = %.3g)'
              % (agree, n, 100.0 * agree / n, p))
        sig = comparable[comparable['humangem_FDR'] < 0.05]
        if len(sig):
            a2 = (sig['recon_status'] == sig['humangem_status']).sum()
            print('   among those also FDR < 0.05 here      %d / %d  (%.1f%%)'
                  % (a2, len(sig), 100.0 * a2 / len(sig)))
    if detail is not None:
        merged = detail.merge(df, left_on='Reaction', right_on='recon_reaction', how='left')
        for pathway, group in merged.groupby('Pathway', sort=False):
            ok = (group['recon_status'] == group['humangem_status']).sum()
            have = group['humangem_status'].notna().sum()
            print('     %-52s %d/%d same direction (of %d)'
                  % (pathway.replace('\n', ' ')[:52], ok, have, len(group)))
        print()
        cols = ['Pathway', 'Direction', 'Reaction', 'recon_status',
                'humangem_reaction', 'humangem_status', 'humangem_FDR']
        print(merged[cols].to_string(index=False))
    print()
    return df


def main():
    mapping = recon_to_humangem()

    ours_strata = pd.read_csv(os.path.join(OUT, 'All_flux_comparison_CD2_vs_CD1_fdr.csv'), index_col=0)
    published_strata = pd.read_csv(os.path.join(RECON_ACTIVITY, 'Differential_fluxes.csv'), index_col=0)
    enriched = pd.read_csv(os.path.join(RECON_ACTIVITY, 'enriched_pathway_reactions_CD.csv'))

    df = concordance(published_strata, ours_strata, mapping,
                     'CD 2 vs CD 1 - the 149 differential reactions')
    df.to_csv(os.path.join(OUT, 'direction_concordance_CD2_vs_CD1.csv'), index=False)

    concordance(published_strata.loc[published_strata.index.isin(enriched['Reaction'])],
                ours_strata, mapping,
                'CD 2 vs CD 1 - the 28 reactions of the six enriched pathways',
                detail=enriched)

    ours_disease = pd.read_csv(os.path.join(OUT, 'All_flux_comparison.csv'), index_col=0)
    if 'FDR' not in ours_disease.columns:
        ours_disease['FDR'] = float('nan')
    published_disease = pd.read_csv(os.path.join(RECON, 'Differential_fluxes.csv'), index_col=0)
    concordance(published_disease, ours_disease, mapping,
                'CD vs control - the 44 differential reactions')


if __name__ == '__main__':
    main()
