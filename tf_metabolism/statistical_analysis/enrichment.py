import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests


def pathway_enrichment_analysis(cobra_model, selected_reactions, background_reactions=None):
    """Fisher over-representation of subsystems among the selected reactions.

    The odds ratio is the plain 2x2 ratio (a*d)/(b*c) from the same table the
    p-value comes from, so the two always agree. This used to go through
    gseapy.enrichr, whose p-value is bit-identical to scipy's but whose odds ratio
    is not the table's — the published tables carry the Fisher value, which gseapy
    could not reproduce. Doing the test here also drops a dependency whose version
    had to be pinned to keep results stable.

    Pathways smaller than 3 reactions, or overlapping the selection in fewer than
    3, are not tested: a one- or two-reaction overlap is not an enrichment signal
    and it pulls the BH correction down for everything else.
    """
    if background_reactions is None:
        background = {r.id for r in cobra_model.reactions}
    else:
        background = set(background_reactions)
    selected = set(selected_reactions) & background

    cols = ['Overlap', 'P-value', 'Adjusted P-value', 'Odds ratio', 'Reactions']

    pathway_info = {}
    for reaction in cobra_model.reactions:
        if reaction.id not in background:
            continue
        for subsystem in (s.strip() for s in reaction.subsystem.split(';')):
            if not subsystem or subsystem.lower() == 'unassigned':
                continue
            pathway_info.setdefault(subsystem, set()).add(reaction.id)

    rows, index = [], []
    for pathway, pathway_reactions in pathway_info.items():
        overlap = pathway_reactions & selected
        if len(pathway_reactions) < 3 or len(overlap) < 3:
            continue
        a = len(overlap)
        b = len(pathway_reactions) - a
        c = len(selected) - a
        d = len(background) - len(selected) - b
        _, pvalue = fisher_exact([[a, b], [c, d]], alternative='greater')
        odds = float('inf') if b * c == 0 else (a * d) / (b * c)
        rows.append(['%d/%d' % (a, len(pathway_reactions)), pvalue, odds,
                     ';'.join(sorted(overlap))])
        index.append(pathway)

    if not rows:
        return pd.DataFrame(columns=cols)

    df = pd.DataFrame(rows, index=index,
                      columns=['Overlap', 'P-value', 'Odds ratio', 'Reactions'])
    df.insert(2, 'Adjusted P-value',
              multipletests(df['P-value'].values, method='fdr_bh')[1])
    df = df[df['Odds ratio'] > 1]
    return df[cols].sort_values('P-value', kind='mergesort')
