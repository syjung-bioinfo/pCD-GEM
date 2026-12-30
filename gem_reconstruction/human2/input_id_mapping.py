"""Translate the Recon 2M.2 pipeline inputs of the IBD study into Human-GEM v2 identifiers.

Produces, under data/human2/data/:
  Human-GEM_RPMI1640_medium.txt      medium bounds keyed by Human-GEM exchange reaction
  Human-GEM_essential_metabolites.txt
  Human-GEM_essential_reactions.txt
  Human-GEM_MetabolicTasks.csv
  Control_ensg_tpm.csv / CD_ensg_tpm.csv
  id_mapping_report.md
"""

import csv
import os
import re
from collections import defaultdict

import pandas as pd

ROOT = 'data/human2'
GEM = os.path.join(ROOT, 'reference', 'Human-GEM')
OUT = os.path.join(ROOT, 'data')
os.makedirs(OUT, exist_ok=True)
SRC = '.'
SRC_DATA = os.path.join(SRC, 'tf_metabolism', 'data')

BIOMASS = 'MAR13082'          # Generic human cell biomass reaction
O2_EXCHANGE_BIGG = 'o2'

# BiGG metabolite spellings that Human-GEM's metBiGGID column does not carry
MET_ALIASES = {'glc': 'glc__D'}

# Recon 2M.2 reaction ids with no BiGG/Recon3D entry in Human-GEM, resolved by
# reaction equation against reference/Human-GEM/model/Human-GEM.txt.
RXN_ALIASES = {
    'biomass_reaction': BIOMASS,
    'EX_trp_L_LPAREN_e_RPAREN_': 'MAR09045',   # tryptophan[e] <=>
    'NADH2_u10m': 'MAR06921',                  # respiratory complex I
    'CYOR_u10m': 'MAR06918',                   # respiratory complex III
    'CYOOm3': 'MAR06914',                      # respiratory complex IV
}

# Recon 2M.2 essential reactions with no Human-GEM counterpart. Human-GEM resolves
# the glycerolipid acyltransferase steps into chain-length-specific reactions and
# carries no equivalent of Recon's artificial palmitate reaction, so no single
# reaction can stand in for them.
RXN_NO_COUNTERPART = {'AGPAT1', 'GPAM_hs', 'ARTPLM2', 'r0295'}

notes = []

def load_tsv(name):
    path = os.path.join(GEM, 'model', name)
    with open(path) as fp:
        return list(csv.DictReader(fp, delimiter='\t'))

def strip(v):
    return (v or '').strip().strip('"')

# Human-GEM annotation tables

met_rows = load_tsv('metabolites.tsv')
rxn_rows = load_tsv('reactions.tsv')
gene_rows = load_tsv('genes.tsv')

# BiGG metabolite id -> {compartment: Human-GEM metabolite id}
met_by_bigg = defaultdict(dict)
for r in met_rows:
    b = strip(r['metBiGGID'])
    if b:
        mid = strip(r['mets'])
        met_by_bigg[b][mid[-1]] = mid

# BiGG reaction id -> [Human-GEM reaction ids]; Recon3D ids are the fallback,
# consulted only for ids the BiGG column does not carry.
rxn_by_bigg = defaultdict(list)
rxn_by_recon3d = defaultdict(list)
for r in rxn_rows:
    for column, target in (('rxnBiGGID', rxn_by_bigg), ('rxnRecon3DID', rxn_by_recon3d)):
        for token in strip(r[column]).split(';'):
            token = token.strip()
            if token:
                target[token].append(strip(r['rxns']))

# Entrez gene id -> [ENSG ids]
ensg_by_entrez = defaultdict(list)
for r in gene_rows:
    ez = strip(r['geneEntrezID'])
    if ez:
        for token in ez.split(';'):
            token = token.strip()
            if token:
                ensg_by_entrez[token].append(strip(r['genes']))

GEM_GENES = [strip(r['genes']) for r in gene_rows]

def resolve_met(bigg_with_comp):
    """'3pg_c' -> Human-GEM metabolite id, trying BiGG spelling variants."""
    base, comp = bigg_with_comp.rsplit('_', 1)
    for cand in (base, MET_ALIASES.get(base), base.replace('_L', '__L'),
                 base.replace('_D', '__D'), base.replace('_R', '__R'),
                 base.split('_')[0]):
        if cand and cand in met_by_bigg and comp in met_by_bigg[cand]:
            return met_by_bigg[cand][comp], cand
    return None, base

def resolve_rxn(bigg_id, model_rxn_ids):
    """Recon 2M.2 reaction id -> [Human-GEM reaction ids], '' if deliberately dropped."""
    if bigg_id in RXN_NO_COUNTERPART:
        return []
    if bigg_id in RXN_ALIASES:
        return [RXN_ALIASES[bigg_id]]
    for table in (rxn_by_bigg, rxn_by_recon3d):
        hits = [x for x in table.get(bigg_id, []) if x in model_rxn_ids]
        if hits:
            return hits
    return []

# Human-GEM exchange reactions

import cobra  # noqa: E402

model = cobra.io.read_sbml_model(os.path.join(GEM, 'model', 'Human-GEM.xml'))
notes.append('Human-GEM v%s loaded: %d reactions, %d metabolites, %d genes'
             % (open(os.path.join(GEM, 'version.txt')).read().strip(),
                len(model.reactions), len(model.metabolites), len(model.genes)))

# exchange reaction (single metabolite, extracellular) -> metabolite id
exchange_of_met = {}
for r in model.reactions:
    if r.boundary and len(r.metabolites) == 1:
        met = list(r.metabolites)[0]
        exchange_of_met.setdefault(met.id, r.id)
notes.append('Boundary reactions in Human-GEM: %d (all shipped open at [-1000, 1000])'
             % sum(1 for r in model.reactions if r.boundary))

# 1. Medium

def parse_recon_exchange(rid):
    m = re.match(r'EX_(.+)_LPAREN_(\w)_RPAREN_$', rid)
    if m:
        return m.group(1), m.group(2)
    return rid.replace('EX_', '').rsplit('_', 1)[0], 'e'

medium_out, medium_missing = [], []
medium_bigg_to_mar = {}
for line in open(os.path.join(SRC_DATA, 'RPMI1640_medium.txt')):
    parts = line.strip().split('\t')
    if len(parts) < 3:
        continue
    rid, lb, ub = parts[0], float(parts[1]), float(parts[2])
    base, comp = parse_recon_exchange(rid)
    met_id, matched = resolve_met('%s_%s' % (base, comp))
    if met_id is None or met_id not in exchange_of_met:
        medium_missing.append((rid, base))
        continue
    mar = exchange_of_met[met_id]
    medium_bigg_to_mar[base] = mar
    medium_out.append((mar, lb, ub, rid, met_id))

with open(os.path.join(OUT, 'Human-GEM_RPMI1640_medium.txt'), 'w') as fp:
    for mar, lb, ub, rid, met_id in medium_out:
        fp.write('%s\t%s\t%s\n' % (mar, lb, ub))

notes.append('Medium: %d/%d RPMI-1640 exchanges mapped; unmapped: %s'
             % (len(medium_out), len(medium_out) + len(medium_missing),
                medium_missing or 'none'))

# 2. Essential metabolites

ess_met_out, ess_met_missing = [], []
for line in open(os.path.join(SRC_DATA, 'essential_metabolites_bigg.txt')):
    tok = line.strip()
    if not tok:
        continue
    met_id, _ = resolve_met(tok)
    if met_id is None or met_id not in {m.id for m in model.metabolites}:
        ess_met_missing.append(tok)
    else:
        ess_met_out.append((tok, met_id))

with open(os.path.join(OUT, 'Human-GEM_essential_metabolites.txt'), 'w') as fp:
    for _, met_id in ess_met_out:
        fp.write(met_id + '\n')

notes.append('Essential metabolites: %d/%d mapped; unmapped: %s'
             % (len(ess_met_out), len(ess_met_out) + len(ess_met_missing),
                ess_met_missing or 'none'))

# 3. Essential reactions

model_rxn_ids = {r.id for r in model.reactions}
ess_rxn_out, ess_rxn_missing, ess_rxn_ambiguous = [], [], []
for line in open(os.path.join(SRC_DATA, 'essential_reactions.txt')):
    tok = line.strip()
    if not tok:
        continue
    cands = resolve_rxn(tok, model_rxn_ids)
    if not cands:
        ess_rxn_missing.append(tok)
        continue
    if len(cands) > 1:
        ess_rxn_ambiguous.append((tok, cands))
    ess_rxn_out.extend((tok, c) for c in cands)

with open(os.path.join(OUT, 'Human-GEM_essential_reactions.txt'), 'w') as fp:
    seen = set()
    for _, mar in ess_rxn_out:
        if mar not in seen:
            seen.add(mar)
            fp.write(mar + '\n')

notes.append('Essential reactions: %d/%d BiGG ids mapped to %d Human-GEM reactions; '
             '%d ids were ambiguous (all matches kept)'
             % (len({t for t, _ in ess_rxn_out}),
                len({t for t, _ in ess_rxn_out}) + len(ess_rxn_missing),
                len({m for _, m in ess_rxn_out}), len(ess_rxn_ambiguous)))
notes.append('Essential reactions unmapped (%d): %s'
             % (len(ess_rxn_missing), ', '.join(ess_rxn_missing) or 'none'))

# 4. Metabolic tasks

task_rows = list(csv.DictReader(open(os.path.join(SRC_DATA, 'MetabolicTasks_bigg.csv'))))
o2_met = met_by_bigg['o2']['e']
o2_exchange = exchange_of_met[o2_met]

new_tasks, task_dropped = [], []
for row in task_rows:
    if row['Type'] == 'Metabolite':
        new_id, _ = resolve_met(row['ID'])
        if new_id is None:
            task_dropped.append((row['Task ID'], row['ID'], 'metabolite unmapped'))
            continue
    else:
        cands = resolve_rxn(row['ID'], model_rxn_ids)
        if not cands:
            task_dropped.append((row['Task ID'], row['ID'], 'reaction unmapped'))
            continue
        new_id = cands[0]

    medium_terms = []
    for term in row['Medium'].split(';'):
        term = term.strip()
        if not term:
            continue
        met_tok, rate = term[:-1].split('(')
        mapped, _ = resolve_met(met_tok.strip())
        if mapped is not None:
            medium_terms.append('%s(%s)' % (mapped, rate))

    new_tasks.append({
        'Task ID': row['Task ID'],
        'Type': row['Type'],
        'ID': new_id,
        'Medium': ';'.join(medium_terms),
        'Constraints': '%s(-1000.0#1000.0)' % o2_exchange,
        'Expected value': row['Expected value'],
        'Description': row['Description'],
    })

with open(os.path.join(OUT, 'Human-GEM_MetabolicTasks.csv'), 'w', newline='') as fp:
    w = csv.DictWriter(fp, fieldnames=['Task ID', 'Type', 'ID', 'Medium', 'Constraints',
                                       'Expected value', 'Description'])
    w.writeheader()
    for row in new_tasks:
        w.writerow(row)

notes.append('Curated tasks: %d/%d translated; dropped: %s'
             % (len(new_tasks), len(task_rows), task_dropped or 'none'))

# 5. Expression matrices, Entrez -> Ensembl

mapping_stats = {}
for tag in ('Control', 'CD'):
    df = pd.read_csv(os.path.join('data/input_data', '%s_entrez_tpm.csv.gz' % tag), index_col=0)
    df.index = df.index.map(str)
    rows, unmapped = {}, 0
    for entrez, values in df.iterrows():
        targets = ensg_by_entrez.get(entrez)
        if not targets:
            unmapped += 1
            continue
        for ensg in targets:
            # A gene reached by several Entrez ids keeps the largest TPM profile.
            if ensg in rows:
                rows[ensg] = rows[ensg].combine(values, max)
            else:
                rows[ensg] = values
    out = pd.DataFrame.from_dict(rows, orient='index')
    out.index.name = ''
    out.to_csv(os.path.join(OUT, '%s_ensg_tpm.csv' % tag))
    mapping_stats[tag] = (df.shape, out.shape, unmapped)

covered = set(pd.read_csv(os.path.join(OUT, 'Control_ensg_tpm.csv'), index_col=0).index)
notes.append('Expression: Control %s -> %s, CD %s -> %s (Entrez rows with no Human-GEM gene are dropped)'
             % (mapping_stats['Control'][0], mapping_stats['Control'][1],
                mapping_stats['CD'][0], mapping_stats['CD'][1]))
notes.append('Human-GEM gene coverage in the expression matrix: %d/%d (%.1f%%)'
             % (len(covered & set(GEM_GENES)), len(GEM_GENES),
                100.0 * len(covered & set(GEM_GENES)) / len(GEM_GENES)))

# Report

with open(os.path.join(OUT, 'id_mapping_report.md'), 'w') as fp:
    fp.write('# Recon 2M.2 -> Human-GEM v2 input translation\n\n')
    fp.write('Generated by `gem_reconstruction/human2/input_id_mapping.py`.\n\n')
    for n in notes:
        fp.write('- %s\n' % n)
    fp.write('\n## Ambiguous essential reactions (one BiGG id, several Human-GEM reactions)\n\n')
    for tok, cands in ess_rxn_ambiguous:
        fp.write('- `%s` -> %s\n' % (tok, ', '.join(cands)))
    fp.write('\n## Medium\n\n| Recon 2M.2 exchange | Human-GEM exchange | metabolite | lb | ub |\n')
    fp.write('|---|---|---|---|---|\n')
    for mar, lb, ub, rid, met_id in medium_out:
        fp.write('| %s | %s | %s | %s | %s |\n' % (rid, mar, met_id, lb, ub))

for n in notes:
    print(n)
