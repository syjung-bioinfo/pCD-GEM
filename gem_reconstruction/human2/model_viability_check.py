"""Build models from the ftINIT reaction lists and keep those that grow.

A model is viable when it grows with uptake of the medium components unbounded. Growth
under the medium's own uptake bounds is recorded in column biomass.

  python gem_reconstruction/human2/model_viability_check.py --condition Control [--shard 0 --nshards 4]

Writes the functional_*.xml models that the flux stage of human2_pipeline.py reads.
"""

import argparse
import copy
import glob
import os
import sys

import pandas as pd
from cobra.io import write_sbml_model
from cobra.manipulation import delete

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from human2_pipeline import (BIOMASS, PEDIATRIC, RESULTS, RESULTS_ROOT,  # noqa: E402
                             load_medium_model)

VIABILITY_TOL = 1e-6

# The ftINIT reaction lists do not depend on the medium; the models built from them do, so
# they are written under the arm.
FTINIT = os.path.join(PEDIATRIC, 'ftinit')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--condition', required=True)
    parser.add_argument('--shard', type=int, default=0)
    parser.add_argument('--nshards', type=int, default=1)
    parser.add_argument('--cohort', help="another cohort's folder under results/, whose "
                        "reaction lists are read and whose models and checks are written there")
    args = parser.parse_args()
    ftinit_dir = os.path.join(RESULTS_ROOT, args.cohort) if args.cohort else FTINIT
    results = ftinit_dir if args.cohort else RESULTS

    out_root = os.path.join(results, 'models_%s' % args.condition)
    if not os.path.isdir(out_root):
        os.makedirs(out_root)

    listings = sorted(glob.glob(os.path.join(ftinit_dir, 'reactions_%s' % args.condition, '*.txt')))
    listings = [p for i, p in enumerate(listings) if i % args.nshards == args.shard]

    generic = load_medium_model()
    boundary = set(r.id for r in generic.reactions if r.boundary)
    known = set(r.id for r in generic.reactions)

    rows = []
    for path in listings:
        sample = os.path.basename(path).rsplit('.txt', 1)[0]
        out_file = os.path.join(out_root, 'functional_%s.xml' % sample)
        kept = set(l.strip() for l in open(path) if l.strip())

        # Every boundary reaction is retained, as tINIT's own extraction does; the medium
        # decides which of them can carry uptake.
        keep = (kept & known) | boundary
        model = copy.deepcopy(generic)
        model.remove_reactions([r for r in model.reactions if r.id not in keep])
        delete.prune_unused_metabolites(model)

        model.change_objective(BIOMASS)
        biomass = model.optimize().f or 0.0
        # Viability is growth on the medium's components with uptake unbounded, as the
        # essential task GR states it; the uptake bounds matter for the flux fit, not here.
        uptakes = [r for r in model.reactions if r.boundary and r.lower_bound < 0]
        bounds = [r.lower_bound for r in uptakes]
        for r in uptakes:
            r.lower_bound = -1000
        unbounded = model.optimize().f or 0.0
        for r, lb in zip(uptakes, bounds):
            r.lower_bound = lb
        viable = unbounded > VIABILITY_TOL
        if viable and not os.path.isfile(out_file):
            write_sbml_model(model, out_file, use_fbc_package=False)

        rows.append({'sample': sample, 'condition': args.condition,
                     'ftinit_reactions': len(kept),
                     'model_reactions': len(model.reactions),
                     'biomass': biomass, 'biomass_unbounded_uptake': unbounded,
                     'viable': viable})
        print('%s\tftinit %d\tmodel %d\tbiomass %.4f (unbounded %.4f)\t%s' % (
            sample, len(kept), len(model.reactions), biomass, unbounded,
            'OK' if viable else 'NOT VIABLE'))
        sys.stdout.flush()

    pd.DataFrame(rows).to_csv(
        os.path.join(results, 'build_check_%s_%d.csv' % (args.condition, args.shard)), index=False)

if __name__ == '__main__':
    main()
