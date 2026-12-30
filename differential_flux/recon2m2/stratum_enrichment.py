#!/usr/bin/env python3
"""Re-runs only the differential reactions and pathway enrichment of stratum_comparison.py,
with its own functions."""
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import stratum_comparison as aa

logging.basicConfig(format='%(levelname)s: %(message)s', level=logging.INFO)

model = aa.load_generic_model()
cfg = aa.CONFIG
c1_path, c2_path = aa.load_cluster_flux(cfg)
c1_df, c2_df, diff_flux_df, all_df = aa.run_flux_comparison(c1_path, c2_path, cfg)
aa.run_enrichment(model, c1_df, c2_df, diff_flux_df, all_df, cfg['output_dir'])
