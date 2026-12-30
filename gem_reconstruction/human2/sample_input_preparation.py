"""Per-sample ftINIT inputs for the pediatric cohort (GSE117993), metabolic genes only.

Built from data/human2/data/{Control,CD}_ensg_tpm.csv, one file per sample.

  python gem_reconstruction/human2/sample_input_preparation.py pediatric_GSE117993/<folder>

Writes data/human2/results/<folder>/{condition1 (Control), condition2 (CD)}/
{metabolic_gene_expression.csv, splited_omics_data/}.
"""

import os
import sys

from human2_pipeline import DATA, RESULTS_ROOT, load_medium_model, omics_data_manipulation

CONDITIONS = {'Control': 'condition1', 'CD': 'condition2'}


def main():
    out_root = os.path.join(RESULTS_ROOT, sys.argv[1])
    model = load_medium_model()
    genes = None
    for cond, cond_dir in CONDITIONS.items():
        expr, coverage = omics_data_manipulation.omics_preprocessing(
            model, os.path.join(DATA, '%s_ensg_tpm.csv' % cond), False)
        # Sorted so both conditions share one gene order; ftinit_reconstruction.m checks it.
        expr = expr.sort_index()
        if genes is None:
            genes = expr.index
        elif not expr.index.equals(genes):
            raise ValueError('metabolic gene sets differ between conditions')
        out = os.path.join(out_root, cond_dir)
        if not os.path.isdir(out):
            os.makedirs(out)
        expr.to_csv(os.path.join(out, 'metabolic_gene_expression.csv'))
        omics_data_manipulation.split_expression_data_by_column(
            os.path.join(out, 'metabolic_gene_expression.csv'),
            os.path.join(out, 'splited_omics_data/'))
        print('%s: %d samples, %d metabolic genes, coverage %.3f'
              % (cond, expr.shape[1], expr.shape[0], coverage))


if __name__ == '__main__':
    main()
