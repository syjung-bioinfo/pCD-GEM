import json
import tempfile
import argparse
import logging
import os
import pandas as pd
import numpy as np
import umap
import joblib

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from cobra.io import read_sbml_model, write_sbml_model

def argument_parser(version=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('-o', '--output_dir', required=True, help="Output directory")
    parser.add_argument('-c1', '--input_omics_file1', required=True,
                        help="Input omics file for condition 1")
    parser.add_argument('-c2', '--input_omics_file2', required=True,
                        help="Input omics file for condition 2")
    return parser

def update_cobra_model(cobra_model):
    temp = tempfile.NamedTemporaryFile(prefix='temp_cobra_', suffix='.xml', dir='./', delete=True)
    temp_outfile = temp.name
    temp.close()

    write_sbml_model(cobra_model, temp_outfile)
    cobra_model = read_sbml_model(temp_outfile)
    os.remove(temp_outfile)
    return cobra_model

def find_outliers_iqr(df):
    Q1 = df.quantile(0.25)
    Q3 = df.quantile(0.75)
    IQR = Q3 - Q1
    outlier_mask = (df < (Q1 - 1.5 * IQR)) | (df > (Q3 + 1.5 * IQR))
    return df.index[outlier_mask.any(axis=1)].tolist()
def run_umap(cobra_model, output_dir, output_viz_dir, flux_comparison_file,
             mode='all', random_state=42):
    """Run UMAP dimensionality reduction.

    Parameters
    ----------
    cobra_model          : COBRApy Model (kept for API compatibility)
    output_dir           : directory containing flux1.csv / flux2.csv
    output_viz_dir       : output directory for UMAP results
    flux_comparison_file : CSV of reactions to include
    mode                 : 'all' or 'df'
    random_state         : RNG seed

    Returns
    -------
    target_reactions : list of reaction IDs used
    """
    label_str = 'All Flux' if mode == 'all' else 'DF reactions only'
    logging.info(f'\n[UMAP-{mode}] {label_str}')

    # Reactions common to flux1 and flux2
    df1_full = pd.read_csv(f'{output_dir}/flux1.csv', index_col=0)
    df2_full = pd.read_csv(f'{output_dir}/flux2.csv', index_col=0)
    common_all = list(df1_full.index.intersection(df2_full.index))
    logging.info(f'  Common reactions (flux1 ∩ flux2): {len(common_all)}')

    if mode == 'df':
        ref_df = pd.read_csv(flux_comparison_file, index_col=0)
        target_reactions = [r for r in common_all if r in ref_df.index]
        logging.info(f'  Target reactions after DF filter: {len(target_reactions)}')
    else:
        target_reactions = common_all
        logging.info(f'  Target reactions (all): {len(target_reactions)}')

    df1 = df1_full.reindex(target_reactions).dropna(how='all')
    df2 = df2_full.reindex(target_reactions).dropna(how='all')
    common_rxns = df1.index.intersection(df2.index)
    df1 = df1.loc[common_rxns]
    df2 = df2.loc[common_rxns]

    c_cols = list(df1.columns)
    t_cols = list(df2.columns)
    merged = pd.concat([df1.T, df2.T], axis=0).fillna(0)

    rv     = merged.var(axis=0)
    merged = merged.loc[:, rv > 0]
    logging.info(f'  Samples: {len(c_cols)} Control + {len(t_cols)} Test  |  '
                 f'Reactions after zero-var filter: {merged.shape[1]}')

    conditions = np.array(['Control'] * len(c_cols) + ['Test'] * len(t_cols))

    os.makedirs(output_viz_dir, exist_ok=True)

    scaler    = StandardScaler()
    X_scaled  = scaler.fit_transform(merged.values)

    n_pcs     = min(30, merged.shape[0] - 1, merged.shape[1])
    pca_model = PCA(n_components=n_pcs, random_state=random_state)
    pca_scores = pca_model.fit_transform(X_scaled)

    reducer   = umap.UMAP(n_neighbors=50, min_dist=0.1, metric='cosine', n_components=2, random_state=random_state)
    embedding = reducer.fit_transform(pca_scores)

    out_df = pd.DataFrame(embedding, index=merged.index, columns=['UMAP1', 'UMAP2'])
    out_df['condition'] = conditions
    out_df.to_csv(os.path.join(output_viz_dir, f'UMAP_{mode}_raw_data.csv'))

    pca2d_df = pd.DataFrame(pca_scores[:, :2], index=merged.index, columns=['PC1', 'PC2'])
    pca2d_df['condition'] = conditions
    pca2d_df.to_csv(os.path.join(output_viz_dir, f'PCA_{mode}_raw_data.csv'))

    # Features x samples matrix, kept with the embedding
    merged.T.to_csv(os.path.join(output_viz_dir, 'merged_flux.csv'))

    params = {
        'n_pcs': int(n_pcs),
        'best_nn': 50,
        'best_dist': 0.1,
        'metric': 'cosine',
        'features': merged.columns.tolist(),
        'samples': merged.index.tolist(),
        'pca_explained_variance_ratio': pca_model.explained_variance_ratio_.tolist()
    }
    params_json = os.path.join(output_viz_dir, f'umap_{mode}_params.json')
    with open(params_json, 'w') as fp:
        json.dump(params, fp, indent=2)

    # Fitted scaler, PCA and UMAP models
    joblib.dump(scaler,    os.path.join(output_viz_dir, f'umap_{mode}_scaler.pkl'))
    joblib.dump(pca_model, os.path.join(output_viz_dir, f'umap_{mode}_pca.pkl'))
    joblib.dump(reducer,   os.path.join(output_viz_dir, f'umap_{mode}_model.pkl'))

    logging.info(f'  Saved: UMAP_{mode}_raw_data.csv | PCA_{mode}_raw_data.csv | umap_{mode}_params.json | scaler/pca/umap pkl')
    return target_reactions