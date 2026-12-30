"""CD strata: k-means (k = 2) on the differential-reaction flux of the CD samples.

Each reaction is standardized over CD and control samples pooled. The cluster whose centroid
lies closer to the control mean is CD 1, the other CD 2. Writes
cd2_vs_cd1/CD_cluster_rxn_flux.csv.
"""
import os
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

CD_VS_CONTROL = 'data/recon2m2/cd_vs_control'
CD2_VS_CD1    = 'data/recon2m2/cd2_vs_cd1'

CONFIG = {
    'flux2':      os.path.join(CD_VS_CONTROL, 'flux2.csv'),
    'flux1':      os.path.join(CD_VS_CONTROL, 'flux1.csv'),
    'df_csv':     os.path.join(CD_VS_CONTROL, 'Differential_fluxes.csv'),
    'out_csv':    os.path.join(CD2_VS_CD1, 'CD_cluster_rxn_flux.csv'),
    'condition':  'CD',
    'label_control_like': 1,
    'label_other':        2,
}

def recluster(cfg):
    disease = cfg['condition']
    print(f"\n=== {disease} ===")

    flux2 = pd.read_csv(cfg['flux2'], index_col=0)
    flux1 = pd.read_csv(cfg['flux1'], index_col=0)
    df_rxns = pd.read_csv(cfg['df_csv'], index_col=0).index.tolist()

    common_df = [r for r in df_rxns if r in flux2.index and r in flux1.index]
    print(f"  DF reactions: {len(df_rxns)} total, {len(common_df)} in both flux matrices")

    mat2 = flux2.loc[common_df].fillna(0)
    mat1 = flux1.loc[common_df].fillna(0)

    mat_all = pd.concat([mat2, mat1], axis=1)
    scaler = StandardScaler()
    scaler.fit(mat_all.T)

    X = scaler.transform(mat2.T)
    control_mean_std = scaler.transform(mat1.T).mean(axis=0)

    km = KMeans(n_clusters=2, random_state=42, n_init=50)
    labels = km.fit_predict(X)

    c0_dist = np.linalg.norm(km.cluster_centers_[0] - control_mean_std)
    c1_dist = np.linalg.norm(km.cluster_centers_[1] - control_mean_std)
    control_like_raw = 0 if c0_dist < c1_dist else 1
    print(f"  Centroid dist to control — cluster0: {c0_dist:.3f}, cluster1: {c1_dist:.3f}")
    print(f"  Control-like cluster (raw): {control_like_raw}")

    label_map = {
        control_like_raw:         cfg['label_control_like'],
        1 - control_like_raw:     cfg['label_other'],
    }
    final_labels = [label_map[l] for l in labels]

    out = pd.DataFrame({
        'GSM_ID':    list(mat2.columns),
        'cluster':   final_labels,
        'condition': disease,
    })
    counts = out['cluster'].value_counts().to_dict()
    print(f"  Cluster counts: {counts}")
    out.to_csv(cfg['out_csv'], index=False)
    print(f"  Saved → {cfg['out_csv']}")
    return out

if __name__ == '__main__':
    recluster(CONFIG)
