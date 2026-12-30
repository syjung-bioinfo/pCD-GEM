# Silverman critical-bandwidth test for unimodality of the CD samples on the differential
# reactions: along PC1-3 and along the CD 1-CD 2 centroid axis (1,000 bootstraps).
import numpy as np, pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
rng=np.random.default_rng(1)
B="data/recon2m2/"
ctrl=pd.read_csv(B+"cd_vs_control/flux1.csv",index_col=0)
cd  =pd.read_csv(B+"cd_vs_control/flux2.csv",index_col=0)
rep =pd.read_csv(B+"cd_vs_control/Differential_fluxes.csv",index_col=0)
truth=pd.read_csv(B+"cd2_vs_cd1/CD_cluster_rxn_flux.csv").set_index('GSM_ID')['cluster']
rx=[r for r in rep.index if r in ctrl.index and r in cd.index]
C=ctrl.loc[rx].fillna(0.0).T; D=cd.loc[rx].fillna(0.0).T
sc=StandardScaler().fit(pd.concat([D,C],axis=0)); Ds=sc.transform(D); t=truth[D.index].values

def nmodes(x,h,grid=512):
    g=np.linspace(x.min()-3*h,x.max()+3*h,grid)
    d=np.exp(-0.5*((g[:,None]-x[None,:])/h)**2).sum(1)
    dd=np.diff(d)
    return int(np.sum((dd[:-1]>0)&(dd[1:]<=0)))

def hcrit(x,lo=1e-4,hi=None,tol=1e-6):
    s=x.std(ddof=1); hi=hi or 5*s
    while nmodes(x,hi)>1: hi*=2
    while hi-lo>tol*s:
        m=(lo+hi)/2
        if nmodes(x,m)>1: lo=m
        else: hi=m
    return hi

def silverman(x,name,NB=1000):
    x=np.asarray(x,float); n=len(x); s=x.std(ddof=1); h=hcrit(x)
    cnt=0
    for _ in range(NB):
        idx=rng.integers(0,n,n); eps=rng.normal(0,1,n)
        y=x.mean()+(x[idx]+h*eps-x.mean())/np.sqrt(1+h*h/(s*s))
        if nmodes(y,h)>1: cnt+=1
    p=(1+cnt)/(NB+1)
    print(f"  {name:26s} h_crit={h:.4f} ({h/s:.3f} SD)  p={p:.4f}  {'REJECT unimodality' if p<0.05 else 'unimodal not rejected'}",flush=True)

pcs=PCA(n_components=3,random_state=0).fit(Ds); P=pcs.transform(Ds)
# PC signs are arbitrary and scikit-learn changed its convention in 1.5. The bootstrap draws
# are not sign-symmetric, so fix the sign (largest-|score| sample positive) to keep p stable.
P=P*np.sign(P[np.abs(P).argmax(0),range(P.shape[1])])
print("Silverman critical-bandwidth test for unimodality (H0 = one mode)",flush=True)
print("\nUnsupervised axes (cluster labels not used):",flush=True)
for i in range(3): silverman(P[:,i],f"PC{i+1}")
c1=Ds[t==1].mean(0); c2=Ds[t==2].mean(0); ax=(c2-c1)/np.linalg.norm(c2-c1)
print("\nSupervised axis (biased toward bimodality by construction):",flush=True)
silverman(Ds@ax,"CD1-CD2 centroid axis")
