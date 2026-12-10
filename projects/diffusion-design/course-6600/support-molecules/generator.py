"""Technique 3 (generative): classifier-guided diffusion in a fingerprint latent space.
Honest scope: it generates fingerprint-space candidates, NOT molecules. Evaluation asks one question:
does guidance steer samples toward HELD-OUT actives that the generator never saw?
Run: python generator.py   (needs results/labeled_dataset.csv from run_pipeline.py; numpy/sklearn/rdkit only)"""
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')
import numpy as np, pandas as pd, json, warnings; warnings.filterwarnings('ignore')
from rdkit import Chem
from rdkit.Chem import AllChem
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPRegressor
from sklearn.model_selection import RepeatedStratifiedKFold
SEED=42; T=40; K=8; NGEN=150; SCALES=[0.0,1.0,2.0,4.0]
betas=np.linspace(1e-3,0.15,T); alphas=1-betas; abar=np.cumprod(alphas)
df=pd.read_csv('results/labeled_dataset.csv')
X=np.array([list(AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(s),2,2048)) for s in df.smiles],dtype=float); y=df.label.values
def tani(A,B):  # A (n,d) bool, B (m,d) bool -> (n,m)
    A=A.astype(float);B=B.astype(float); inter=A@B.T; return inter/(A.sum(1)[:,None]+B.sum(1)[None,:]-inter+1e-9)
def run_fold(tr,te,seed):
    rng=np.random.default_rng(seed)
    pca=PCA(K,random_state=seed).fit(X[tr]); Z=pca.transform(X[tr]); sd=Z.std(0)+1e-9; Z=Z/sd
    Za=Z[y[tr]==1]
    # denoiser: eps-prediction MLP trained on noised actives
    reps=300; z0=np.repeat(Za,reps,0); t=rng.integers(0,T,len(z0)); eps=rng.normal(size=z0.shape)
    zt=np.sqrt(abar[t])[:,None]*z0+np.sqrt(1-abar[t])[:,None]*eps
    net=MLPRegressor(hidden_layer_sizes=(64,64),max_iter=300,random_state=seed,early_stopping=True).fit(np.c_[zt,t/T],eps)
    guide=LogisticRegression(C=1.0,max_iter=500).fit(Z,y[tr]); w=guide.coef_[0]  # d log-odds/dz = w
    kbits=int(X[tr][y[tr]==1].sum(1).mean())
    out={}
    for s in SCALES:
        z=rng.normal(size=(NGEN,K))
        for i in range(T-1,-1,-1):
            e=net.predict(np.c_[z,np.full(NGEN,i/T)])
            e=e-s*np.sqrt(1-abar[i])*w[None,:]            # classifier guidance
            z=(z-betas[i]/np.sqrt(1-abar[i])*e)/np.sqrt(alphas[i])
            if i>0: z=z+np.sqrt(betas[i])*rng.normal(size=z.shape)
        dec=pca.inverse_transform(z*sd); B=np.zeros_like(dec,dtype=bool)
        idx=np.argsort(-dec,1)[:,:kbits]; np.put_along_axis(B,idx,True,1); out[s]=B
    rb=np.zeros((NGEN,2048),bool)
    for r in rb: r[rng.choice(2048,kbits,replace=False)]=True
    out['random_bits']=rb
    A_te=X[te][y[te]==1].astype(bool); A_tr=X[tr][y[tr]==1].astype(bool)
    res={k:{'sim_to_heldout_actives':float(tani(B,A_te).max(1).mean()),'novelty_max_sim_to_train_actives':float(tani(B,A_tr).max(1).mean()),
            'guide_score':float(guide.predict_proba(pca.transform(B.astype(float))/sd)[:,1].mean())} for k,B in out.items()}
    res['copy_a_train_active']={'sim_to_heldout_actives':float(tani(A_tr,A_te).max(1).mean())}
    return res
cv=RepeatedStratifiedKFold(n_splits=5,n_repeats=3,random_state=SEED); allr=[]
for n,(tr,te) in enumerate(cv.split(X,y)): allr.append(run_fold(tr,te,SEED+n))
keys=list(allr[0].keys()); rows=[]
for k in keys:
    v=np.array([r[k]['sim_to_heldout_actives'] for r in allr])
    nv=[r[k].get('novelty_max_sim_to_train_actives') for r in allr]
    rows.append({'generator':str(k),'sim_to_heldout_actives_mean':v.mean(),'lo95':np.percentile(v,2.5),'hi95':np.percentile(v,97.5),
                 'novelty_sim_to_train_actives':(np.mean(nv) if nv[0] is not None else np.nan)})
R=pd.DataFrame(rows); R.to_csv('results/generator_eval.csv',index=False); print(R.round(3).to_string(index=False))
# paired: guided vs unguided across the 15 folds
d=np.array([r[4.0]['sim_to_heldout_actives']-r[0.0]['sim_to_heldout_actives'] for r in allr]); print('guided(4)-unguided paired diff: mean %.3f, folds improved %d/15'%(d.mean(),(d>0).sum()))
