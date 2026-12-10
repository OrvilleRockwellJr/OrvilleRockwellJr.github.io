"""Harder test: group-aware CV. Molecules sharing a Bemis-Murcko scaffold (same chemical series) never split across train/test,
so this asks about NEW chemical series, not near-copies of training molecules. Run: python scaffold_eval.py"""
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')
import numpy as np, pandas as pd, json
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
SEED=42; df=pd.read_csv('results/labeled_dataset.csv'); y=df.label.values
ms=[Chem.MolFromSmiles(s) for s in df.smiles]
scaf=[MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in ms]; g=pd.factorize(pd.Series(scaf))[0]
print('molecules',len(df),'distinct scaffolds',len(set(g)),'largest scaffold group',np.bincount(g).max())
fps=[AllChem.GetMorganFingerprintAsBitVect(m,2,2048) for m in ms]; X=np.array([list(f) for f in fps])
from rdkit import DataStructs
rows=[]
for rep in range(10):
    cv=StratifiedGroupKFold(5,shuffle=True,random_state=SEED+rep)
    for tr,te in cv.split(X,y,g):
        if len(set(y[te]))<2: continue
        rf=RandomForestClassifier(300,random_state=SEED).fit(X[tr],y[tr]).predict_proba(X[te])[:,1]
        act=[fps[i] for i in tr if y[i]==1]
        bs=np.array([max(DataStructs.BulkTanimotoSimilarity(fps[i],act)) for i in te])
        rows.append((roc_auc_score(y[te],rf),roc_auc_score(y[te],bs)))
a=np.array(rows); out={'random_forest':[a[:,0].mean(),*np.percentile(a[:,0],[2.5,97.5])],'similarity_baseline':[a[:,1].mean(),*np.percentile(a[:,1],[2.5,97.5])],'n_folds':len(a)}
json.dump(out,open('results/scaffold_cv.json','w'),indent=1)
for k in ('random_forest','similarity_baseline'): print(k,'AUC %.3f (95%% range %.3f-%.3f)'%tuple(out[k]))
