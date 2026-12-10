"""PTPsigma (PTPRS) two-technique pipeline. Technique 1: random-forest activity classifier on Morgan fingerprints (ML).
Technique 2: ranking/shortlist step that consumes the classifier's scores file (handoff = results/scores.csv).
Run: python run_pipeline.py   (seed fixed; data in data/ptprs_raw.json from ChEMBL target CHEMBL2396508)"""
from rdkit import RDLogger; RDLogger.DisableLog('rdApp.*')
import json, numpy as np, pandas as pd, os
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
SEED=42; rng=np.random.default_rng(SEED); os.makedirs('results',exist_ok=True)
acts=json.load(open('data/ptprs_raw.json')); rows={}
for a in acts:
    if not a['canonical_smiles'] or a['standard_value'] is None: continue
    t,v,r=a['standard_type'],a['standard_value'],a['standard_relation']
    if t=='IC50' and a['standard_units']=='nM': lab=1 if (r=='=' and v<=10000) else 0
    elif t=='Inhibition': lab=1 if v>=50 else 0
    else: continue
    rows.setdefault(a['molecule_chembl_id'],[]).append((lab,a['canonical_smiles'],t,v))
data=[(m,max(x[0] for x in v),v[0][1],v[0][2],v[0][3]) for m,v in rows.items()]
df=pd.DataFrame(data,columns=['id','label','smiles','type','value']); df.to_csv('results/labeled_dataset.csv',index=False)
def fp(s):
    m=Chem.MolFromSmiles(s); return AllChem.GetMorganFingerprintAsBitVect(m,2,2048)
fps=[fp(s) for s in df.smiles]; X=np.array([list(f) for f in fps]); y=df.label.values
print(f'LABELS: {len(df)} molecules, {y.sum()} active, {(1-y).sum()} inactive')
def baseline_scores(tr,te):  # no learning: max Tanimoto similarity to training actives
    act=[fps[i] for i in tr if y[i]==1]
    return np.array([max(DataStructs.BulkTanimotoSimilarity(fps[i],act)) for i in te])
def rf(tr,te):
    m=RandomForestClassifier(n_estimators=300,random_state=SEED).fit(X[tr],y[tr]); return m.predict_proba(X[te])[:,1]
cv=RepeatedStratifiedKFold(n_splits=5,n_repeats=10,random_state=SEED); res={'baseline':[],'rf':[]}
for tr,te in cv.split(X,y):
    res['baseline'].append(roc_auc_score(y[te],baseline_scores(tr,te))); res['rf'].append(roc_auc_score(y[te],rf(tr,te)))
summ={k:(np.mean(v),*np.percentile(v,[2.5,97.5])) for k,v in res.items()}
for k,(m,lo,hi) in summ.items(): print(f'{k}: AUC {m:.3f} (95% range across 50 folds {lo:.3f}-{hi:.3f})')
json.dump({k:list(v) for k,v in summ.items()},open('results/cv_summary.json','w'))
# leave-one-out scores = the handoff file (technique 1 -> technique 2)
loo=np.zeros(len(df)); base=np.zeros(len(df))
for i in range(len(df)):
    tr=[j for j in range(len(df)) if j!=i]; loo[i]=rf(tr,[i])[0]; base[i]=baseline_scores(tr,[i])[0]
df['rf_score']=loo; df['baseline_sim']=base; df[['id','smiles','label','rf_score','baseline_sim']].to_csv('results/scores.csv',index=False)
print('LOO AUC rf',round(roc_auc_score(y,loo),3),'baseline',round(roc_auc_score(y,base),3))
# technique 2: ranking + top-N shortlist reads ONLY results/scores.csv
s=pd.read_csv('results/scores.csv').sort_values('rf_score',ascending=False).reset_index(drop=True); s['rank']=s.index+1
s.head(10).to_csv('results/shortlist_top10.csv',index=False); s.to_csv('results/ranked_all.csv',index=False)
print('top10 precision (active fraction):',s.head(10).label.mean())
# five cases
ood='CC(=O)Oc1ccccc1C(=O)O'  # aspirin: not a phosphatase inhibitor chemotype
ood_score=RandomForestClassifier(n_estimators=300,random_state=SEED).fit(X,y).predict_proba(np.array([list(fp(ood))]))[0,1]
# cases are chosen from MEASURED values, never from model scores (expectations written before looking at scores)
m=df.merge(s[['id','rank']],on='id')
ic=m[(m.type=='IC50')&(m.label==1)].sort_values('value'); c1=ic.iloc[0]
c2=m[(m.type=='Inhibition')&(m.label==0)].sort_values('value').iloc[0]
c3=m[m.type=='Inhibition'].iloc[(m[m.type=='Inhibition'].value-50).abs().argsort()[:1]].iloc[0]
sims=sorted([(DataStructs.TanimotoSimilarity(fp(c1.smiles),fp(x)),x) for x in m.smiles if x!=c1.smiles],reverse=True)
opp=[t for t in sims if m[m.smiles==t[1]].iloc[0].label==0]
an=opp[0] if opp else sims[0]; c4=m[m.smiles==an[1]].iloc[0]
cases=[('1 most potent known active (IC50 %s nM)'%c1.value,1,c1.rf_score,c1['rank']),
('2 weakest known inactive (%.0f%% inhibition)'%c2.value,0,c2.rf_score,c2['rank']),
('3 borderline (%.0f%% inhibition)'%c3.value,int(c3.label),c3.rf_score,c3['rank']),
('4 nearest inactive analog of case 1 (Tanimoto %.2f)'%an[0],int(c4.label),c4.rf_score,c4['rank']),
('5 out-of-distribution (aspirin)',np.nan,ood_score,np.nan)]
pd.DataFrame(cases,columns=['case','true_label','rf_score','rank_of_%d'%len(s)]).to_csv('results/five_cases.csv',index=False)
print(pd.DataFrame(cases,columns=['case','true_label','rf_score','rank']).to_string())
