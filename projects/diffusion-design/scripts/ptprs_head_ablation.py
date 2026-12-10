# Final-project ablation: can a learned PTPσ head beat the nearest-neighbour rule under leave-one-series-out? Run from this folder: python scripts/ptprs_head_ablation.py
import json,numpy as np,warnings; warnings.filterwarnings("ignore")
from rdkit import Chem, DataStructs, RDLogger; from rdkit.Chem import rdFingerprintGenerator as G; from rdkit.ML.Cluster import Butina
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
RDLogger.DisableLog('rdApp.*')
P=json.load(open("models/ptprs_ref.json")); ss=P["smiles"]; y=np.array(P["y"]); n=len(ss)
gen=G.GetMorganGenerator(radius=2,fpSize=1024); ms=[Chem.MolFromSmiles(s) for s in ss]
fps=[gen.GetFingerprint(m) for m in ms]; X=np.array([list(f) for f in fps],float)
S=np.array([DataStructs.BulkTanimotoSimilarity(f,fps) for f in fps])
d=[1-S[i,j] for i in range(1,n) for j in range(i)]
cl=Butina.ClusterData(d,n,0.6,isDistData=True); g=np.zeros(n,int)
for ci,c in enumerate(cl):
    for m in c: g[m]=ci
print(n,"mols",y.sum(),"active",len(cl),"series")
def nn(tr,te):
    a=[i for i in tr if y[i]==1]; b=[i for i in tr if y[i]==0]
    return np.array([S[i,a].max()-S[i,b].max() for i in te])
def lr(C):
    def f(tr,te):
        m=LogisticRegression(C=C,max_iter=2000,class_weight="balanced").fit(X[tr],y[tr]); return m.decision_function(X[te])
    return f
def rf(tr,te):
    m=RandomForestClassifier(300,random_state=0,class_weight="balanced",min_samples_leaf=1).fit(X[tr],y[tr]); return m.predict_proba(X[te])[:,1]
def blend(tr,te):
    from scipy.stats import rankdata
    a=nn(tr,te); b=lr(0.1)(tr,te); r=lambda v:rankdata(v)/len(v)
    return r(a)+r(b)
rng=np.random.default_rng(0); out={}; import json as _j
for name,fn in [("nearest-neighbour rule (current Studio)",nn),("logistic C=0.03",lr(0.03)),("logistic C=0.1",lr(0.1)),("logistic C=1",lr(1.0)),("random forest",rf)]:
    pred=np.zeros(n)
    for c in set(g):
        te=[i for i in range(n) if g[i]==c]; tr=[i for i in range(n) if g[i]!=c]; pred[te]=fn(tr,te)
    auc=roc_auc_score(y,pred); bs=[]
    for _ in range(2000):
        ix=rng.integers(0,n,n)
        if y[ix].min()==y[ix].max(): continue
        bs.append(roc_auc_score(y[ix],pred[ix]))
    out[name]=(auc,*np.percentile(bs,[2.5,97.5])); print("%-42s AUC %.3f (%.2f-%.2f)"%(name,*out[name]))
print("--- extras")
from scipy.stats import rankdata
def run(name,fn):
    pred=np.zeros(n)
    for c in set(g):
        te=[i for i in range(n) if g[i]==c]; tr=[i for i in range(n) if g[i]!=c]; pred[te]=fn(tr,te)
    bs=[]
    for _ in range(2000):
        ix=rng.integers(0,n,n)
        if y[ix].min()==y[ix].max(): continue
        bs.append(roc_auc_score(y[ix],pred[ix]))
    print("%-30s AUC %.3f (%.2f-%.2f)"%(name,roc_auc_score(y,pred),*np.percentile(bs,[2.5,97.5])))
def knn(k):
    def f(tr,te):
        a=[i for i in tr if y[i]==1]; b=[i for i in tr if y[i]==0]
        return np.array([np.sort(S[i,a])[-k:].mean()-np.sort(S[i,b])[-k:].mean() for i in te])
    return f
for k in (1,2,3): run("knn k=%d"%k,knn(k))
def bl(tr,te):
    r=lambda v:rankdata(v)/len(v); return r(nn(tr,te))+r(rf(tr,te))
run("rank blend NN+RF",bl)

