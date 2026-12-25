"""Classification sensitivity: task-specific HC-vs-iRBD feature selection at n=34.
# Archived paths refer to the controlled study environment. Adapt locally before use.

Contrast with the adopted protocol (HC-vs-PD-contrast selection):
here the top-500 F-stat selection is computed DIRECTLY on the HC-vs-iRBD
contrast within each training fold. Two fold-stratification schemes:
(a) group-stratified (as adopted protocol), (b) group x source-stratified
(balances sequencing source between training and test portions).
74-sample frame (20 HC + 34 iRBD index + 20 PD), 5 repeats x 5-fold CV.
"""
import numpy as np, pandas as pd, warnings, copy, json
warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.neighbors import KNeighborsClassifier
from sklearn.svm import SVC
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score

RNG = 2026
meta = pd.read_csv('/mnt/user-uploads/metadata_combined_clean.csv').set_index('sample_id')
df = pd.read_csv('vst74_source_corrected.csv', index_col=0)
common = [c for c in df.columns if c in meta.index]
df = df[common]; g = meta.loc[common, 'group']
strat3 = g.values
strat_gs = (g.values + '|' + meta.loc[common, 'source_dataset'].astype(str).values)

def mods():
    return {
      'LR_EN': Pipeline([('sc',StandardScaler()),('m',LogisticRegression(penalty='elasticnet',solver='saga',l1_ratio=0.5,max_iter=5000,random_state=RNG))]),
      'LR_L2': Pipeline([('sc',StandardScaler()),('m',LogisticRegression(max_iter=5000))]),
      'LR_L1': Pipeline([('sc',StandardScaler()),('m',LogisticRegression(penalty='l1',solver='saga',max_iter=5000,random_state=RNG))]),
      'SVM_lin': Pipeline([('sc',StandardScaler()),('m',SVC(kernel='linear',probability=True,random_state=RNG))]),
      'SVM_rbf': Pipeline([('sc',StandardScaler()),('m',SVC(kernel='rbf',probability=True,random_state=RNG))]),
      'RF': RandomForestClassifier(n_estimators=500, random_state=RNG),
      'GB': GradientBoostingClassifier(random_state=RNG),
      'kNN': Pipeline([('sc',StandardScaler()),('m',KNeighborsClassifier(5))]),
    }

def run(strat, k=500, n_repeats=5):
    pos = 'RBD'
    oof = {n: {} for n in mods()}
    for rep in range(n_repeats):
        skf = StratifiedKFold(5, shuffle=True, random_state=RNG+rep)
        for tr, te in skf.split(np.zeros(len(strat)), strat):
            tr_s, te_s = g.index[tr], g.index[te]
            tr_t = [s for s in tr_s if g[s] in ('HC','RBD')]
            te_t = [s for s in te_s if g[s] in ('HC','RBD')]
            if not te_t: continue
            # task-specific selection: F-stat on HC vs iRBD within training fold
            Xtr_all = df.loc[:, tr_t].T.values
            ytr_all = (g[tr_t] == pos).astype(int).values
            mask = SelectKBest(f_classif, k=k).fit(StandardScaler().fit_transform(Xtr_all), ytr_all).get_support()
            Xtr = Xtr_all[:, mask]; ytr = ytr_all
            Xte = df.loc[:, te_t].T.values[:, mask]; yte = (g[te_t] == pos).astype(int).values
            for name, m in mods().items():
                m2 = copy.deepcopy(m); m2.fit(Xtr, ytr)
                oof[name][rep] = {**oof[name].get(rep, {}), **dict(zip(te_t, m2.predict_proba(Xte)[:,1]))}
    out = {}
    for name, reps in oof.items():
        aucs = [roc_auc_score([g[x]==pos for x in d], list(d.values())) for d in reps.values()]
        out[name] = round(float(np.mean(aucs)), 3)
    return out

res = {'task_specific_group_stratified': run(strat3),
       'task_specific_source_stratified': run(strat_gs)}
print(json.dumps(res, indent=1))
json.dump(res, open('classifier_taskspecific_n34.json','w'), indent=1)
