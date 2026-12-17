"""E5: within-collection probes (no dataset offsets possible). Collections with >=40 donors.
Donor-level 5-fold ridge (inner CV over donors), PCA-k in {10,20,50}; 5 repeats of fold assignment.
"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
from scipy import stats
from sklearn.model_selection import KFold
T = sys.argv[1]; feats = (sys.argv[2] if len(sys.argv) > 2 else "scvi,tf_sapiens,tf_exemplar,hvg,composition,qc").split(",")
don = ek.load_donors(T); big = don.collection_name.value_counts(); big = big[big >= 40].index.tolist()
rows = []
for feat in feats:
    for k in ([10, 20, 50] if feat in ("scvi", "tf_sapiens", "tf_exemplar", "hvg") else [None]):
        X, valid, mk = ek.build_features(T, don, feat, k=(k or 0))
        for c in big:
            idx = np.where((don.collection_name.values == c) & valid)[0]; Xc, yc = X[idx], don.age.values[idx].astype(float)
            for rep in range(5):
                oof = np.full(len(idx), np.nan)
                for tr, te in KFold(5, shuffle=True, random_state=ek.SEED + rep).split(Xc):
                    oof[te] = ek.fit_predict_ridge(Xc, yc, np.arange(len(yc)), tr, te, mk)
                rows.append(dict(tissue=T, feature=feat, k=k, collection=c, n=len(idx), rep=rep, rho=stats.spearmanr(yc, oof)[0],
                                 r=stats.pearsonr(yc, oof)[0], mae=np.abs(oof - yc).mean(), mae_null=np.abs(yc - yc.mean()).mean()))
            g = pd.DataFrame(rows); g = g[(g.feature == feat) & (g.collection == c) & (g.k.fillna(0).astype(int) == (k or 0))]
            print(f"{T} {feat} k={k} {c[:45]} n={len(idx)} rho={g.rho.mean():.3f}±{g.rho.std():.3f} MAE={g.mae.mean():.2f} (null {g.mae_null.mean():.2f})", flush=True)
os.makedirs(f"{ek.ROOT}/results/metrics", exist_ok=True)
out = f"{ek.ROOT}/results/metrics/within_collection__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
