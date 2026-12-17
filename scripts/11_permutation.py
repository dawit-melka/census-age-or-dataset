"""Permutation null for E3 (pre-registered): shuffle age within collection (keeps dataset offsets), 200 perms,
alpha fixed per fold at the value selected in the real LOCO run. Preprocessing is label-free, so each fold's
transformed matrices are computed once and reused (exactly equivalent to refitting)."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
T = sys.argv[1]; feats = sys.argv[2].split(","); NPERM = int(sys.argv[3]) if len(sys.argv) > 3 else 200
met = pd.read_csv(f"{ek.ROOT}/results/metrics/main__{T}.csv")
don = ek.load_donors(T); rows = []
for feat in feats:
    X, valid, mk = ek.build_features(T, don, feat); d = don[valid].reset_index(drop=True)
    X = X[valid]; y = d.age.values.astype(float); col = d.collection_name.values
    alphas = json.loads(met[(met.feature == feat) & (met.regime == "R2")].alphas.iloc[0])
    splits = ek.splits_loco(col); cache = []
    for (tr, te), a in zip(splits, alphas):
        pre = mk().fit(X[tr]); cache.append((tr, te, pre.transform(X[tr]), pre.transform(X[te]), a))
    def wc_stat(yy):
        oof = np.full(len(yy), np.nan)
        for tr, te, Ztr, Zte, a in cache: oof[te] = ek._ridge_path(Ztr, yy[tr], Zte, [a])[:, 0]
        wc = ek.within_collection(yy, oof, col, min_n=10)
        return ek.dersimonian_laird(wc.rho, wc.n)["rho"], ek.dersimonian_laird(wc[wc.n >= 40].rho, wc[wc.n >= 40].n)["rho"]
    obs_all, obs_big = wc_stat(y)
    rng = np.random.default_rng(ek.SEED); null = []
    for p in range(NPERM):
        yp = y.copy()
        for c in np.unique(col):
            m = np.where(col == c)[0]; yp[m] = y[rng.permutation(m)]
        null.append(wc_stat(yp))
    null = np.array(null)
    r = dict(tissue=T, feature=feat, obs_wc_all=obs_all, obs_wc_big=obs_big, n_perm=NPERM,
             p_all=(1 + np.sum(null[:, 0] >= obs_all)) / (1 + NPERM), p_big=(1 + np.sum(null[:, 1] >= obs_big)) / (1 + NPERM),
             null_mean_all=null[:, 0].mean(), null_sd_all=null[:, 0].std(), null_q95_all=np.quantile(null[:, 0], 0.95))
    rows.append(r); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
out = f"{ek.ROOT}/results/metrics/permutation__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
