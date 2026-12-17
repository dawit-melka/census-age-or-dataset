"""E7: LOCO learning curve. For each held-out collection, train on a random subsample of n training donors
(n in 25,50,100,200,400,800,all; 20 repeats). Preprocessing refit per subsample; alpha fixed at the fold's
value from the main LOCO run (stated deviation: no inner CV per subsample, for compute)."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
T = sys.argv[1]; feats = sys.argv[2].split(","); REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 20
SIZES = [25, 50, 100, 200, 400, 800]
met = pd.read_csv(f"{ek.ROOT}/results/metrics/main__{T}.csv"); don = ek.load_donors(T); rows = []
for feat in feats:
    X, valid, mk = ek.build_features(T, don, feat); d = don[valid].reset_index(drop=True); X = X[valid]
    y = d.age.values.astype(float); col = d.collection_name.values
    alphas = json.loads(met[(met.feature == feat) & (met.regime == "R2")].alphas.iloc[0]); splits = ek.splits_loco(col)
    rng = np.random.default_rng(ek.SEED)
    for n in SIZES + ["all"]:
        for rep in range(REPS if n != "all" else 1):
            oof = np.full(len(y), np.nan)
            for (tr, te), a in zip(splits, alphas):
                sub = tr if (n == "all" or n >= len(tr)) else rng.choice(tr, n, replace=False)
                pre = mk().fit(X[sub]); oof[te] = ek._ridge_path(pre.transform(X[sub]), y[sub], pre.transform(X[te]), [a])[:, 0]
            wc = ek.within_collection(y, oof, col, min_n=10)
            rows.append(dict(tissue=T, feature=feat, n_train=n, rep=rep, mae=np.abs(oof - y).mean(),
                             wc_rho_all=ek.dersimonian_laird(wc.rho, wc.n)["rho"], wc_rho_big=ek.dersimonian_laird(wc[wc.n >= 40].rho, wc[wc.n >= 40].n)["rho"]))
        g = pd.DataFrame(rows); g = g[(g.feature == feat) & (g.n_train.astype(str) == str(n))]
        print(f"{T} {feat} n={n}: wcρ={g.wc_rho_all.mean():.3f}±{g.wc_rho_all.std():.3f} MAE={g.mae.mean():.2f}", flush=True)
out = f"{ek.ROOT}/results/metrics/learning_curve__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
