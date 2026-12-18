"""E7 sensitivity: LOCO learning curve with the ridge penalty re-tuned inside every subsample
(inner GroupKFold over the subsample's training collections, as in the main analysis). n is capped at the
fold's available training donors; rows record the realised training size. 10 repeats."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
T = sys.argv[1]; feats = sys.argv[2].split(","); REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 10
SIZES = [25, 50, 100, 200, 400]
don = ek.load_donors(T); rows = []
for feat in feats:
    X, valid, mk = ek.build_features(T, don, feat); d = don[valid].reset_index(drop=True); X = X[valid]
    y = d.age.values.astype(float); col = d.collection_name.values; splits = ek.splits_loco(col)
    rng = np.random.default_rng(ek.SEED)
    for n in SIZES:
        for rep in range(REPS):
            oof = np.full(len(y), np.nan); capped = 0
            for tr, te in splits:
                if n >= len(tr): sub = tr; capped += 1
                else: sub = rng.choice(tr, n, replace=False)
                oof[te] = ek.fit_predict_ridge(X, y, col, sub, te, mk)
            wc = ek.within_collection(y, oof, col, min_n=10)
            rows.append(dict(tissue=T, feature=feat, n_train=n, rep=rep, folds_capped=capped, mae=np.abs(oof - y).mean(),
                             wc_rho_all=ek.dersimonian_laird(wc.rho, wc.n)["rho"]))
        g = pd.DataFrame(rows); g = g[(g.feature == feat) & (g.n_train == n)]
        print(f"{T} {feat} n={n}: wcρ={g.wc_rho_all.mean():.3f}±{g.wc_rho_all.std():.3f} capped={g.folds_capped.iloc[0]}/{len(splits)}", flush=True)
out = f"{ek.ROOT}/results/metrics/learning_curve_tuned__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
