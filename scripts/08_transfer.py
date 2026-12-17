"""E6: cross-cohort transfer OneK1K <-> AIDA (blood), ages 21-77; before/after affine recalibration on 10% of target (20 repeats)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
from scipy import stats
feats = (sys.argv[1] if len(sys.argv) > 1 else "scvi,tf_sapiens,tf_exemplar,hvg,composition,qc").split(",")
COH = {"OneK1K": "Single-cell eQTL mapping identifies cell type specific genetic control of autoimmune disease", "AIDA": "Asian Immune Diversity Atlas (AIDA)"}
don = ek.load_donors("blood"); don = don[don.collection_name.isin(COH.values()) & (don.age >= 21) & (don.age <= 77)].reset_index(drop=True)
y = don.age.values.astype(float); rows = []
for feat in feats:
    X, valid, mk = ek.build_features("blood", don, feat)
    for src, tgt in [("OneK1K", "AIDA"), ("AIDA", "OneK1K")]:
        tr = np.where((don.collection_name == COH[src]).values & valid)[0]; te = np.where((don.collection_name == COH[tgt]).values & valid)[0]
        pred = ek.fit_predict_ridge(X, y, np.arange(len(y)) % 5, tr, te, mk)  # inner CV: 5 random donor groups within source
        yt = y[te]; slope, icpt = np.polyfit(yt, pred, 1)
        rng = np.random.default_rng(ek.SEED); rec = []
        for r in range(20):
            cal = rng.choice(len(te), max(10, len(te) // 10), replace=False); ev = np.setdiff1d(np.arange(len(te)), cal)
            b1, b0 = np.polyfit(pred[cal], yt[cal], 1); pr = b1 * pred[ev] + b0
            rec.append((np.abs(pr - yt[ev]).mean(), np.abs(pred[ev] - yt[ev]).mean()))
        rec = np.array(rec)
        m = dict(feature=feat, source=src, target=tgt, n_train=len(tr), n_test=len(te), mae=np.abs(pred - yt).mean(),
                 bias=(pred - yt).mean(), r=stats.pearsonr(yt, pred)[0], rho=stats.spearmanr(yt, pred)[0], slope_pred_on_age=slope,
                 intercept=icpt, gap_age_corr=stats.pearsonr(yt, pred - yt)[0], mae_recal=rec[:, 0].mean(), mae_raw_same_split=rec[:, 1].mean(),
                 mean_age_src=y[tr].mean(), mean_age_tgt=yt.mean())
        rows.append(m); print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in m.items()}, flush=True)
out = f"{ek.ROOT}/results/metrics/transfer__blood.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
