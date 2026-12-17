"""R0 (random-cell split) and R0g (donor-grouped cell split): cell-level ridge, donor score = mean over test cells.
usage: python 06_cell_level.py <tissue> [features scvi,tf_sapiens,hvg]
"""
import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
from sklearn.model_selection import KFold, GroupKFold
T = sys.argv[1]; feats = (sys.argv[2] if len(sys.argv) > 2 else "scvi,tf_sapiens,hvg").split(",")
don = ek.load_donors(T); dset = set(don.donor_unit); age = don.set_index("donor_unit").age; colmap = don.set_index("donor_unit").collection_name
samp = pd.read_parquet(f"{ek.ROOT}/data/sample_{T}.parquet", columns=["soma_joinid"] + (["is_cortex"] if T == "brain" else []))
ctx_ok = set(samp.soma_joinid[samp.is_cortex]) if T == "brain" else None
os.makedirs(f"{ek.ROOT}/results/oof/cell", exist_ok=True); rows = []
for feat in feats:
    if feat == "hvg":
        X = sp.load_npz(f"{ek.ROOT}/features/r0expr_{T}.npz").toarray(); jid = np.load(f"{ek.ROOT}/features/r0expr_{T}_joinid.npy")
        sm = pd.read_parquet(f"{ek.ROOT}/data/sample_{T}.parquet", columns=["soma_joinid", "donor_unit"]).set_index("soma_joinid")
        du = sm.loc[jid, "donor_unit"].values; kind = "hvg_pca"
    else:
        z = np.load(f"{ek.ROOT}/features/emb_{feat}_{T}.npz"); X = z["r0"].astype(np.float32); jid = z["r0_soma_joinid"]; du = z["r0_donor_unit"]
        ok = z["r0_found"]; X, jid, du = X[ok], jid[ok], du[ok]; kind = "pca"
    keep = np.isin(du, list(dset)) & (np.isin(jid, list(ctx_ok)) if ctx_ok is not None else True)
    X, jid, du = X[keep], jid[keep], du[keep]; y = age.loc[du].values.astype(float); col = colmap.loc[du].values
    mk = (lambda: ek.Preproc("hvg_pca", k=50, n_hvg=2000)) if kind == "hvg_pca" else (lambda: ek.Preproc("pca", k=50))
    for reg in ["R0", "R0g"]:
        if reg == "R0":
            splits = list(KFold(5, shuffle=True, random_state=ek.SEED).split(X)); groups = np.arange(len(y))
        else:
            splits = list(GroupKFold(5).split(X, groups=du)); groups = du
        oof = np.full(len(y), np.nan)
        for tr, te in splits:
            oof[te] = ek.fit_predict_ridge(X, y, groups, tr, te, mk)
        d = pd.DataFrame({"donor_unit": du, "pred": oof}).groupby("donor_unit").pred.mean()
        dd = pd.DataFrame({"donor_unit": d.index, "pred": d.values}); dd["age"] = age.loc[dd.donor_unit].values; dd["collection"] = colmap.loc[dd.donor_unit].values
        dd["b0"] = np.nan; dd.to_parquet(f"{ek.ROOT}/results/oof/cell/{T}__{feat}__{reg}.parquet", index=False)
        m = ek.metrics(dd.age.values, dd.pred.values, np.full(len(dd), dd.age.mean()), dd.collection.values)
        m.update(tissue=T, feature=feat, regime=reg, n_cells=len(y)); rows.append(m)
        print(f"{T} {feat} {reg}: cells={len(y)} donors={len(dd)} MAE={m['mae']:.2f} r={m['r']:.3f} wcρ(all)={m['wc_rho_all']:.3f}", flush=True)
out = f"{ek.ROOT}/results/metrics/cell__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame(); new = pd.DataFrame(rows)
if len(old): old = old[~old.feature.isin(new.feature)]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
