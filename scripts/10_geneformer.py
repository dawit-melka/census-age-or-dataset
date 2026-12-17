"""E4: Geneformer (fine-tuned on Census labels incl. development stage) on seen vs unseen collections.
Common donor subset = donors with Geneformer features; all features re-scored on it under LOCO.
Seen = >=50% of a collection's sampled datasets present in Census 2024-05-20 (== 2024-07-01; fine-tuning snapshot 240522)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
T = sys.argv[1]; feats = ["geneformer", "tf_sapiens", "scvi", "hvg"]
don = ek.load_donors(T); old = set(pd.read_csv(f"{ek.ROOT}/results/datasets_2024-05-20.csv").dataset_id)
s = pd.read_parquet(f"{ek.ROOT}/data/sample_{T}.parquet", columns=["donor_unit", "dataset_id"]).drop_duplicates()
s = s[s.donor_unit.isin(don.donor_unit)].merge(don[["donor_unit", "collection_name"]], on="donor_unit")
seen = s.assign(f=s.dataset_id.isin(old)).groupby("collection_name").f.mean() >= 0.5
Xg, vg, _ = ek.build_features(T, don, "geneformer")
d2 = don[vg].reset_index(drop=True); y = d2.age.values.astype(float); col = d2.collection_name.values
print(f"{T}: common subset donors={len(d2)}/{len(don)} collections={len(set(col))}", flush=True)
splits = ek.splits_loco(col); rows = []; per = []
for feat in feats:
    X, valid, mk = ek.build_features(T, d2, feat); assert valid.all()
    oof, b0 = ek.run_cv(X, y, col, splits, mk); m = ek.metrics(y, oof, b0, col); m.update(feature=feat, tissue=T, n=len(y)); rows.append(m)
    wc = ek.within_collection(y, oof, col, min_n=10); wc["feature"] = feat; wc["seen"] = wc.collection.map(seen)
    wc["mae"] = [np.abs(oof[col == c] - y[col == c]).mean() for c in wc.collection]; per.append(wc)
    pd.DataFrame({"donor_unit": d2.donor_unit, "collection": col, "age": y, "pred": oof, "b0": b0}).to_parquet(f"{ek.ROOT}/results/oof/geneformer_{T}__{feat}.parquet", index=False)
    print(f"{T} {feat}: MAE={m['mae']:.2f} r={m['r']:.3f} wcρ(all)={m['wc_rho_all']:.3f}", flush=True)
per = pd.concat(per); per.to_csv(f"{ek.ROOT}/results/metrics/geneformer_per_collection__{T}.csv", index=False)
pd.DataFrame(rows).to_csv(f"{ek.ROOT}/results/metrics/geneformer__{T}.csv", index=False)
uns = per[(per.seen == False) & (per.n >= 10)].collection.nunique()
print(f"unseen collections with >=10 donors and GF features: {uns} -> H4 test {'RUN' if uns >= 2 else 'NOT RUN (upper bound only)'}")
print(per.pivot_table(index=["collection", "seen", "n"], columns="feature", values="rho").round(3).to_string())
