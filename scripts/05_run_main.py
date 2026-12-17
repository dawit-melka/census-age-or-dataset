"""Main experiments E1-E3 (+ ablation hooks): donor-level regimes R1 (donor 5-fold) and R2 (LOCO).
usage: python 05_run_main.py <tissue> [--features a,b] [--regimes R1,R2] [--tag main] [--per-type 1] [--k 50]
       [--all-regions] [--include-excluded] [--model ridge|lgbm] [--min-age 20] [--drop-collections substr1;substr2]
       [--max-age-excl 200] [--pb-which sum_sampled|sum_all] [--subset-file donors.txt]
Writes results/oof/<tag>/<tissue>__<feature>__<regime>.parquet and results/metrics/<tag>__<tissue>.csv
"""
import sys, os, argparse, json, time, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek

ap = argparse.ArgumentParser()
ap.add_argument("tissue"); ap.add_argument("--features", default="scvi,tf_sapiens,tf_exemplar,hvg,composition,qc,randproj")
ap.add_argument("--regimes", default="R1,R2"); ap.add_argument("--tag", default="main")
ap.add_argument("--per-type", type=int, default=1); ap.add_argument("--k", type=int, default=50)
ap.add_argument("--all-regions", action="store_true"); ap.add_argument("--include-excluded", action="store_true")
ap.add_argument("--model", default="ridge"); ap.add_argument("--min-age", type=float, default=20)
ap.add_argument("--drop-collections", default=""); ap.add_argument("--max-age-excl", type=float, default=1e9)
ap.add_argument("--pb-which", default="sum_sampled"); ap.add_argument("--subset-file", default="")
ap.add_argument("--plus-composition", action="store_true"); ap.add_argument("--n-boot", type=int, default=1000)
a = ap.parse_args()
T = a.tissue; cortex_only = not a.all_regions

don = pd.read_parquet(f"{ek.ROOT}/data/donors_{T}.parquet")
don = don[don.qualifying] if a.include_excluded else don[don.primary]
if T == "brain" and cortex_only: don = don[don.frac_cortex_cells >= 0.5]
don = don[(don.age >= a.min_age) & (don.age < a.max_age_excl)]
for sub in [s for s in a.drop_collections.split(";") if s]:
    don = don[~don.collection_name.str.contains(sub, regex=False)]
if a.subset_file:
    keep = set(open(a.subset_file).read().split("\n")); don = don[don.donor_unit.isin(keep)]
don = don.reset_index(drop=True)
y = don.age.values.astype(float); col = don.collection_name.values

PRE = {"pca": lambda: ek.Preproc("pca", k=(None if a.k <= 0 else a.k)),
       "hvg_pca": lambda: ek.Preproc("hvg_pca", k=(None if a.k <= 0 else a.k)),
       "hvg_rp": lambda: ek.Preproc("hvg_rp", k=50), "scale": lambda: ek.Preproc("scale", k=None)}

def build(feat):
    if feat in ("scvi", "tf_sapiens", "tf_exemplar", "geneformer"):
        b = ek.embedding_blocks(feat, T, don, cortex_only=cortex_only)
        X = ek.embedding_matrix(b, per_type=bool(a.per_type)); valid = np.isfinite(b["overall"]).all(1); kind = "pca"
    elif feat in ("hvg", "randproj"):
        X, _ = ek.pseudobulk_counts(T, don, which=a.pb_which, cortex_only=cortex_only)
        valid = X.sum(1) > 0; kind = "hvg_pca" if feat == "hvg" else "hvg_rp"
    elif feat == "composition":
        X, _ = ek.composition_matrix(T, don); valid = np.ones(len(don), bool); kind = "scale"
    elif feat == "qc":
        X, _ = ek.qc_matrix(T, don); valid = np.ones(len(don), bool); kind = "scale"
    else:
        raise ValueError(feat)
    if a.plus_composition and feat != "composition" and kind in ("pca", "scale"):
        C, _ = ek.composition_matrix(T, don); X = np.hstack([X, C * 1.0])
    return X, valid, kind

os.makedirs(f"{ek.ROOT}/results/oof/{a.tag}", exist_ok=True); os.makedirs(f"{ek.ROOT}/results/metrics", exist_ok=True)
rows = []
for feat in a.features.split(","):
    t0 = time.time(); X, valid, kind = build(feat)
    if not valid.all():
        print(f"[{feat}] dropping {int((~valid).sum())} donors without features", flush=True)
    Xv, yv, cv, dv = X[valid], y[valid], col[valid], don[valid].reset_index(drop=True)
    for reg in a.regimes.split(","):
        splits = ek.splits_donor_kfold(cv) if reg == "R1" else ek.splits_loco(cv)
        rec = []
        oof, b0 = ek.run_cv(Xv, yv, cv, splits, PRE[kind], model=a.model, record=rec)
        pd.DataFrame({"donor_unit": dv.donor_unit, "collection": cv, "age": yv, "pred": oof, "b0": b0}).to_parquet(
            f"{ek.ROOT}/results/oof/{a.tag}/{T}__{feat}__{reg}.parquet", index=False)
        m = ek.metrics(yv, oof, b0, cv)
        lo, hi = ek.bootstrap_ci(yv, oof, b0, cv, lambda yy, pp, bb, cc: np.abs(pp - yy).mean(), n_boot=a.n_boot)
        m.update(tissue=T, feature=feat, regime=reg, tag=a.tag, mae_lo=lo, mae_hi=hi, n_collections=len(set(cv)),
                 alphas=json.dumps([float(r[2]) if r[2] is not None else None for r in rec]), secs=round(time.time() - t0, 1))
        rows.append(m)
        print(f"{T:5s} {feat:12s} {reg}: n={m['n']} MAE={m['mae']:.2f} r={m['r']:.3f} R2={m['r2']:.3f} R2_B0={m['r2_b0']:.3f} "
              f"skill={m['skill_vs_b0']:.3f} wcρ(≥40)={m['wc_rho_big']:.3f} [{m['wc_lo_big']:.3f},{m['wc_hi_big']:.3f}] k={m['wc_k_big']} "
              f"wcρ(all)={m['wc_rho_all']:.3f} ({time.time()-t0:.0f}s)", flush=True)
out = f"{ek.ROOT}/results/metrics/{a.tag}__{T}.csv"
old = pd.read_csv(out) if os.path.exists(out) else pd.DataFrame()
new = pd.DataFrame(rows)
if len(old): old = old[~(old.feature.isin(new.feature) & old.regime.isin(new.regime))]
pd.concat([old, new], ignore_index=True).to_csv(out, index=False)
