"""Supplementary statistics requested in review (all from existing out-of-fold predictions; no refitting).
(a) Meta-analysis details for the primary endpoint: k, I^2, tau^2, DerSimonian-Laird and Hartung-Knapp-Sidik-Jonkman
    CIs, 95% prediction interval, and the pre-registered >=40-donor and 10-39-donor pools with permutation p.
(b) Paired donor-bootstrap comparisons vs HVG in robustness settings (Rb4 LightGBM, Rb5 blood without OneK1K/AIDA).
(c) Transfer: null recalibration baseline (predict the calibration-sample mean) on the same calibration splits.
(d) Sub-cohort control: within-(collection x dataset) Spearman, and within-collection partial Spearman of each
    model's prediction with age controlling for the QC-only model's prediction; both DL-pooled.
Writes results/metrics/supp_*.csv, paper/generated/table_meta.tex and macros appended to paper/generated/macros_supp.tex."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
from scipy import stats
import re as _re
def texnum(s):
    """Typeset negatives with a true minus sign and print values that round to zero without a sign."""
    s = _re.sub(r"(?<![\w$\-.])-(0\.0+)(?![\d])", r"\1", s)
    return _re.sub(r"(?<![\w$\-{])-(\d)", r"\\ensuremath{-}\1", s)

R = ek.ROOT; M = f"{R}/results/metrics"; GEN = f"{R}/paper/generated"
TISSUES = ["blood", "brain", "lung"]
FEATS = ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "randproj", "composition", "qc"]
FN = {"scvi": "scVI", "tf_sapiens": "TF-Sapiens", "tf_exemplar": "TF-Exemplar", "hvg": "HVG pseudobulk", "randproj": "Random projection",
      "composition": "Composition", "qc": "QC only"}
abbr = {"scvi": "Scvi", "tf_sapiens": "TFS", "tf_exemplar": "TFE", "hvg": "HVG", "randproj": "RP", "composition": "Comp", "qc": "QC"}
mac = {}
def MAC(k, v, fmt="{:.2f}"): mac[k] = fmt.format(v) if not isinstance(v, str) else v

def oof(t, f, reg="R2", tag="main"):
    p = f"{R}/results/oof/{tag}/{t}__{f}__{reg}.parquet"
    return pd.read_parquet(p) if os.path.exists(p) else None

def meta(rhos, ns):
    """DL random effects with HKSJ CI and 95% prediction interval, on Fisher z with Spearman SE."""
    rhos, ns = np.asarray(rhos, float), np.asarray(ns, float); ok = np.isfinite(rhos) & (ns > 3); k = int(ok.sum())
    if k == 0: return dict(k=0)
    z = np.arctanh(np.clip(rhos[ok], -.999, .999)); v = ek.spearman_se(ns[ok]) ** 2; w = 1 / v
    zf = (w * z).sum() / w.sum(); Q = (w * (z - zf) ** 2).sum()
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0
    ws = 1 / (v + tau2); zr = (ws * z).sum() / ws.sum(); se = np.sqrt(1 / ws.sum())
    out = dict(k=k, rho=np.tanh(zr), lo=np.tanh(zr - 1.96 * se), hi=np.tanh(zr + 1.96 * se), tau2=tau2,
               I2=max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0)
    if k >= 2:
        q = (ws * (z - zr) ** 2).sum() / (k - 1); se_h = np.sqrt(max(1.0, q) / ws.sum()); tq = stats.t.ppf(0.975, k - 1)
        out.update(hksj_lo=np.tanh(zr - tq * se_h), hksj_hi=np.tanh(zr + tq * se_h))
    if k >= 3:
        tp = stats.t.ppf(0.975, k - 2); sp = np.sqrt(tau2 + se ** 2)
        out.update(pi_lo=np.tanh(zr - tp * sp), pi_hi=np.tanh(zr + tp * sp))
    return out

# ---------------- (a) meta-analysis details
perm = pd.concat([pd.read_csv(f"{M}/permutation__{t}.csv") for t in TISSUES])
rows = []
for t in TISSUES:
    for f in FEATS:
        o = oof(t, f)
        if o is None: continue
        wc = ek.within_collection(o.age.values, o.pred.values, o.collection.values, min_n=10)
        a = meta(wc.rho, wc.n); big = meta(wc[wc.n >= 40].rho, wc[wc.n >= 40].n); sm = meta(wc[wc.n < 40].rho, wc[wc.n < 40].n)
        p = perm[(perm.tissue == t) & (perm.feature == f)]
        rows.append(dict(tissue=t, feature=f, **{f"all_{k}": v for k, v in a.items()}, **{f"big_{k}": v for k, v in big.items()},
                         **{f"small_{k}": v for k, v in sm.items()}, p_all=p.p_all.iloc[0] if len(p) else np.nan,
                         p_big=p.p_big.iloc[0] if len(p) else np.nan))
ma = pd.DataFrame(rows); ma.to_csv(f"{M}/supp_meta.csv", index=False)
for _, r in ma.iterrows():
    k = f"{r.tissue.capitalize()}{abbr[r.feature]}"
    MAC(f"{k}BigRho", r.big_rho); MAC(f"{k}BigK", int(r.big_k), "{}"); MAC(f"{k}BigP", r.p_big, "{:.3f}")
    MAC(f"{k}Itwo", r.all_I2 * 100, "{:.0f}")
    if pd.notna(r.get("all_pi_lo")): MAC(f"{k}PIlo", r.all_pi_lo); MAC(f"{k}PIhi", r.all_pi_hi)
    if pd.notna(r.get("all_hksj_lo")): MAC(f"{k}HKlo", r.all_hksj_lo); MAC(f"{k}HKhi", r.all_hksj_hi)
def f2(x): return "--" if pd.isna(x) else f"{x:.2f}"
L = ["\\begin{table}[tbp]\\centering\\scriptsize",
     "\\caption{Meta-analysis details for the primary endpoint (leave-one-collection-out, within-collection Spearman $\\rho$). "
     "Pooled over collections with $\\ge$10 donors: number of collections $k$, heterogeneity $I^2$, DerSimonian--Laird estimate with "
     "Hartung--Knapp--Sidik--Jonkman (HKSJ) 95\\% CI and 95\\% prediction interval (PI) for a new collection. "
     "Pre-registered headline pool ($\\ge$40 donors; in brain and lung a single collection) with its within-collection permutation $p$ "
     "(one-sided, 200 permutations, minimum 0.005), and the pool of collections with 10--39 donors.}\\label{tab:meta}",
     "\\setlength{\\tabcolsep}{2.5pt}\\begin{tabular}{llrrrrrrrr}\\toprule",
     "& & \\multicolumn{5}{c}{All collections $\\ge$10 donors} & \\multicolumn{2}{c}{$\\ge$40 donors} & 10--39\\\\\\cmidrule(lr){3-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-10}",
     "Tissue & Features & $k$ & $I^2$ & $\\rho$ & HKSJ 95\\% CI & 95\\% PI & $\\rho$ ($k$) & $p_{\\text{perm}}$ & $\\rho$ ($k$)\\\\\\midrule"]
for t in TISSUES:
    first = True
    for _, r in ma[ma.tissue == t].iterrows():
        L.append(f"{t.capitalize() if first else ''} & {FN[r.feature]} & {int(r.all_k)} & {r.all_I2 * 100:.0f}\\% & {r.all_rho:.2f} & "
                 f"[{f2(r.get('all_hksj_lo'))}, {f2(r.get('all_hksj_hi'))}] & [{f2(r.get('all_pi_lo'))}, {f2(r.get('all_pi_hi'))}] & "
                 f"{r.big_rho:.2f} ({int(r.big_k)}) & {r.p_big:.3f} & "
                 + (f"{r.small_rho:.2f} ({int(r.small_k)})" if r.small_k else "--") + "\\\\"); first = False
    if t != TISSUES[-1]: L.append("\\midrule")
L += ["\\bottomrule\\end{tabular}\\end{table}"]; open(f"{GEN}/table_meta.tex", "w").write(texnum("\n".join(L)))

# ---------------- (b) paired comparisons in robustness settings
def pooled_wc(y, p, c):
    wc = ek.within_collection(y, p, c, min_n=10); return ek.dersimonian_laird(wc.rho, wc.n)["rho"]
def paired(t, f, tag, ref="hvg", n_boot=1000):
    a, b = oof(t, f, tag=tag), oof(t, ref, tag=tag)
    if a is None or b is None: return None
    m = a.merge(b, on=["donor_unit", "collection", "age"], suffixes=("_a", "_b"))
    y, pa, pb, c = m.age.values, m.pred_a.values, m.pred_b.values, m.collection.values
    obs = pooled_wc(y, pa, c) - pooled_wc(y, pb, c)
    rng = np.random.default_rng(ek.SEED); idx = [np.where(c == k)[0] for k in np.unique(c)]; d = []
    for _ in range(n_boot):
        ii = np.concatenate([rng.choice(ix, len(ix)) for ix in idx]); d.append(pooled_wc(y[ii], pa[ii], c[ii]) - pooled_wc(y[ii], pb[ii], c[ii]))
    d = np.array(d); p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()) + 1 / n_boot)
    wa = ek.within_collection(y, pa, c); wb = ek.within_collection(y, pb, c); w = wa.merge(wb, on=["collection", "n"])
    pw = stats.wilcoxon(w.rho_x, w.rho_y).pvalue if len(w) >= 5 else np.nan
    return dict(tissue=t, feature=f, tag=tag, diff=obs, lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), p_boot=p, p_wilcoxon=pw, k=len(w))
comp = [r for tag, ts in [("rb_no_ok_aida", ["blood"]), ("rb_lgbm", ["blood", "brain"]), ("abl_kfull", ["blood", "brain"])]
        for t in ts for f in ["scvi", "tf_sapiens", "tf_exemplar"] for r in [paired(t, f, tag)] if r]
comp = pd.DataFrame(comp); comp.to_csv(f"{M}/supp_paired_robust.csv", index=False); print(comp.round(3).to_string())
TAGN = {"rb_no_ok_aida": "Rbfive", "rb_lgbm": "Rbfour", "abl_kfull": "Kfull"}
for _, r in comp.iterrows():
    k = f"{TAGN[r.tag]}{r.tissue.capitalize()}{abbr[r.feature]}VsHVG"
    MAC(f"{k}Diff", r["diff"]); MAC(f"{k}Lo", r.lo); MAC(f"{k}Hi", r.hi); MAC(f"{k}P", r.p_boot, "{:.3f}")
# Wilcoxon p for the primary paired comparisons (pre-registered, low power)
pv = pd.read_csv(f"{M}/paired_vs_hvg.csv")
for _, r in pv.iterrows(): MAC(f"{r.tissue.capitalize()}{abbr[r.feature]}VsHVGWilcox", r.p_wilcoxon, "{:.3f}")

# ---------------- (c) transfer null recalibration baseline (same calibration draws as 08_transfer.py)
COH = {"OneK1K": "Single-cell eQTL mapping identifies cell type specific genetic control of autoimmune disease", "AIDA": "Asian Immune Diversity Atlas (AIDA)"}
don = ek.load_donors("blood"); don = don[don.collection_name.isin(COH.values()) & (don.age >= 21) & (don.age <= 77)].reset_index(drop=True)
y = don.age.values.astype(float); tr_rows = []
for src, tgt in [("OneK1K", "AIDA"), ("AIDA", "OneK1K")]:
    te = np.where((don.collection_name == COH[tgt]).values)[0]; yt = y[te]
    rng = np.random.default_rng(ek.SEED); mae = []
    for r in range(20):
        cal = rng.choice(len(te), max(10, len(te) // 10), replace=False); ev = np.setdiff1d(np.arange(len(te)), cal)
        mae.append(np.abs(yt[cal].mean() - yt[ev]).mean())
    tr_rows.append(dict(source=src, target=tgt, mae_null_recal=np.mean(mae)))
    MAC(f"TrNull{'OA' if src == 'OneK1K' else 'AO'}", np.mean(mae), "{:.1f}")
pd.DataFrame(tr_rows).to_csv(f"{M}/supp_transfer_null.csv", index=False); print(pd.DataFrame(tr_rows))

# ---------------- (d) sub-cohort control
def partial_spearman(y, p, q):
    ry, rp, rq = (stats.rankdata(v) for v in (y, p, q))
    r_yp, r_yq, r_pq = np.corrcoef(ry, rp)[0, 1], np.corrcoef(ry, rq)[0, 1], np.corrcoef(rp, rq)[0, 1]
    den = np.sqrt((1 - r_yq ** 2) * (1 - r_pq ** 2)); return (r_yp - r_yq * r_pq) / den if den > 0 else np.nan
sub_rows = []
for t in TISSUES:
    s = pd.read_parquet(f"{R}/data/sample_{t}.parquet", columns=["donor_unit", "dataset_id"])
    ds = s.groupby("donor_unit").dataset_id.agg(lambda x: x.value_counts().index[0])
    qc = oof(t, "qc")
    for f in FEATS:
        o = oof(t, f)
        if o is None: continue
        o = o.assign(stratum=o.collection + "||" + o.donor_unit.map(ds).fillna("na"))
        ws = ek.within_collection(o.age.values, o.pred.values, o.stratum.values, min_n=10); a = meta(ws.rho, ws.n)
        m = o.merge(qc[["donor_unit", "pred"]].rename(columns={"pred": "qcpred"}), on="donor_unit")
        pr = [(c, len(g), partial_spearman(g.age.values, g.pred.values, g.qcpred.values)) for c, g in m.groupby("collection") if len(g) >= 10 and g.pred.std() > 0]
        pr = pd.DataFrame(pr, columns=["c", "n", "rho"]); b = meta(pr.rho, pr.n)
        sub_rows.append(dict(tissue=t, feature=f, strata_k=a["k"], strata_rho=a.get("rho"), strata_lo=a.get("lo"), strata_hi=a.get("hi"),
                             partial_k=b["k"], partial_rho=b.get("rho"), partial_lo=b.get("lo"), partial_hi=b.get("hi")))
sub = pd.DataFrame(sub_rows); sub.to_csv(f"{M}/supp_subcohort.csv", index=False); print(sub.round(3).to_string())
for _, r in sub.iterrows():
    k = f"{r.tissue.capitalize()}{abbr[r.feature]}"
    MAC(f"{k}StrataRho", r.strata_rho); MAC(f"{k}StrataK", int(r.strata_k), "{}"); MAC(f"{k}PartialRho", r.partial_rho)


# ---------------- (e) learning curves with re-tuned penalty
NW = {25: "Tf", 50: "Fifty", 100: "Hundred", 200: "Twohundred", 400: "Fourhundred"}
for t in ["blood", "brain"]:
    p = f"{M}/learning_curve_tuned__{t}.csv"
    if not os.path.exists(p): continue
    lc = pd.read_csv(p).groupby(["feature", "n_train"]).wc_rho_all.agg(["mean", "std"]).reset_index()
    for _, r in lc.iterrows():
        if int(r.n_train) in NW and r.feature in abbr: MAC(f"LCT{t.capitalize()}{abbr[r.feature]}{NW[int(r.n_train)]}", r["mean"])

with open(f"{GEN}/macros_supp.tex", "w") as fh:
    fh.write("% AUTO-GENERATED by scripts/15_supplement.py -- do not edit by hand\n")
    for k, v in sorted(mac.items()): fh.write(f"\\newcommand{{\\{k}}}{{{texnum(v)}}}\n")
print(len(mac), "supplementary macros")
