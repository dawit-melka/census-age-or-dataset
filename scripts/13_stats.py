"""Statistics + paper artefacts: paired comparisons vs HVG (E3), BH-FDR over the pre-registered family,
LaTeX macros (paper/generated/macros.tex) and tables (paper/generated/*.tex). All numbers come from result files."""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek
from scipy import stats
R = ek.ROOT; GEN = f"{R}/paper/generated"; os.makedirs(GEN, exist_ok=True)
import re as _re
def texnum(s):
    """Typeset negatives with a true minus sign and print values that round to zero without a sign."""
    s = _re.sub(r"(?<![\w$\-.])-(0\.0+)(?![\d])", r"\1", s)
    return _re.sub(r"(?<![\w$\-{])-(\d)", r"\\ensuremath{-}\1", s)

TISSUES = ["blood", "brain", "lung"]
FEATS = ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "randproj", "composition", "qc"]
FN = {"scvi": "scVI", "tf_sapiens": "TF-Sapiens", "tf_exemplar": "TF-Exemplar", "geneformer": "Geneformer", "hvg": "HVG pseudobulk",
      "randproj": "Random projection", "composition": "Composition", "qc": "QC only"}

def oof(t, f, reg="R2", tag="main"):
    p = f"{R}/results/oof/{tag}/{t}__{f}__{reg}.parquet"
    return pd.read_parquet(p) if os.path.exists(p) else None

def pooled_wc(y, p, c):
    wc = ek.within_collection(y, p, c, min_n=10); return ek.dersimonian_laird(wc.rho, wc.n)["rho"]

def paired(t, f, ref="hvg", n_boot=1000):
    a, b = oof(t, f), oof(t, ref)
    if a is None or b is None: return None
    m = a.merge(b, on=["donor_unit", "collection", "age"], suffixes=("_a", "_b"))
    y, pa, pb, c = m.age.values, m.pred_a.values, m.pred_b.values, m.collection.values
    obs = pooled_wc(y, pa, c) - pooled_wc(y, pb, c)
    rng = np.random.default_rng(ek.SEED); idx = [np.where(c == k)[0] for k in np.unique(c)]; d = []
    for _ in range(n_boot):
        ii = np.concatenate([rng.choice(ix, len(ix)) for ix in idx]); d.append(pooled_wc(y[ii], pa[ii], c[ii]) - pooled_wc(y[ii], pb[ii], c[ii]))
    d = np.array(d); p_boot = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()) + 1 / n_boot)
    wa = ek.within_collection(y, pa, c); wb = ek.within_collection(y, pb, c); w = wa.merge(wb, on=["collection", "n"])
    p_w = stats.wilcoxon(w.rho_x, w.rho_y).pvalue if len(w) >= 5 else np.nan
    return dict(tissue=t, feature=f, ref=ref, n=len(m), diff=obs, lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), p_boot=p_boot, p_wilcoxon=p_w, k=len(w))

def bh(p):
    p = np.asarray(p, float); ok = np.isfinite(p); q = np.full(len(p), np.nan); pv = p[ok]; n = len(pv)
    o = np.argsort(pv); r = pv[o] * n / (np.arange(n) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; qq = np.empty(n); qq[o] = np.minimum(r, 1); q[ok] = qq; return q

# ---------------- paired comparisons + FDR family
comp = [r for t in TISSUES for f in FEATS if f != "hvg" for r in [paired(t, f)] if r]
comp = pd.DataFrame(comp)
perm = pd.concat([pd.read_csv(f"{R}/results/metrics/permutation__{t}.csv") for t in TISSUES if os.path.exists(f"{R}/results/metrics/permutation__{t}.csv")])
fam = pd.concat([perm.assign(test="perm_wc_all", p=perm.p_all)[["tissue", "feature", "test", "p"]],
                 comp.assign(test="vs_hvg", p=comp.p_boot)[["tissue", "feature", "test", "p"]]], ignore_index=True)
fam["q_bh"] = bh(fam.p); fam.to_csv(f"{R}/results/metrics/fdr_family.csv", index=False)
comp = comp.merge(fam[fam.test == "vs_hvg"][["tissue", "feature", "q_bh"]], on=["tissue", "feature"], how="left")
comp.to_csv(f"{R}/results/metrics/paired_vs_hvg.csv", index=False)
perm = perm.merge(fam[fam.test == "perm_wc_all"][["tissue", "feature", "q_bh"]], on=["tissue", "feature"], how="left")
print(comp.round(3).to_string()); print(perm[["tissue", "feature", "obs_wc_all", "p_all", "q_bh"]].round(4).to_string())

# ---------------- macros
mac = {}
def M(name, val, fmt="{:.2f}"):
    mac[name] = fmt.format(val) if not isinstance(val, str) else val
cs = json.load(open(f"{R}/results/cohort_summary.json"))
tot_d = tot_c = 0
for t in TISSUES:
    d = ek.load_donors(t); tot_d += len(d); tot_c += d.collection_name.nunique()
    g = d.groupby("collection_name").age; eta = ((g.transform("mean") - d.age.mean()) ** 2).sum() / ((d.age - d.age.mean()) ** 2).sum()
    T = t.capitalize(); M(f"Ndonors{T}", len(d), "{:,}"); M(f"Ncoll{T}", d.collection_name.nunique(), "{}"); M(f"Eta{T}", eta)
    M(f"AgeMean{T}", d.age.mean(), "{:.1f}"); M(f"AgeSD{T}", d.age.std(), "{:.1f}")
M("NdonorsTotal", tot_d, "{:,}"); M("NcollTotal", tot_c, "{}");
alld = pd.concat([ek.load_donors(t) for t in TISSUES]); M("NcollDistinct", alld.collection_name.nunique(), "{}")
M("NdonorsDistinct", alld.drop_duplicates(["collection_name", "donor_id"]).shape[0], "{:,}")
M("NdupBrain", cs["brain"]["duplicates_dropped"], "{}")
met = pd.concat([pd.read_csv(f"{R}/results/metrics/main__{t}.csv") for t in TISSUES])
REG = {"R0": "Cell", "R0g": "CellG", "R1": "Don", "R2": "Loco"}
abbr = {"geneformer": "GF", "scvi": "Scvi", "tf_sapiens": "TFS", "tf_exemplar": "TFE", "hvg": "HVG", "randproj": "RP", "composition": "Comp", "qc": "QC"}
for _, r in met.iterrows():
    if r.feature not in abbr: continue
    k = f"{r.tissue.capitalize()}{abbr[r.feature]}{REG[r.regime]}"
    for col, nm in [("mae", "MAE"), ("r", "R"), ("r2", "Rsq"), ("skill_vs_b0", "Skill"), ("wc_rho_all", "WC"), ("wc_lo_all", "WClo"), ("wc_hi_all", "WChi"), ("wc_rho_big", "WCbig")]:
        if pd.notna(r[col]): M(f"{k}{nm}", r[col], "{:.1f}" if col == "mae" else "{:.2f}")
    if r.regime == "R1": M(f"{r.tissue.capitalize()}BzeroRsq", r.r2_b0)
for t in TISSUES:
    for f in ["scvi", "tf_sapiens", "tf_exemplar", "hvg"]:
        m1 = met[(met.tissue == t) & (met.regime == "R1") & (met.feature == f)]
        if len(m1) and m1.r2.iloc[0] > 0.1 and m1.r2_b0.iloc[0] > 0: M(f"{t.capitalize()}{abbr[f]}BzeroFrac", m1.r2_b0.iloc[0] / m1.r2.iloc[0] * 100, "{:.0f}")
tr = f"{R}/results/metrics/transfer__blood.csv"
if os.path.exists(tr):
    tr = pd.read_csv(tr)
    for _, r in tr.iterrows():
        if r.feature in abbr:
            k = f"Tr{abbr[r.feature]}{'OA' if r.source == 'OneK1K' else 'AO'}"
            M(f"{k}MAE", r.mae, "{:.1f}"); M(f"{k}Bias", r.bias, "{:.1f}"); M(f"{k}Recal", r.mae_recal, "{:.1f}"); M(f"{k}Slope", r.slope_pred_on_age)

# paired comparisons vs HVG and permutation tests
for _, r in comp.iterrows():
    k = f"{r.tissue.capitalize()}{abbr[r.feature]}VsHVG"
    M(f"{k}Diff", r["diff"]); M(f"{k}Lo", r.lo); M(f"{k}Hi", r.hi); M(f"{k}Q", r.q_bh, "{:.3f}")
for _, r in perm.iterrows():
    k = f"{r.tissue.capitalize()}{abbr[r.feature]}Perm"
    M(f"{k}P", r.p_all, "{:.3f}"); M(f"{k}Q", r.q_bh, "{:.3f}"); M(f"{k}NullQ", r.null_q95_all)
# cell-level regimes
for t in TISSUES:
    p = f"{R}/results/metrics/cell__{t}.csv"
    if not os.path.exists(p): continue
    for _, r in pd.read_csv(p).iterrows():
        k = f"{t.capitalize()}{abbr[r.feature]}{REG[r.regime]}"
        M(f"{k}MAE", r.mae, "{:.1f}"); M(f"{k}R", r.r); M(f"{k}WC", r.wc_rho_all)
# Geneformer audit (common donor subset)
for t in TISSUES:
    p = f"{R}/results/metrics/geneformer__{t}.csv"
    if not os.path.exists(p): continue
    g = pd.read_csv(p); pc = pd.read_csv(f"{R}/results/metrics/geneformer_per_collection__{t}.csv")
    T = t.capitalize(); M(f"GF{T}N", int(g.n.iloc[0]), "{:,}"); M(f"GF{T}K", int(g.wc_k_all.iloc[0]), "{}")
    go = f"{R}/results/oof/geneformer_{t}__geneformer.parquet"
    if os.path.exists(go): M(f"GF{T}Kall", pd.read_parquet(go).collection.nunique(), "{}")
    M(f"GF{T}Unseen", int(pc[(pc.seen == False) & (pc.n >= 10)].collection.nunique()), "{}")
    for _, r in g.iterrows(): M(f"GF{T}{abbr[r.feature]}WC", r.wc_rho_all); M(f"GF{T}{abbr[r.feature]}MAE", r.mae, "{:.1f}")
# within-collection probes (k = 50 training donors, mean over repeats)
WCN = {"AIDA": "Aida", "eQTL": "Onek", "lupus": "Lupus", "Multi-omic profiling": "Sound", "Population-scale": "Psych", "Human Lung Cell Atlas": "Hlca"}
for t in ["blood", "brain", "lung"]:
    p = f"{R}/results/metrics/within_collection__{t}.csv"
    if not os.path.exists(p): continue
    w = pd.read_csv(p); w = w[(w.k == 50) | w.k.isna()].groupby(["collection", "feature"]).rho.mean().reset_index()
    for _, r in w.iterrows():
        nm = next((v for s_, v in WCN.items() if s_ in r.collection), None)
        if nm and r.feature in abbr: M(f"Within{nm}{abbr[r.feature]}", r.rho)

# H3 support per PCA dimension: collections where scVI < TF-Sapiens and scVI < HVG
wall = pd.concat([pd.read_csv(f"{R}/results/metrics/within_collection__{t}.csv") for t in TISSUES if os.path.exists(f"{R}/results/metrics/within_collection__{t}.csv")])
gk = wall.groupby(["collection", "feature", "k"]).rho.mean().reset_index()
KW = {10: "Ten", 20: "Twenty", 50: "Fifty"}
for k, nm in KW.items():
    s_ = gk[gk.k == k].pivot(index="collection", columns="feature", values="rho")
    M(f"HthreeSupport{nm}", int(((s_.scvi < s_.tf_sapiens) & (s_.scvi < s_.hvg)).sum()), "{}"); M("HthreeColls", len(s_), "{}")

# learning curves
NW = {25: "Tf", 50: "Fifty", 100: "Hundred", 200: "Twohundred", 400: "Fourhundred"}
for t in ["blood", "brain"]:
    p = f"{R}/results/metrics/learning_curve__{t}.csv"
    if not os.path.exists(p): continue
    lc = pd.read_csv(p); col = "wc_rho_all"
    lc = lc.groupby(["feature", "n_train"])[col].mean().reset_index()
    for _, r in lc.iterrows():
        try: n = int(r.n_train)
        except ValueError: continue
        if n in NW and r.feature in abbr: M(f"LC{t.capitalize()}{abbr[r.feature]}{NW[n]}", r[col])

with open(f"{GEN}/macros.tex", "w") as fh:
    fh.write("% AUTO-GENERATED by scripts/13_stats.py -- do not edit by hand\n")
    fh.write("\\providecommand{\\AuthorName}{Dawit Melka}\n\\providecommand{\\AuthorAffiliation}{Rejuve.bio}\n\\providecommand{\\AuthorEmail}{dawit@rejuve.bio}\n")
    fh.write("\\providecommand{\\RepoURL}{https://github.com/dawit-melka/census-age-or-dataset}\n")
    for k, v in sorted(mac.items()):
        fh.write(f"\\newcommand{{\\{k}}}{{{texnum(v)}}}\n")
print(f"{len(mac)} macros written")

# ---------------- tables
def assay_label(assays):
    """Compact, untruncated assay label: 10x chemistries grouped by end, other assays abbreviated."""
    import re
    ABBR = {"particle-templated instant partition sequencing": "PIP-seq", "ScaleBio single cell RNA sequencing": "ScaleBio",
            "BD Rhapsody Targeted mRNA": "BD Rhapsody"}
    tenx, other = {}, set()
    for a in set(assays.astype(str)):
        m = re.match(r"10x (3|5)' (v\d|transcription profiling)$", a)
        if m: tenx.setdefault(m.group(1), set()).add(m.group(2).replace("transcription profiling", "n.s.")); continue
        other.add(ABBR.get(a, a))
    lab = [f"10x {k}$'$ " + "/".join(sorted(v)) for k, v in sorted(tenx.items())] + sorted(other)
    return "; ".join(lab)

def tab_cohort():
    rows = []
    for t in TISSUES:
        d = ek.load_donors(t); sa = pd.read_parquet(f"{R}/data/sample_{t}.parquet", columns=["donor_unit"]); ns = sa.donor_unit.isin(d.donor_unit).sum()
        for c, g in sorted(d.groupby("collection_name"), key=lambda x: -len(x[1])):
            rows.append((t.capitalize(), ek.short_name(c, 34) + ("$^\\dagger$" if "Tissue immune" in ek.short_name(c, 34) else ""), len(g), f"{g.age.mean():.1f}", f"{g.age.std():.1f}", f"{int(g.age.min())}--{int(g.age.max())}", assay_label(g.assay)))
    L = ["\\begin{table}[tbp]\\centering\\scriptsize", "\\caption{Primary cohort: collections, donors and age distribution (Census 2025-11-08). Brain is restricted to donors with $\\ge$50\\% cortical cells. $^\\dagger$The same 12 donors contribute to blood and lung. n.s.: chemistry version not specified. Source publications are listed in \\cref{tab:sources}.}\\label{tab:cohort}",
         "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{llrrrl>{\\raggedright\\arraybackslash}p{3.6cm}}\\toprule Tissue & Collection & Donors & Mean age & SD & Range & Assay(s)\\\\\\midrule"]
    last = None
    for r in rows:
        if last and r[0] != last: L.append("\\midrule")
        L.append(" & ".join([r[0] if r[0] != last else ""] + [str(x).replace("&", "\\&").replace("_", "\\_").replace("%", "\\%") for x in r[1:]]) + "\\\\"); last = r[0]
    L += ["\\bottomrule\\end{tabular}\\end{table}"]; open(f"{GEN}/table_cohort.tex", "w").write("\n".join(L))

def tab_main():
    L = ["\\begin{table}[tbp]\\centering\\scriptsize", "\\caption{Donor-level results under donor 5-fold (R1) and leave-one-collection-out (R2) evaluation. Skill is relative to the dataset prior B0 (negative = worse than predicting each collection's mean training age; under R2, the training mean). WC $\\rho$: within-held-out-collection Spearman correlation, random-effects pooled over collections with $\\ge$10 donors [95\\% CI]. Values in parentheses: BH-adjusted $q$ of the one-sided within-collection permutation test (200 permutations; minimum attainable $p=0.005$). MAE in years. In brain under R1, the composition and QC-only models both selected the largest penalty ($10^5$) in every fold, so their predictions are close to fold means and agree to the displayed precision.}\\label{tab:main}",
         "\\begin{tabular}{llrrrrrrl}\\toprule", "& & \\multicolumn{3}{c}{R1: donor 5-fold} & \\multicolumn{4}{c}{R2: leave-one-collection-out}\\\\\\cmidrule(lr){3-5}\\cmidrule(lr){6-9}",
         "Tissue & Features & MAE & $r$ & $R^2$ & MAE & $r$ & Skill & WC $\\rho$ [95\\% CI] ($q$)\\\\\\midrule"]
    for t in TISSUES:
        mt = met[met.tissue == t]; first = True
        b0 = mt[mt.regime == "R1"].r2_b0.iloc[0]
        for f in FEATS:
            a = mt[(mt.feature == f) & (mt.regime == "R1")]; b = mt[(mt.feature == f) & (mt.regime == "R2")]
            if not len(a) or not len(b): continue
            a, b = a.iloc[0], b.iloc[0]; q = perm[(perm.tissue == t) & (perm.feature == f)].q_bh
            qs = f" ({q.iloc[0]:.3f})" if len(q) and pd.notna(q.iloc[0]) else ""
            L.append(f"{t.capitalize() if first else ''} & {FN[f]} & {a.mae:.1f} & {a.r:.2f} & {a.r2:.2f} & {b.mae:.1f} & {b.r:.2f} & {b.skill_vs_b0:.2f} & {b.wc_rho_all:.2f} [{b.wc_lo_all:.2f}, {b.wc_hi_all:.2f}]{qs}\\\\"); first = False
        L.append(f" & \\textit{{Dataset prior B0}} & & & {b0:.2f} & & & 0 & --\\\\")
        if t != TISSUES[-1]: L.append("\\midrule")
    L += ["\\bottomrule\\end{tabular}\\end{table}"]; open(f"{GEN}/table_main.tex", "w").write(texnum("\n".join(L)))

def tab_sources():
    m = pd.read_csv(f"{R}/results/collection_dois.csv").set_index("collection_name").collection_doi
    rows = []
    for t in TISSUES:
        d = ek.load_donors(t)
        for c, g in sorted(d.groupby("collection_name"), key=lambda x: -len(x[1])):
            rows.append((t.capitalize(), ek.short_name(c, 40), m.get(c, "")))
    L = ["\\begin{table}[h]\\centering\\scriptsize", "\\caption{Source publications of the collections in the primary cohort (DOIs from the Census collection metadata).}\\label{tab:sources}",
         "\\begin{tabular}{lll}\\toprule Tissue & Collection & Publication DOI\\\\\\midrule"]
    last = None
    for r in rows:
        if last and r[0] != last: L.append("\\midrule")
        doi = r[2]; L.append(f"{r[0] if r[0] != last else ''} & {r[1].replace('&', chr(92) + '&')} & " + (f"\\href{{https://doi.org/{doi}}}{{\\texttt{{{doi}}}}}" if doi else "--") + "\\\\"); last = r[0]
    L += ["\\bottomrule\\end{tabular}\\end{table}"]; open(f"{GEN}/table_sources.tex", "w").write("\n".join(L))

tab_cohort(); tab_main(); tab_sources(); print("tables written")
