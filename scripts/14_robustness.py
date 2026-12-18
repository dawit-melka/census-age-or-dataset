"""Collect ablation (A1-A4) and robustness (Rb1-Rb7) results into one CSV and a LaTeX table.
Every entry is the R2 (leave-one-collection-out) within-collection rho pooled over collections with >=10 donors."""
import os, glob, pandas as pd
import re as _re
def texnum(s):
    """Typeset negatives with a true minus sign and print values that round to zero without a sign."""
    s = _re.sub(r"(?<![\w$\-.])-(0\.0+)(?![\d])", r"\1", s)
    return _re.sub(r"(?<![\w$\-{])-(\d)", r"\\ensuremath{-}\1", s)

R = "/home/user/aging-research"; GEN = f"{R}/paper/generated"; os.makedirs(GEN, exist_ok=True)
TAGS = [("main", "Primary analysis"),
        ("abl_overall", "A1: overall mean only (no per-class means)"),
        ("abl_k10", "A2: PCA $k=10$"), ("abl_k20", "A2: PCA $k=20$"), ("abl_kfull", "A2: no PCA truncation"),
        ("abl_allcells", "A3: pseudobulk from all cells"),
        ("abl_pluscomp", "A4: features + composition"),
        ("rb_allregions", "Rb1: brain, all regions"),
        ("rb_chspc", "Rb2: blood incl.\\ cHSPC collection"),
        ("rb_lt89", "Rb3: brain, donors $<$89 y"),
        ("rb_lgbm", "Rb4: LightGBM"),
        ("rb_no_ok_aida", "Rb5: blood without OneK1K, AIDA"),
        ("rb_age30", "Rb7: donors $\\ge$30 y")]
FEATS = ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "composition", "qc"]
HDR = ["scVI", "TF-S", "TF-E", "HVG", "Comp.", "QC"]
rows = []
for tag, _ in TAGS:
    for p in glob.glob(f"{R}/results/metrics/{tag}__*.csv"):
        d = pd.read_csv(p); d = d[d.regime == "R2"]; d["tag"] = tag; rows.append(d)
df = pd.concat(rows, ignore_index=True)
df = df.drop_duplicates(["tag", "tissue", "feature", "regime"], keep="last")
df[["tag", "tissue", "feature", "n", "n_collections", "mae", "r", "skill_vs_b0", "wc_rho_all", "wc_lo_all", "wc_hi_all", "wc_k_all"]].to_csv(
    f"{R}/results/metrics/robustness_summary.csv", index=False)
L = ["\\begin{table}[tbp]\\centering\\scriptsize",
     "\\caption{Ablations and robustness analyses. Entries are the within-held-out-collection Spearman $\\rho$ under leave-one-collection-out evaluation, "
     "random-effects pooled over collections with $\\ge$10 donors; -- = not applicable or not run. TF-S/TF-E: TranscriptFormer Sapiens/Exemplar. In A4 the QC column is QC plus composition; A4 was not run for HVG pseudobulk. A3 applies to pseudobulk only. Rb3 excludes all brain donors aged 89 or older.}\\label{tab:robust}",
     "\\begin{tabular}{ll" + "r" * len(FEATS) + "}\\toprule", "Tissue & Variant & " + " & ".join(HDR) + "\\\\\\midrule"]
for t in ["blood", "brain", "lung"]:
    first = True
    for tag, lab in TAGS:
        s = df[(df.tissue == t) & (df.tag == tag)]
        if not len(s): continue
        cells = []
        for f in FEATS:
            v = s[s.feature == f].wc_rho_all
            cells.append(f"{v.iloc[0]:.2f}" if len(v) and pd.notna(v.iloc[0]) else "--")
        L.append(f"{t.capitalize() if first else ''} & {lab} & " + " & ".join(cells) + "\\\\"); first = False
    if t != "lung": L.append("\\midrule")
L += ["\\bottomrule\\end{tabular}\\end{table}"]
open(f"{GEN}/table_robust.tex", "w").write(texnum("\n".join(L)))
print(df.pivot_table(index=["tissue", "tag"], columns="feature", values="wc_rho_all").round(2).to_string())
