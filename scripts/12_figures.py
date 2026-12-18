"""Paper figures (static PDF + PNG preview). Colour = feature family (validated palette slots 1-3); names on axes.
usage: python 12_figures.py
"""
import sys, os, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/aging-research/scripts")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import evalkit as ek

OUT = f"{ek.ROOT}/paper/figures"; os.makedirs(OUT, exist_ok=True)
TEXT, TEXT2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
FAM_COL = {"embedding": "#257de0", "expression": "#f47230", "baseline": "#00b894", "prior": "#9c9c9c"}
FEATS = [("scvi", "scVI", "embedding"), ("tf_sapiens", "TF-Sapiens", "embedding"), ("tf_exemplar", "TF-Exemplar", "embedding"),
         ("geneformer", "Geneformer", "embedding"), ("hvg", "HVG pseudobulk", "expression"), ("randproj", "Random proj.", "expression"),
         ("composition", "Composition", "baseline"), ("qc", "QC only", "baseline")]
MARK = {"scvi": "o", "tf_sapiens": "^", "tf_exemplar": "v", "geneformer": "P", "hvg": "s", "randproj": "X", "composition": "D", "qc": "h"}
FNAME = {f: n for f, n, _ in FEATS}; FFAM = {f: fam for f, _, fam in FEATS}
TISSUES = ["blood", "brain", "lung"]; TNAME = {"blood": "Blood", "brain": "Brain (cortex)", "lung": "Lung"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
                     "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 9, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42})

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.png", dpi=200, bbox_inches="tight"); plt.close(fig)

def short(c, n=34):
    return ek.short_name(c, n)

def metrics(tag="main"):
    out = []
    for t in TISSUES:
        p = f"{ek.ROOT}/results/metrics/{tag}__{t}.csv"
        if os.path.exists(p): out.append(pd.read_csv(p))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()

def feat_legend(fig, feats, ncol=7, y=-0.01):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=FAM_COL[FFAM[f]], marker=MARK[f], markersize=4.5, linewidth=1.3, markeredgecolor=SURF, markeredgewidth=0.5, label=FNAME[f]) for f in feats]
    fig.legend(handles=h, loc="lower center", ncol=ncol, fontsize=7, bbox_to_anchor=(0.5, y), handlelength=2.2)

def fam_legend(ax, fams=("embedding", "expression", "baseline"), loc="lower right"):
    from matplotlib.patches import Patch
    lab = {"embedding": "Census-hosted embedding", "expression": "Expression baseline", "baseline": "Composition / technical", "prior": "Dataset prior (B0)"}
    ax.legend(handles=[Patch(color=FAM_COL[f], label=lab[f]) for f in fams], loc=loc, fontsize=7)

# ---------------------------------------------------------------- Fig 1: cohort audit
def fig1():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.6), gridspec_kw={"width_ratios": [1, 1, 1]})
    eta = {}
    for ax, t in zip(axes, TISSUES):
        d = ek.load_donors(t); g = d.groupby("collection_name").age
        order = g.median().sort_values().index
        data = [d[d.collection_name == c].age.values for c in order]
        bp = ax.boxplot(data, vert=False, widths=0.6, patch_artist=True, showfliers=False,
                        medianprops=dict(color=TEXT, linewidth=1.2), whiskerprops=dict(color=TEXT2, linewidth=0.8),
                        capprops=dict(color=TEXT2, linewidth=0.8), boxprops=dict(linewidth=0))
        for b in bp["boxes"]: b.set_facecolor("#b6d5f8")
        for i, x in enumerate(data):
            ax.scatter(x, np.full(len(x), i + 1) + np.random.default_rng(i).uniform(-0.18, 0.18, len(x)), s=2, color="#1b64be", alpha=0.35, linewidths=0)
        ax.set_yticks(range(1, len(order) + 1)); ax.set_yticklabels([f"{short(c, 40)} (n={len(x)})" for c, x in zip(order, data)], fontsize=5.5)
        ss_b = ((g.transform("mean") - d.age.mean()) ** 2).sum(); ss_t = ((d.age - d.age.mean()) ** 2).sum(); eta[t] = ss_b / ss_t
        ax.set_title(f"{TNAME[t]}: {len(d)} donors, {d.collection_name.nunique()} collections\ncollection η² for age = {eta[t]:.2f}", fontsize=7.5)
        ax.set_xlabel("Donor age (years)"); ax.grid(axis="y", visible=False)
    fig.tight_layout(); save(fig, "fig1_cohort"); return eta

# ---------------------------------------------------------------- Fig 2: split-regime ladder
def fig2():
    m = metrics(); cell = pd.concat([pd.read_csv(f"{ek.ROOT}/results/metrics/cell__{t}.csv") for t in TISSUES if os.path.exists(f"{ek.ROOT}/results/metrics/cell__{t}.csv")])
    regs = ["R0", "R0g", "R1", "R2"]; xl = {"R0": "R0\ncell", "R0g": "R0g\ncell,\ngrouped", "R1": "R1\ndonor\n5-fold", "R2": "R2\nLOCO"}
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5.0), sharex=True)
    for j, t in enumerate(TISSUES):
        for i, (met, lab) in enumerate([("r", "Pooled Pearson r"), ("wc_rho_all", "Within-collection ρ (pooled)")]):
            ax = axes[i, j]; ax.axhline(0, color=TEXT2, linewidth=0.6)
            for f, name, fam in FEATS:
                ys = []
                for r in regs:
                    src = cell if r in ("R0", "R0g") else m
                    row = src[(src.tissue == t) & (src.feature == f) & (src.regime == r)]
                    ys.append(row[met].iloc[0] if len(row) else np.nan)
                ys = np.array(ys, float)
                if np.isfinite(ys).sum() == 0: continue
                ax.plot(range(4), ys, "-", marker=MARK[f], color=FAM_COL[fam], linewidth=1.3, markersize=4.5, alpha=0.9, markeredgecolor=SURF, markeredgewidth=0.5)
            ax.set_xticks(range(4)); ax.set_xticklabels([xl[r] for r in regs], fontsize=6)
            if j == 0: ax.set_ylabel(lab)
            if i == 0: ax.set_title(TNAME[t])
            ax.set_ylim(-0.7, 1.0)
    feat_legend(fig, ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "randproj", "composition", "qc"]); fig.tight_layout(rect=(0, 0.05, 1, 1)); save(fig, "fig2_ladder")

# ---------------------------------------------------------------- Fig 3: how much is dataset identity
def fig3():
    m = metrics()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True)
    for ax, t in zip(axes, TISSUES):
        mt = m[m.tissue == t]; feats = [f for f, _, _ in FEATS if f in set(mt.feature)]
        y = np.arange(len(feats))
        r1 = [mt[(mt.feature == f) & (mt.regime == "R1")].r2.iloc[0] for f in feats]
        b0 = mt[mt.regime == "R1"].r2_b0.iloc[0]; sk = [mt[(mt.feature == f) & (mt.regime == "R2")].skill_vs_b0.iloc[0] for f in feats]
        ax.barh(y + 0.2, r1, height=0.36, color=[FAM_COL[FFAM[f]] for f in feats], label="R² (donor 5-fold)")
        ax.barh(y - 0.2, sk, height=0.36, color=[FAM_COL[FFAM[f]] for f in feats], alpha=0.45, hatch="////", edgecolor=SURF, linewidth=0, label="Skill vs B0 (LOCO)")
        ax.axvline(b0, color=FAM_COL["prior"], linestyle="--", linewidth=1.2)
        ax.text(b0, -0.85, f" B0 R²={b0:.2f}", color=TEXT2, fontsize=6, va="center"); ax.set_ylim(-1.25, len(feats) - 0.45)
        ax.axvline(0, color=TEXT2, linewidth=0.6); ax.set_yticks(y); ax.set_yticklabels([FNAME[f] for f in feats]); ax.set_title(TNAME[t])
        ax.set_xlabel("R²  /  skill score"); ax.grid(axis="y", visible=False); ax.set_xlim(-1.0, 0.85)
    h, l = axes[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=2, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.07, 1, 1)); save(fig, "fig3_dataset_identity")

# ---------------------------------------------------------------- Fig 4: forest plot (primary endpoint)
def fig4():
    feats_main = ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "composition", "qc"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 4.2), gridspec_kw={"width_ratios": [1.15, 0.85, 0.8]})
    for ax, t in zip(axes, TISSUES):
        rows, ylab, y = [], [], 0
        cols = None
        for f in feats_main:
            p = f"{ek.ROOT}/results/oof/main/{t}__{f}__R2.parquet"
            if not os.path.exists(p): continue
            o = pd.read_parquet(p); wc = ek.within_collection(o.age.values, o.pred.values, o.collection.values, min_n=10)
            if cols is None: cols = wc.sort_values("n", ascending=False).collection.tolist()
            ma = ek.dersimonian_laird(wc.rho, wc.n)
            for c in cols:
                r = wc[wc.collection == c]
                if not len(r): continue
                n, rho = int(r.n.iloc[0]), r.rho.iloc[0]; z = np.arctanh(np.clip(rho, -.999, .999)); se = ek.spearman_se(n)
                ax.plot([np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)], [y, y], color=FAM_COL[FFAM[f]], linewidth=0.9, alpha=0.6)
                ax.scatter(rho, y, s=6 + n / 25, color=FAM_COL[FFAM[f]], alpha=0.6, linewidths=0)
                y += 1
            ax.fill([ma["lo"], ma["rho"], ma["hi"], ma["rho"]], [y, y + 0.45, y, y - 0.45], color=FAM_COL[FFAM[f]])
            ylab.append((y, f"{FNAME[f]}  {ma['rho']:.2f}")); y += 2
        ax.axvline(0, color=TEXT2, linewidth=0.7); ax.set_yticks([a for a, _ in ylab]); ax.set_yticklabels([b for _, b in ylab], fontsize=6.5)
        ax.invert_yaxis(); ax.set_xlim(-0.8, 1); ax.set_xlabel("Spearman ρ within held-out collection"); ax.set_title(TNAME[t]); ax.grid(axis="y", visible=False)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=FAM_COL[f], label=l) for f, l in [("embedding", "Census-hosted embedding"), ("expression", "Expression baseline"), ("baseline", "Composition / technical")]],
               loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.05, 1, 1)); save(fig, "fig4_forest")

# ---------------------------------------------------------------- Fig 5: within-collection probes at matched k
def fig5():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [3.2, 1, 1]}, sharey=True)
    for ax, ts in zip(axes, [["blood"], ["brain"], ["lung"]]):
        d = pd.concat([pd.read_csv(f"{ek.ROOT}/results/metrics/within_collection__{t}.csv") for t in ts]); d["k"] = d.k.fillna(0).astype(int)
        cols = d.groupby("collection").n.first().sort_values(ascending=False).index.tolist()
        feats = [f for f in ["scvi", "tf_sapiens", "tf_exemplar", "hvg", "composition", "qc"] if f in set(d.feature)]
        w = 0.8 / len(feats)
        for i, f in enumerate(feats):
            kk = 50 if f in ("scvi", "tf_sapiens", "tf_exemplar", "hvg") else 0
            s = d[(d.feature == f) & (d.k == kk)].groupby("collection").rho.agg(["mean", "std"]).reindex(cols)
            x = np.arange(len(cols)) + (i - (len(feats) - 1) / 2) * w
            ax.bar(x, s["mean"], width=w * 0.92, color=FAM_COL[FFAM[f]], alpha=1.0 if FFAM[f] != "baseline" else 0.75)
            ax.errorbar(x, s["mean"], yerr=s["std"], fmt="none", ecolor=TEXT2, elinewidth=0.6, capsize=0)
            for xi, v in zip(x, s["mean"]):
                if np.isfinite(v): ax.text(xi, -0.04, {"scvi": "scVI", "tf_sapiens": "TF-S", "tf_exemplar": "TF-E", "hvg": "HVG", "composition": "Comp.", "qc": "QC"}[f], rotation=90, fontsize=5.5, ha="center", va="top", color=TEXT2)
        n = d.groupby("collection").n.first()
        ax.set_xticks(np.arange(len(cols))); ax.set_xticklabels([f"{short(c, 26)}\n(n={n[c]})" for c in cols], fontsize=5.5)
        ax.tick_params(axis="x", pad=22, length=0); ax.set_ylim(-0.05, 0.95); ax.set_ylabel("Within-collection ρ (5-fold CV)")
        ax.set_title({"blood": "Blood", "brain": "Brain (cortex)", "lung": "Lung"}[ts[0]]); ax.grid(axis="x", visible=False)
        if ts != ["blood"]: ax.set_ylabel("")
    fam_legend(axes[0], loc="upper right"); fig.tight_layout(); save(fig, "fig5_within_collection")

# ---------------------------------------------------------------- Fig 6: transfer + learning curve
def fig6():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    tr = pd.read_csv(f"{ek.ROOT}/results/metrics/transfer__blood.csv")
    ax = axes[0]; feats = [f for f, _, _ in FEATS if f in set(tr.feature)]; y = np.arange(len(feats))
    for k, (src, tgt) in enumerate([("OneK1K", "AIDA"), ("AIDA", "OneK1K")]):
        s = tr[(tr.source == src) & (tr.target == tgt)].set_index("feature").reindex(feats)
        off = 0.2 if k == 0 else -0.2
        ax.scatter(s.mae, y + off, color=[FAM_COL[FFAM[f]] for f in feats], s=22, marker="o" if k == 0 else "s", zorder=3)
        ax.scatter(s.mae_recal, y + off, facecolors="none", edgecolors=[FAM_COL[FFAM[f]] for f in feats], s=22, marker="o" if k == 0 else "s", zorder=3)
        for yi, a, b in zip(y + off, s.mae, s.mae_recal): ax.plot([b, a], [yi, yi], color=GRID, linewidth=1.5, zorder=1)
    nullp = f"{ek.ROOT}/results/metrics/supp_transfer_null.csv"
    if os.path.exists(nullp):
        nl = pd.read_csv(nullp)
        for _, r in nl.iterrows():
            ax.axvline(r.mae_null_recal, color=TEXT2, linewidth=0.8, linestyle=":" if r.source == "OneK1K" else "--", zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([FNAME[f] for f in feats]); ax.set_xlabel("MAE in target cohort (years)")
    ax.set_title("a  Cross-cohort transfer (blood, ages 21–77)", loc="left"); ax.grid(axis="y", visible=False)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=TEXT2, label="OneK1K → AIDA"), Line2D([], [], marker="s", ls="", color=TEXT2, label="AIDA → OneK1K"),
                       Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor=TEXT2, label="after 10% recalibration"),
                       Line2D([], [], color=TEXT2, ls=":", lw=0.8, label="null recal. (AIDA)"), Line2D([], [], color=TEXT2, ls="--", lw=0.8, label="null recal. (OneK1K)")], fontsize=6, loc="upper center", bbox_to_anchor=(0.45, -0.24), ncol=3)
    ax = axes[1]
    for t, ls in [("blood", "-"), ("brain", "--")]:
        p = f"{ek.ROOT}/results/metrics/learning_curve__{t}.csv"
        if not os.path.exists(p): continue
        lc = pd.read_csv(p)
        for f in lc.feature.unique():
            g = lc[lc.feature == f].copy(); g["n"] = g.n_train.replace("all", np.nan).astype(float)
            full = g[g.n_train.astype(str) == "all"].wc_rho_all.mean(); s = g.dropna(subset=["n"]).groupby("n").wc_rho_all.agg(["mean", "std"])
            s = s[s["std"] > 0]  # drop sizes at or above the smallest training fold (identical to the full fit)
            mk = {"scvi": "o", "tf_sapiens": "^", "tf_exemplar": "v", "hvg": "s", "composition": "D"}.get(f, "o")
            ax.plot(s.index, s["mean"], ls, color=FAM_COL[FFAM[f]], marker=mk, markersize=3.5, linewidth=1.3, markeredgecolor=SURF, markeredgewidth=0.4, label=FNAME[f] if t == "blood" else None)
            ax.fill_between(s.index, s["mean"] - s["std"], s["mean"] + s["std"], color=FAM_COL[FFAM[f]], alpha=0.12, linewidth=0)
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter, NullLocator
    ax.set_xscale("log"); ax.xaxis.set_major_locator(FixedLocator([25, 50, 100, 200, 400, 800])); ax.xaxis.set_major_formatter(FixedFormatter(["25", "50", "100", "200", "400", "800"]))
    ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Training donors (LOCO)"); ax.set_ylabel("Within-collection ρ"); ax.set_title("b  Data efficiency", loc="left"); ax.set_ylim(-0.3, 0.7)
    from matplotlib.lines import Line2D as _L
    hh, ll = ax.get_legend_handles_labels()
    hh += [_L([], [], color=TEXT2, ls="-", lw=1.2), _L([], [], color=TEXT2, ls="--", lw=1.2)]; ll += ["blood", "brain"]
    ax.legend(hh, ll, fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.24), frameon=False)
    fig.tight_layout(); save(fig, "fig6_transfer_learning")

if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    for w in which:
        try:
            r = globals()[f"fig{w}"](); print(f"fig{w} ok", r if r is not None else "")
        except Exception as e:
            print(f"fig{w} FAILED: {type(e).__name__}: {e}")
