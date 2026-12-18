"""Evaluation toolkit for the pre-registered analysis (see ANALYSIS_PLAN.md).

Design rule: every fitted transformation (imputation, HVG selection, scaling, PCA, projection,
dataset-prior means) is fitted on training rows only. `Preproc.fit` only ever receives X[train].
"""
from __future__ import annotations
import numpy as np, pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.random_projection import GaussianRandomProjection
from sklearn.model_selection import StratifiedKFold, GroupKFold, KFold

ROOT = "/home/user/aging-research"
ALPHAS = np.logspace(-2, 5, 15)
SEED = 20261217


# ----------------------------------------------------------------------------- donors / cohorts
def load_donors(tissue: str, primary: bool = True, cortex_only: bool = True) -> pd.DataFrame:
    d = pd.read_parquet(f"{ROOT}/data/donors_{tissue}.parquet")
    if primary:
        d = d[d.primary]
    if tissue == "brain" and cortex_only:
        d = d[d.frac_cortex_cells >= 0.5]
    return d.reset_index(drop=True)


# ----------------------------------------------------------------------------- raw feature blocks
def _region_filter(keys: np.ndarray, tissue: str, cortex_only: bool):
    """Brain group keys are 'coarse|ctx' / 'coarse|nonctx'. Return (mask, stripped_coarse)."""
    keys = np.asarray(keys).astype(str)
    if tissue != "brain":
        return np.ones(len(keys), bool), keys
    region = np.array([k.rsplit("|", 1)[1] for k in keys])
    base = np.array([k.rsplit("|", 1)[0] for k in keys])
    return ((region == "ctx") if cortex_only else np.ones(len(keys), bool)), base


def embedding_blocks(emb: str, tissue: str, donors: pd.DataFrame, cortex_only: bool = True, min_cells: int = 1):
    """Returns dict: overall (n,D), per_type (n,T,D) with NaN for missing, counts (n,T), types (T,)."""
    z = np.load(f"{ROOT}/features/emb_{emb}_{tissue}.npz", allow_pickle=False)
    mask, base = _region_filter(z["coarse"], tissue, cortex_only)
    du = z["donor_unit"][mask]; base = base[mask]; S = z["sums"][mask].astype(np.float64); C = z["counts"][mask]
    types = np.array(sorted(set(base)))
    didx = {u: i for i, u in enumerate(donors.donor_unit)}; tidx = {t: j for j, t in enumerate(types)}
    n, T, D = len(donors), len(types), S.shape[1]
    sums = np.zeros((n, T, D)); cnt = np.zeros((n, T))
    for u, t, s, c in zip(du, base, S, C):
        i = didx.get(u)
        if i is not None:
            sums[i, tidx[t]] += s; cnt[i, tidx[t]] += c
    with np.errstate(invalid="ignore", divide="ignore"):
        per_type = sums / cnt[:, :, None]
        overall = sums.sum(1) / cnt.sum(1)[:, None]
    per_type[cnt < min_cells] = np.nan
    return dict(overall=overall, per_type=per_type, counts=cnt, types=types)


def embedding_matrix(blocks, per_type: bool = True):
    """Concatenate [overall | per-type means (NaN when missing) | missing indicators]."""
    parts = [blocks["overall"]]
    if per_type:
        n, T, D = blocks["per_type"].shape
        parts.append(blocks["per_type"].reshape(n, T * D))
        parts.append(np.isnan(blocks["per_type"][:, :, 0]).astype(float))
    return np.hstack(parts)


def pseudobulk_counts(tissue: str, donors: pd.DataFrame, which: str = "sum_sampled", cortex_only: bool = True):
    z = np.load(f"{ROOT}/features/pseudobulk_{tissue}.npz", allow_pickle=False)
    units = z["donor_unit"].astype(str); M = z[which].astype(np.float64)
    if tissue == "brain":
        reg = np.array([u.rsplit("|", 1)[1] for u in units]); base = np.array([u.rsplit("|", 1)[0] for u in units])
        keep = (reg == "ctx") if cortex_only else np.ones(len(units), bool)
        df = pd.DataFrame(M[keep]); df["u"] = base[keep]; M2 = df.groupby("u").sum()
    else:
        M2 = pd.DataFrame(M, index=units)
    return M2.reindex(donors.donor_unit).fillna(0).values, z["gene_name"].astype(str)


def composition_matrix(tissue: str, donors: pd.DataFrame, pseudocount: float = 0.5):
    comp = pd.read_parquet(f"{ROOT}/data/composition_{tissue}.parquet")
    comp = comp.drop(columns=[c for c in comp.columns if c in ("other", "exclude_platelet_ery")])
    C = comp.reindex(donors.donor_unit).fillna(0).values.astype(float) + pseudocount
    L = np.log(C / C.sum(1, keepdims=True))
    return L - L.mean(1, keepdims=True), list(comp.columns)


def qc_matrix(tissue: str, donors: pd.DataFrame):
    s = pd.read_parquet(f"{ROOT}/data/sample_{tissue}.parquet",
                        columns=["donor_unit", "raw_sum", "nnz", "n_measured_vars", "assay", "suspension_type"])
    s = s[s.donor_unit.isin(donors.donor_unit)]
    num = s.assign(lraw=np.log1p(s.raw_sum), lnnz=np.log1p(s.nnz)).groupby("donor_unit")[["lraw", "lnnz", "n_measured_vars"]].median()
    num = num.reindex(donors.donor_unit)
    oh = pd.get_dummies(donors[["assay", "suspension_type"]].astype(str)).astype(float)
    X = np.hstack([num.values, oh.values])
    return np.nan_to_num(X, nan=np.nanmedian(num.values)), list(num.columns) + list(oh.columns)


# ----------------------------------------------------------------------------- fold-internal preprocessing
class Preproc:
    """kind in {'pca','hvg_pca','hvg_rp','scale'}. Fit only on training rows."""

    def __init__(self, kind: str, k: int | None = 50, n_hvg: int = 2000, seed: int = SEED):
        self.kind, self.k, self.n_hvg, self.seed = kind, k, n_hvg, seed

    @staticmethod
    def _logcpm(counts):
        lib = counts.sum(1, keepdims=True); lib[lib == 0] = 1
        return np.log1p(counts / lib * 1e6)

    def fit(self, X):
        X = np.asarray(X, float)
        if self.kind.startswith("hvg"):
            L = self._logcpm(X)
            expressed = (np.expm1(L).mean(0) >= 1.0)
            var = np.where(expressed, L.var(0), -np.inf)
            self.genes_ = np.argsort(var)[::-1][: self.n_hvg]
            Z = L[:, self.genes_]
        else:
            self.impute_ = np.nanmean(X, 0); self.impute_[np.isnan(self.impute_)] = 0.0
            Z = np.where(np.isnan(X), self.impute_, X)
        self.mu_ = Z.mean(0); self.sd_ = Z.std(0); self.sd_[self.sd_ < 1e-8] = 1.0
        Z = (Z - self.mu_) / self.sd_
        if self.kind in ("pca", "hvg_pca") and self.k is not None and self.k < min(Z.shape):
            self.pca_ = PCA(n_components=self.k, svd_solver="randomized", random_state=self.seed).fit(Z)
        elif self.kind == "hvg_rp":
            self.rp_ = GaussianRandomProjection(n_components=self.k, random_state=self.seed).fit(Z)
        return self

    def transform(self, X):
        X = np.asarray(X, float)
        if self.kind.startswith("hvg"):
            Z = self._logcpm(X)[:, self.genes_]
        else:
            Z = np.where(np.isnan(X), self.impute_, X)
        Z = (Z - self.mu_) / self.sd_
        if hasattr(self, "pca_"):
            Z = self.pca_.transform(Z)
        elif hasattr(self, "rp_"):
            Z = self.rp_.transform(Z)  # column scaling happens inside _ridge_path, fitted on train rows
        return Z


# ----------------------------------------------------------------------------- ridge with inner-CV alpha
def _ridge_path(Ztr, ytr, Zte, alphas):
    """Predictions on Zte for every alpha (closed form via SVD). Columns standardised on train."""
    mu, sd = Ztr.mean(0), Ztr.std(0); sd[sd < 1e-8] = 1.0
    A = (Ztr - mu) / sd; B = (Zte - mu) / sd; ym = ytr.mean()
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    Uty = U.T @ (ytr - ym)
    BV = B @ Vt.T
    return np.stack([BV @ (s / (s ** 2 + a) * Uty) + ym for a in alphas], 1)  # (n_te, n_alpha)


def inner_splits(groups_tr, n_splits=5, seed=SEED):
    g = np.asarray(groups_tr)
    if len(np.unique(g)) >= 3:
        k = min(n_splits, len(np.unique(g)))
        return list(GroupKFold(n_splits=k).split(np.zeros(len(g)), groups=g))
    return list(KFold(n_splits=n_splits, shuffle=True, random_state=seed).split(np.zeros(len(g))))


def fit_predict_ridge(X, y, groups, train, test, make_pre, alphas=ALPHAS, return_alpha=False, fixed_alpha=None):
    """Fit preprocessing + ridge on `train` only; alpha by inner CV over training groups."""
    Xtr, ytr, gtr = X[train], y[train], np.asarray(groups)[train]
    if fixed_alpha is None:
        err = np.zeros(len(alphas));
        for itr, iva in inner_splits(gtr):
            pre = make_pre().fit(Xtr[itr])
            P = _ridge_path(pre.transform(Xtr[itr]), ytr[itr], pre.transform(Xtr[iva]), alphas)
            err += np.abs(P - ytr[iva][:, None]).sum(0)
        a = alphas[int(np.argmin(err))]
    else:
        a = fixed_alpha
    pre = make_pre().fit(Xtr)
    pred = _ridge_path(pre.transform(Xtr), ytr, pre.transform(X[test]), [a])[:, 0]
    return (pred, a) if return_alpha else pred


def dataset_prior_predict(y, collections, train, test):
    """B0: mean training age of the donor's collection; global training mean if unseen."""
    col = np.asarray(collections); m = pd.Series(y[train]).groupby(col[train]).mean()
    return np.array([m.get(c, y[train].mean()) for c in col[test]])


# ----------------------------------------------------------------------------- split regimes
def splits_donor_kfold(collections, n_splits=5, seed=SEED):
    col = np.asarray(collections)
    return list(StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(np.zeros(len(col)), col))


def splits_loco(collections):
    col = np.asarray(collections)
    return [(np.where(col != c)[0], np.where(col == c)[0]) for c in sorted(set(col))]


def run_cv(X, y, collections, splits, make_pre, model="ridge", lgb_params=None, record=None):
    """Out-of-fold predictions. `record` (list) receives (train_idx, test_idx, alpha) per fold for audit/tests."""
    y = np.asarray(y, float); oof = np.full(len(y), np.nan); b0 = np.full(len(y), np.nan)
    for tr, te in splits:
        assert len(np.intersect1d(tr, te)) == 0
        if model == "ridge":
            p, a = fit_predict_ridge(X, y, collections, tr, te, make_pre, return_alpha=True)
        elif model == "lgbm":
            import lightgbm as lgb
            pre = make_pre().fit(X[tr]); a = None
            m = lgb.LGBMRegressor(**(lgb_params or dict(n_estimators=500, learning_rate=0.03, num_leaves=15, min_child_samples=10,
                                   subsample=0.8, subsample_freq=1, colsample_bytree=0.5, random_state=SEED, verbose=-1, n_jobs=2)))
            p = m.fit(pre.transform(X[tr]), y[tr]).predict(pre.transform(X[te]))
        else:
            raise ValueError(model)
        oof[te] = p; b0[te] = dataset_prior_predict(y, collections, tr, te)
        if record is not None: record.append((tr, te, a))
    return oof, b0


# ----------------------------------------------------------------------------- metrics
def spearman_se(n):  # Fieller et al. approximation for Fisher-z of Spearman rho
    return np.sqrt(1.06 / (n - 3))


def dersimonian_laird(rhos, ns, se_fn=spearman_se):
    rhos, ns = np.asarray(rhos, float), np.asarray(ns, float)
    ok = np.isfinite(rhos) & (ns > 3)
    if ok.sum() == 0: return dict(rho=np.nan, lo=np.nan, hi=np.nan, tau2=np.nan, k=0, p=np.nan, I2=np.nan)
    z = np.arctanh(np.clip(rhos[ok], -0.999, 0.999)); v = se_fn(ns[ok]) ** 2; w = 1 / v
    zf = (w * z).sum() / w.sum(); Q = (w * (z - zf) ** 2).sum(); k = ok.sum()
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0
    ws = 1 / (v + tau2); zr = (ws * z).sum() / ws.sum(); se = np.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return dict(rho=float(np.tanh(zr)), lo=float(np.tanh(zr - 1.96 * se)), hi=float(np.tanh(zr + 1.96 * se)),
                tau2=float(tau2), k=int(k), p=float(2 * stats.norm.sf(abs(zr / se))), I2=float(I2))


def within_collection(y, pred, collections, min_n=10):
    rows = []
    for c in sorted(set(collections)):
        m = np.asarray(collections) == c
        if m.sum() >= min_n and np.std(pred[m]) > 0:
            rows.append((c, int(m.sum()), stats.spearmanr(y[m], pred[m])[0]))
        elif m.sum() >= min_n:
            rows.append((c, int(m.sum()), 0.0))
    return pd.DataFrame(rows, columns=["collection", "n", "rho"])


def metrics(y, pred, b0, collections, big=40, small=10):
    y, pred, b0 = map(lambda a: np.asarray(a, float), (y, pred, b0))
    err = pred - y; sse = (err ** 2).sum(); sse0 = ((b0 - y) ** 2).sum(); sst = ((y - y.mean()) ** 2).sum()
    wc = within_collection(y, pred, collections, min_n=small)
    big_ma = dersimonian_laird(wc[wc.n >= big].rho, wc[wc.n >= big].n)
    small_ma = dersimonian_laird(wc[(wc.n >= small) & (wc.n < big)].rho, wc[(wc.n >= small) & (wc.n < big)].n)
    all_ma = dersimonian_laird(wc.rho, wc.n)
    slope = np.polyfit(y, pred, 1)[0]
    return dict(n=len(y), mae=float(np.abs(err).mean()), rmse=float(np.sqrt((err ** 2).mean())),
                r=float(stats.pearsonr(y, pred)[0]) if np.std(pred) > 0 else 0.0,
                rho=float(stats.spearmanr(y, pred)[0]) if np.std(pred) > 0 else 0.0,
                r2=float(1 - sse / sst), r2_b0=float(1 - sse0 / sst), skill_vs_b0=float(1 - sse / sse0) if sse0 > 0 else np.nan,
                wc_rho_big=big_ma["rho"], wc_lo_big=big_ma["lo"], wc_hi_big=big_ma["hi"], wc_k_big=big_ma["k"], wc_I2_big=big_ma["I2"],
                wc_rho_small=small_ma["rho"], wc_lo_small=small_ma["lo"], wc_hi_small=small_ma["hi"], wc_k_small=small_ma["k"],
                wc_rho_all=all_ma["rho"], wc_lo_all=all_ma["lo"], wc_hi_all=all_ma["hi"], wc_k_all=all_ma["k"],
                calib_slope=float(slope), gap_age_corr=float(stats.pearsonr(y, err)[0]))


def bootstrap_ci(y, pred, b0, collections, stat, n_boot=1000, seed=SEED):
    """Donor bootstrap stratified by collection (OOF predictions fixed)."""
    rng = np.random.default_rng(seed); col = np.asarray(collections); idx_by = [np.where(col == c)[0] for c in sorted(set(col))]
    vals = []
    for _ in range(n_boot):
        ii = np.concatenate([rng.choice(ix, len(ix), replace=True) for ix in idx_by])
        vals.append(stat(y[ii], pred[ii], b0[ii], col[ii]))
    return np.nanpercentile(vals, [2.5, 97.5])


# ----------------------------------------------------------------------------- shared feature builder
def build_features(tissue, donors, feat, per_type=True, cortex_only=True, k=50, pb_which="sum_sampled"):
    """Return (X, valid_mask, make_pre) for a feature set name."""
    kk = None if (k is None or k <= 0) else k
    if feat in ("scvi", "tf_sapiens", "tf_exemplar", "geneformer"):
        b = embedding_blocks(feat, tissue, donors, cortex_only=cortex_only)
        return embedding_matrix(b, per_type=per_type), np.isfinite(b["overall"]).all(1), (lambda: Preproc("pca", k=kk))
    if feat in ("hvg", "randproj"):
        X, _ = pseudobulk_counts(tissue, donors, which=pb_which, cortex_only=cortex_only)
        mk = (lambda: Preproc("hvg_pca", k=kk)) if feat == "hvg" else (lambda: Preproc("hvg_rp", k=50))
        return X, X.sum(1) > 0, mk
    if feat == "composition":
        X, _ = composition_matrix(tissue, donors); return X, np.ones(len(donors), bool), (lambda: Preproc("scale", k=None))
    if feat == "qc":
        X, _ = qc_matrix(tissue, donors); return X, np.ones(len(donors), bool), (lambda: Preproc("scale", k=None))
    raise ValueError(feat)


# ----------------------------------------------------------------------------- short collection names (figures/tables)
SHORT = {
    "Single-cell eQTL mapping identifies cell type specific genetic control of autoimmune disease": "OneK1K",
    "Asian Immune Diversity Atlas (AIDA)": "AIDA",
    "Single-cell RNA-seq reveals the cell-type-specific molecular and genetic associations to lupus": "Lupus cohort (controls)",
    "Multi-omic profiling reveals age-related immune dynamics in healthy adults": "Sound Life",
    "COVID-19 immune features revealed by a large-scale single-cell transcriptome atlas": "COVID-19 atlas (controls)",
    "Time-resolved Systems Immunology Reveals a Late Juncture Linked to Fatal COVID-19": "COVID-19 time-resolved (controls)",
    "Multimodal profiling reveals tissue-directed signatures of human immune cells altered with age": "Tissue immune multimodal",
    "Single-cell multi-omics analysis of the immune response in COVID-19": "COVID-19 multi-omics (controls)",
    "Single-cell Atlas of common variable immunodeficiency shows germinal center-associated epigenetic dysregulation in B-cell responses": "CVID atlas (controls)",
    "Tabula Sapiens": "Tabula Sapiens",
    "Human circulating hematopoietic stem and progenitor cells in aging, cytopenia and MDS": "cHSPC (CD34+)",
    "Population-scale cross-disorder atlas of the human prefrontal cortex at single-cell resolution": "PsychAD",
    "SEA-AD: Seattle Alzheimer’s Disease Brain Cell Atlas": "SEA-AD",
    "A multi-region single nucleus transcriptomic atlas of Parkinson’s disease": "PD multi-region",
    "Brain matters: Unveiling the Distinct Contributions of Region, Age, and Sex to Glia diversity and CNS Function": "Brain glia diversity",
    "Molecular Signatures of Resilience to Alzheimer’s Disease in Neocortical Layer 4 Neurons": "AD resilience L4",
    "Single-cell analysis of prenatal and postnatal human cortical development": "Cortical development",
    "Cortical brain samples from C9-ALS, C9-ALS/FTD, C9-FTD patients and age matched controls": "C9-ALS/FTD (controls)",
    "Neuron type-specific effects of human aging and sex on DNA methylation and transcription": "Neuron aging & sex",
    "The integrated Human Lung Cell Atlas": "HLCA",
    "Single-cell RNA-seq analysis of Interstitial Lung Disease (ILD) subtypes": "ILD subtypes (controls)",
    "Human CellCards Multi-Study CellRef 1.0 Atlas": "LungMAP CellRef",
    "SARS-CoV-2 receptor ACE2 and TMPRSS2 are primarily expressed in bronchial transient secretory cells": "Bronchial ACE2 study",
    "Ischemia Reperfusion Responses in Human Lung Transplants at the Single Cell Resolution": "Lung transplant IRI",
}
def short_name(c, n=30):
    s = SHORT.get(c, c)
    return s if len(s) <= n else s[:n - 1] + "…"
