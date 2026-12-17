"""Leakage and metric sanity tests for evalkit (run: python -m pytest -q tests)."""
import sys, numpy as np, pandas as pd, pytest
sys.path.insert(0, "/home/user/aging-research/scripts")
import evalkit as ek

RNG = np.random.default_rng(0)


def synth(n_col=8, n_per=60, signal=0.0, offset_sd=12.0, d=40):
    """Collections with different mean ages. Features = collection fingerprint + `signal` * age + noise."""
    cols, ages, X = [], [], []
    fp = RNG.normal(size=(n_col, d))
    for c in range(n_col):
        mu = 50 + RNG.normal(0, offset_sd)
        a = np.clip(RNG.normal(mu, 10, n_per), 20, 95)
        x = fp[c] * 3 + RNG.normal(size=(n_per, d))
        x[:, 0] += signal * (a - 50) / 10
        cols += [f"c{c}"] * n_per; ages.append(a); X.append(x)
    return np.vstack(X), np.concatenate(ages), np.array(cols)


def test_splits_disjoint_and_complete():
    _, y, col = synth()
    for splits in (ek.splits_donor_kfold(col), ek.splits_loco(col)):
        seen = np.zeros(len(y), int)
        for tr, te in splits:
            assert len(np.intersect1d(tr, te)) == 0
            seen[te] += 1
        assert (seen == 1).all()
    for tr, te in ek.splits_loco(col):
        assert len(set(col[te])) == 1 and set(col[te]).isdisjoint(set(col[tr]))


def test_preproc_fits_on_train_rows_only():
    """Poison the test rows: fitted parameters and train-row predictions must be unchanged."""
    X, y, col = synth()
    tr, te = ek.splits_loco(col)[0]
    p1 = ek.fit_predict_ridge(X, y, col, tr, tr[:5], lambda: ek.Preproc("pca", k=10))
    Xp = X.copy(); Xp[te] = 1e6
    p2 = ek.fit_predict_ridge(Xp, y, col, tr, tr[:5], lambda: ek.Preproc("pca", k=10))
    assert np.allclose(p1, p2)
    # HVG path on count-like data
    C = RNG.poisson(5, size=(len(y), 300)).astype(float)
    q1 = ek.fit_predict_ridge(C, y, col, tr, tr[:5], lambda: ek.Preproc("hvg_pca", k=10, n_hvg=100))
    Cp = C.copy(); Cp[te] = RNG.poisson(500, size=(len(te), 300))
    q2 = ek.fit_predict_ridge(Cp, y, col, tr, tr[:5], lambda: ek.Preproc("hvg_pca", k=10, n_hvg=100))
    assert np.allclose(q1, q2)


def test_imputation_uses_training_means():
    X = np.array([[1.0, np.nan], [3.0, 2.0], [np.nan, 4.0], [100.0, 100.0]])
    pre = ek.Preproc("scale").fit(X[:3])
    assert np.allclose(pre.impute_, [2.0, 3.0])


def test_dataset_prior_loco_is_global_mean():
    _, y, col = synth()
    tr, te = ek.splits_loco(col)[0]
    assert np.allclose(ek.dataset_prior_predict(y, col, tr, te), y[tr].mean())


def test_offset_only_features_give_no_within_collection_signal():
    """Features encode collection identity only -> pooled r can look fine, within-collection rho ~ 0."""
    X, y, col = synth(signal=0.0)
    oof, b0 = ek.run_cv(X, y, col, ek.splits_donor_kfold(col), lambda: ek.Preproc("pca", k=10))
    m = ek.metrics(y, oof, b0, col)
    assert m["r"] > 0.4                      # inflated pooled correlation from offsets
    assert abs(m["wc_rho_all"]) < 0.15       # offset-immune metric is ~0
    oof2, b02 = ek.run_cv(X, y, col, ek.splits_loco(col), lambda: ek.Preproc("pca", k=10))
    assert abs(ek.metrics(y, oof2, b02, col)["wc_rho_all"]) < 0.15


def test_real_signal_is_recovered_under_loco():
    X, y, col = synth(signal=3.0)
    oof, b0 = ek.run_cv(X, y, col, ek.splits_loco(col), lambda: ek.Preproc("pca", k=10))
    m = ek.metrics(y, oof, b0, col)
    assert m["wc_rho_all"] > 0.6 and m["wc_lo_all"] > 0.4


def test_dersimonian_laird_basic():
    r = ek.dersimonian_laird([0.5, 0.5, 0.5], [100, 100, 100])
    assert abs(r["rho"] - 0.5) < 1e-6 and r["tau2"] == 0 and r["lo"] < 0.5 < r["hi"]
    het = ek.dersimonian_laird([0.1, 0.8], [200, 200])
    assert het["tau2"] > 0 and het["I2"] > 0.5


def test_ridge_path_matches_sklearn():
    from sklearn.linear_model import Ridge
    X, y, _ = synth()
    mu, sd = X[:300].mean(0), X[:300].std(0)
    ref = Ridge(alpha=10.0).fit((X[:300] - mu) / sd, y[:300]).predict((X[300:] - mu) / sd)
    ours = ek._ridge_path(X[:300], y[:300], X[300:], [10.0])[:, 0]
    assert np.allclose(ref, ours, atol=1e-6)
