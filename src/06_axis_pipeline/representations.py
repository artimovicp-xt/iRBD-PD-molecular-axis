"""representations.py — the six alternative molecular-state representations.

RECONSTRUCTED component: the original s02_axis.py was not archived. This
implementation follows the archived methods documentation (reports/methods.md)
and reproduces the documented hyperparameter grids. The elastic-net logit
representation delegates to the ORIGINAL panel_lib implementation (fit_en_axis)
wherever possible. Verified against archived fold diagnostics — see
verification_manifest.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC
from sklearn.decomposition import PCA
from sklearn.model_selection import StratifiedKFold

import panel_lib as pl

# Documentation anchors (reports/methods.md):
#   A. Elastic net (saga; C x l1_ratio grid; inner 4-fold CV)  -> panel_lib.fit_en_axis
#   B. Supervised PCA: |t| screen top-25/50/75%, components 1-5 by inner point-biserial
#   C. NMF (sensitivity only): non-negative branch, top-5,000 variable genes,
#      k in {2,3} by half-split Hungarian-matched cosine stability
#   D. Sparse PLS: NIPALS, soft-thresholded; n_comp {1,2} x lambda quantiles {0.90,0.95,0.99}
#   E. Unsupervised PCA: top-5 components by inner point-biserial
#   F. Linear SVM (LinearSVC, C grid)

def _point_biserial(score, y):
    return stats.pointbiserialr(np.asarray(y), np.asarray(score)).statistic

def _inner_folds(y, n=4, seed=pl.SEED):
    return list(StratifiedKFold(n_splits=n, shuffle=True, random_state=seed).split(
        np.zeros(len(y)), y))

# ---------------- supervised PCA ----------------
def spca_scores(Ztr, ytr, Zte, screen, component, seed=pl.SEED):
    Ztr = pd.DataFrame(Ztr); Zte = pd.DataFrame(Zte)
    # vectorised two-sample t-statistics (identical to per-column ttest_ind)
    t = pd.Series(np.abs(stats.ttest_ind(Ztr[ytr == 1], Ztr[ytr == 0], axis=0).statistic),
                  index=Ztr.columns)
    top = int(np.ceil(screen * Ztr.shape[1]))
    genes = t.sort_values(ascending=False).index[:top]
    A, B = Ztr[genes].values, Zte[genes].values
    pca = PCA(n_components=max(component, 1), random_state=seed).fit(A)
    s_tr, s_te = pca.transform(A)[:, component - 1], pca.transform(B)[:, component - 1]
    if _point_biserial(s_tr, ytr) < 0:
        s_tr, s_te = -s_tr, -s_te
    return s_te

def spca_select(Ztr, ytr, seed=pl.SEED):
    best, best_abs = None, -np.inf
    for screen in (0.25, 0.5, 0.75):
        for comp in range(1, 6):
            # inner point-biserial of the training representation
            s = spca_scores(Ztr, ytr, Ztr, screen, comp, seed=seed)
            v = abs(_point_biserial(s, ytr))
            if v > best_abs:
                best, best_abs = (screen, comp), v
    return best

# ---------------- unsupervised PCA ----------------
def upca_scores(Ztr, ytr, Zte, component, seed=pl.SEED):
    pca = PCA(n_components=5, random_state=seed).fit(Ztr)
    s_tr, s_te = pca.transform(Ztr)[:, component - 1], pca.transform(Zte)[:, component - 1]
    if _point_biserial(s_tr, ytr) < 0:
        s_tr, s_te = -s_tr, -s_te
    return s_te

def upca_select(Ztr, ytr):
    best, best_abs = None, -np.inf
    for comp in range(1, 6):
        v = abs(_point_biserial(upca_scores(Ztr, ytr, Ztr, comp), ytr))
        if v > best_abs:
            best, best_abs = comp, v
    return best

# ---------------- linear SVM ----------------
def svm_scores(Ztr, ytr, Zte, C, seed=pl.SEED):
    m = LinearSVC(C=C, max_iter=10000, random_state=seed).fit(Ztr, ytr)
    return m.decision_function(Zte)

def svm_select(Ztr, ytr, grid=pl.EN_GRID_C, seed=pl.SEED):
    best, best_v = None, -np.inf
    for C in grid:
        vals = []
        for itr, iva in _inner_folds(ytr, seed=seed):
            s = svm_scores(Ztr[itr], np.asarray(ytr)[itr], Ztr[iva], C, seed=seed)
            vals.append(abs(_point_biserial(s, np.asarray(ytr)[iva])))
        v = float(np.median(vals))
        if v > best_v:
            best, best_v = C, v
    return best

# ---------------- sparse PLS (NIPALS, soft-thresholded) ----------------
def spls_fit(Ztr, ytr, n_comp, lam_q):
    X = Ztr - Ztr.mean(0)
    y = np.asarray(ytr, float)
    W = np.zeros((X.shape[1], n_comp))
    P = np.zeros_like(W); T = np.zeros((X.shape[0], n_comp))
    for c in range(n_comp):
        w = X.T @ y
        lam = np.quantile(np.abs(w), lam_q)
        w = np.sign(w) * np.maximum(np.abs(w) - lam, 0)
        n = np.linalg.norm(w)
        if n == 0:
            w = np.zeros(X.shape[1]); w[c] = 1.0; n = 1.0
        w /= n
        t = X @ w
        p = X.T @ t / (t @ t)
        W[:, c], P[:, c], T[:, c] = w, p, t
        X = X - np.outer(t, p)
        y = y - t * (y @ t / (t @ t))
    return W, P, Ztr.mean(0)

def spls_scores(Ztr, ytr, Zte, n_comp, lam_q):
    W, P, mu = spls_fit(Ztr, ytr, n_comp, lam_q)
    T_tr = (Ztr - mu) @ W
    T_te = (Zte - mu) @ W
    c = T_tr.shape[1]
    s_tr, s_te = T_tr[:, min(c, 1) - 1:min(c, 1)], T_te[:, min(c, 1) - 1:min(c, 1)]
    s_tr, s_te = s_tr.ravel(), s_te.ravel()
    if _point_biserial(s_tr, ytr) < 0:
        s_tr, s_te = -s_tr, -s_te
    return s_te

def spls_select(Ztr, ytr):
    best, best_v = None, -np.inf
    for n_comp in (1, 2):
        for lam_q in (0.90, 0.95, 0.99):
            vals = []
            for itr, iva in _inner_folds(ytr):
                s = spls_scores(Ztr[itr], np.asarray(ytr)[itr], Ztr[iva], n_comp, lam_q)
                vals.append(abs(_point_biserial(s, np.asarray(ytr)[iva])))
            v = float(np.median(vals))
            if v > best_v:
                best, best_v = (n_comp, lam_q), v
    return best

# ---------------- NMF (sensitivity only) ----------------
def nmf_scores(Ztr, ytr, Zte, k, top_m=5000, seed=pl.SEED):
    from sklearn.decomposition import NMF
    from scipy.optimize import linear_sum_assignment
    Ztr = pd.DataFrame(Ztr); Zte = pd.DataFrame(Zte)
    var = Ztr.var(0)
    genes = pd.Series(var, index=Ztr.columns).sort_values(ascending=False).index[:min(top_m, Ztr.shape[1])]
    A = np.maximum(Ztr[genes].values, 0)
    B = np.maximum(Zte[genes].values, 0)
    # half-split Hungarian-matched cosine stability for k
    rng = np.random.RandomState(seed)
    idx = rng.permutation(A.shape[0]); h1, h2 = idx[:len(idx) // 2], idx[len(idx) // 2:]
    m1 = NMF(n_components=k, random_state=seed, init='nndsvda').fit(A[h1])
    m2 = NMF(n_components=k, random_state=seed, init='nndsvda').fit(A[h2])
    W1, W2 = m1.transform(A[h1]), m2.transform(A[h2])
    cos = (W1.T @ W2)
    cos /= np.maximum(np.outer(np.linalg.norm(W1, axis=0), np.linalg.norm(W2, axis=0)), 1e-12)
    row, col = linear_sum_assignment(-cos)
    stability = float(np.mean(cos[row, col]))  # recorded in fold diagnostics
    model = NMF(n_components=k, random_state=seed, init='nndsvda').fit(A)
    s_tr, s_te = model.transform(A)[:, 0], model.transform(B)[:, 0]
    if _point_biserial(s_tr, ytr) < 0:
        s_tr, s_te = -s_tr, -s_te
    return s_te, stability

def nmf_select(Ztr, ytr, seed=pl.SEED):
    best, best_v = None, -np.inf
    for k in (2, 3):
        vals = []
        for itr, iva in _inner_folds(ytr, seed=seed):
            s, _ = nmf_scores(Ztr[itr], np.asarray(ytr)[itr], Ztr[iva], k, seed=seed)
            vals.append(abs(_point_biserial(s, np.asarray(ytr)[iva])))
        v = float(np.median(vals))
        if v > best_v:
            best, best_v = k, v
    return best

# ---------------- unified interface ----------------
def score_all_representations(Ztr, ytr, Zte, seed=pl.SEED):
    """Return {representation: (te_scores, chosen_params, extra)}.

    Elastic net uses the ORIGINAL panel_lib implementation (inner CV over the
    documented grid). All other representations are RECONSTRUCTED from the
    archived methods documentation.
    """
    Ztr = np.asarray(Ztr)   # all selectors index positionally (numpy convention)
    Zte = np.asarray(Zte)
    ytr = np.asarray(ytr)
    out = {}

    # panel_lib.fit_en_axis expects a numpy matrix (positional inner-CV indexing)
    m_en, C_en, l1_en = pl.fit_en_axis(np.asarray(Ztr), np.asarray(ytr), n_inner=4, seed=seed)
    out['elastic_net_logit'] = (m_en.decision_function(np.asarray(Zte)),
                                {'C': C_en, 'l1_ratio': l1_en}, None)

    C = svm_select(Ztr, ytr, seed=seed)
    out['linear_svm'] = (svm_scores(Ztr, ytr, Zte, C, seed=seed), {'C': C}, None)

    screen, comp = spca_select(Ztr, ytr, seed=seed)
    out['supervised_pca'] = (spca_scores(Ztr, ytr, Zte, screen, comp, seed=seed),
                             {'screen': {0.25: 'top25', 0.5: 'top50', 0.75: 'top75'}[screen],
                              'component': comp}, None)

    n_comp, lam_q = spls_select(Ztr, ytr)
    out['sparse_pls'] = (spls_scores(Ztr, ytr, Zte, n_comp, lam_q),
                         {'n_comp': n_comp, 'lam_quantile': lam_q}, None)

    comp_u = upca_select(Ztr, ytr)
    out['unsupervised_pca'] = (upca_scores(Ztr, ytr, Zte, comp_u),
                               {'component': comp_u}, None)

    k = nmf_select(Ztr, ytr, seed=seed)
    s, stab = nmf_scores(Ztr, ytr, Zte, k, seed=seed)
    out['nmf'] = (s, {'k': k}, {'inner_stability': stab})

    return out
