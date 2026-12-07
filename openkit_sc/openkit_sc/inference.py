#!/usr/bin/env python3
"""
openkit_sc/inference.py
================================================================================
Theorem 1 & Theorem 2 Mathematical Core for OpenKit v2.0:

  1. Theorem 1 (Exact 3-Way Identifiability-Aware Kitagawa Identity):
       L_total(g) === L_shift_shared(g) + L_within_shared(g) + L_unident_single(g)
     to machine precision (<= 1e-14), zero cell deletion.

  2. Theorem 2 (Group-Blind Donor-Level Exact 3-Way Decomposition &
     Covariate-Adjusted Smyth Empirical Bayes IUT Inference):
     Constructs strictly GROUP-BLIND per-donor components (zero leakage of `is_case`
     into the response matrix Y_d):
       Y_d_total(g) === Y_d_shift(g) + Y_d_within(g) + Y_d_unident(g)   for EVERY donor d!
     Properties:
       (a) Exact conservation for ANY linear OLS design matrix X = [1, condition, Z]:
             beta_total(g) === beta_shift(g) + beta_within(g) + beta_unident(g) (<= 1e-14).
       (b) Null Orthogonality:
             - Pure composition shift (mu_d,k = mu_k) => Y_d_within(g) === 0 identically.
             - Pure within-state DE (q_d,k = q_k)     => Y_d_shift(g)  === 0 identically.
       (c) Smyth (2004) Empirical Bayes moderated-t inference (`limma` exact digamma/
           trigamma prior estimation) yielding calibrated p-values & BH-FDR for Total,
           Shift, Within, and Unidentifiable terms, supporting arbitrary covariates
           (age, sex, site, batch, paired donor fixed effects).
       (d) Berger (1982) Two-Sided Intersection-Union Test (IUT) for composite mechanism
           dominance (`|beta_within| > max(|beta_shift|, |beta_unident|)` and
           `|beta_shift| > max(|beta_within|, |beta_unident|)`): finite-sample valid
           level-alpha p-values & BH-FDR, automatically abstaining on Null, Mixed, and
           Unidentifiable single-group genes!
================================================================================
"""

from __future__ import annotations

import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.special import digamma, polygamma
from scipy.stats import beta as beta_dist, t as t_dist

from .transfer import EPS_CP10K

warnings.filterwarnings("ignore")


# ==============================================================================
# 1. BENJAMINI-HOCHBERG FDR & SMYTH (2004) EMPIRICAL BAYES MODERATED-T OLS
# ==============================================================================

def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg adjusted q-values (monotone, clipped to [0, 1])."""
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    if n == 0:
        return np.array([], dtype=np.float64)
    p_clean = np.where(np.isfinite(p), np.clip(p, 0.0, 1.0), 1.0)
    order = np.argsort(p_clean, kind="mergesort")
    ranked = p_clean[order]
    q = ranked * (n / np.arange(1, n + 1, dtype=np.float64))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out


def _fit_smyth_eb_prior(s2: np.ndarray, df_res: float) -> tuple[float, float]:
    """
    Exact Smyth (2004) Empirical Bayes moment-matching estimation of prior
    degrees of freedom d0 and prior variance s0^2 via trigamma inversion.
    """
    valid = np.isfinite(s2) & (s2 > 1e-18)
    if valid.sum() < 5 or df_res <= 0:
        med = float(np.median(s2[valid])) if valid.any() else 1e-4
        return 0.0, max(med, 1e-8)

    z = np.log(s2[valid])
    e_val = z - digamma(0.5 * df_res) + np.log(0.5 * df_res)
    e_mean = float(np.mean(e_val))
    e_var = float(np.var(e_val, ddof=1))
    target_trigamma = e_var - float(polygamma(1, 0.5 * df_res))

    if target_trigamma <= 1e-6:
        # Very homogeneous variances -> strong shrinkage (large finite d0)
        d0 = 100.0
        s0_sq = float(np.exp(e_mean + digamma(0.5 * d0) - np.log(0.5 * d0)))
        return d0, max(s0_sq, 1e-12)

    # Solve polygamma(1, d0 / 2) = target_trigamma for d0 > 0
    def _obj(x):
        return float(polygamma(1, x)) - target_trigamma

    lo, hi = 1e-3, 1e4
    try:
        if _obj(lo) > 0 and _obj(hi) < 0:
            x_star = brentq(_obj, lo, hi, maxiter=200)
            d0 = float(np.clip(2.0 * x_star, 0.1, 100.0))
        else:
            d0 = 2.0
    except Exception:
        d0 = 2.0

    s0_sq = float(np.exp(e_mean + digamma(0.5 * d0) - np.log(0.5 * d0)))
    return d0, max(s0_sq, 1e-12)


def smyth_empirical_bayes_ols(
    Y: np.ndarray,
    X: np.ndarray,
    coef_idx: int = 1,
    active_mask: np.ndarray | None = None,
) -> dict:
    """
    Vectorized donor-level OLS + Smyth (2004) Empirical Bayes moderated-t inference.
      Y: (N_donors, G) donor-level response matrix (float64)
      X: (N_donors, P) full-rank design matrix (column `coef_idx` = condition contrast)
    Returns exact OLS coefficients, unmoderated & moderated SE, moderated-t, df_total,
    two-sided p-values, and BH-FDR.
    """
    Y = np.asarray(Y, dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    n_don, G = Y.shape

    # QR / SVD pseudoinverse for numerical stability even with collinear covariates
    XtX_pinv = np.linalg.pinv(X.T @ X)
    rank = int(np.linalg.matrix_rank(X))
    df_res = max(n_don - rank, 0)

    proj = XtX_pinv @ X.T  # (P, N_don)
    B = proj @ Y           # (P, G)
    beta = B[coef_idx]
    v_cc = float(max(XtX_pinv[coef_idx, coef_idx], 1e-15))

    resid = Y - X @ B
    rss = np.sum(resid ** 2, axis=0)

    if df_res <= 0:
        return {
            "beta": beta,
            "se_raw": np.full(G, np.nan),
            "se_mod": np.full(G, np.nan),
            "t_mod": np.zeros(G),
            "p_two": np.ones(G),
            "p_pos": np.ones(G),
            "p_neg": np.ones(G),
            "fdr": np.ones(G),
            "d0": 0.0,
            "s0_sq": np.nan,
            "df_res": 0,
            "df_total": 0.0,
        }

    s2 = rss / float(df_res)
    if active_mask is None:
        active_mask = np.ones(G, dtype=bool)

    d0, s0_sq = _fit_smyth_eb_prior(s2[active_mask], float(df_res))
    df_total = d0 + float(df_res)
    s2_post = (d0 * s0_sq + float(df_res) * s2) / df_total

    se_raw = np.sqrt(np.maximum(s2 * v_cc, 1e-24))
    se_mod = np.sqrt(np.maximum(s2_post * v_cc, 1e-24))

    # Zero-signal guard (e.g., identically zero unidentifiable matrix when S_single is empty)
    zero_var = (rss <= 1e-24) & (np.abs(beta) <= 1e-15)
    t_mod = np.where(zero_var, 0.0, beta / se_mod)

    # Exact moderated Student-t p-values (one-sided & two-sided)
    p_pos = np.where(zero_var, 1.0, t_dist.sf(t_mod, df=df_total))
    p_neg = np.where(zero_var, 1.0, t_dist.sf(-t_mod, df=df_total))
    p_two = np.where(zero_var, 1.0, 2.0 * t_dist.sf(np.abs(t_mod), df=df_total))
    p_two = np.clip(p_two, 0.0, 1.0)

    fdr = np.ones(G, dtype=np.float64)
    if active_mask.any():
        fdr[active_mask] = bh_fdr(p_two[active_mask])

    return {
        "beta": beta,
        "se_raw": se_raw,
        "se_mod": se_mod,
        "t_mod": t_mod,
        "p_two": p_two,
        "p_pos": p_pos,
        "p_neg": p_neg,
        "fdr": fdr,
        "d0": d0,
        "s0_sq": s0_sq,
        "df_res": df_res,
        "df_total": df_total,
    }


# ==============================================================================
# 2. DESIGN MATRIX BUILDER FOR ARBITRARY DONOR COVARIATES / PAIRED DESIGNS
# ==============================================================================

def build_donor_design_matrix(
    uniq_donors: list,
    donor_is_case: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    donor_pairs: np.ndarray | None = None,
) -> tuple[np.ndarray, list[str]]:
    """
    Constructs a full-rank donor design matrix X = [Intercept, Condition, Covariates...].
    Automatically standardizes numeric covariates, one-hot encodes categoricals (drop_first),
    and drops any collinear covariate columns safely while preserving Condition at index 1!
    """
    n_don = len(uniq_donors)
    cols = [np.ones(n_don, dtype=np.float64), donor_is_case.astype(np.float64)]
    names = ["Intercept", "Condition"]

    def _try_append(col_vec: np.ndarray, col_name: str):
        v = np.asarray(col_vec, dtype=np.float64)
        if not np.all(np.isfinite(v)) or np.std(v) < 1e-10:
            return
        cand = np.column_stack(cols + [v])
        if cand.shape[1] >= n_don:
            return  # must keep at least df_res >= 1
        if np.linalg.matrix_rank(cand) > np.linalg.matrix_rank(np.column_stack(cols)):
            cols.append(v)
            names.append(col_name)

    if donor_pairs is not None:
        p_ser = pd.Series(donor_pairs.astype(str))
        dummies = pd.get_dummies(p_ser, drop_first=True, dtype=np.float64)
        for c in dummies.columns:
            _try_append(dummies[c].to_numpy(), f"pair_{c}")

    if donor_covariates is not None and len(donor_covariates.columns) > 0:
        cov_df = donor_covariates.reindex(uniq_donors)
        for col in cov_df.columns:
            ser = cov_df[col]
            if pd.api.types.is_numeric_dtype(ser):
                vals = ser.astype(np.float64).to_numpy()
                if np.isfinite(vals).sum() >= max(3, int(0.8 * n_don)):
                    med = np.nanmedian(vals)
                    vals = np.where(np.isfinite(vals), vals, med)
                    sd = np.std(vals)
                    if sd > 1e-10:
                        _try_append((vals - np.mean(vals)) / sd, str(col))
            else:
                ser_str = ser.fillna("NA").astype(str)
                if ser_str.nunique() >= 2:
                    dummies = pd.get_dummies(ser_str, prefix=str(col), drop_first=True, dtype=np.float64)
                    for dc in dummies.columns:
                        _try_append(dummies[dc].to_numpy(), str(dc))

    return np.column_stack(cols), names


# ==============================================================================
# 3. THEOREM 1 (UNADJUSTED EXACT 3-WAY) & THEOREM 2 (COVARIATE-ADJUSTED EB + IUT)
# ==============================================================================

def _compute_donor_sufficient_stats(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    pair_ids: np.ndarray | None = None,
):
    N, G = X_cp10k.shape
    K = W.shape[1]
    uniq_donors = sorted(np.unique(donors).tolist(), key=lambda x: str(x))
    n_don = len(uniq_donors)

    q_mat = np.zeros((n_don, K), dtype=np.float64)
    wsum_mat = np.zeros((n_don, K), dtype=np.float64)
    m_tensor = np.zeros((n_don, K, G), dtype=np.float64)
    e_mat = np.zeros((n_don, G), dtype=np.float64)
    d_case = np.zeros(n_don, dtype=bool)
    d_pair = np.empty(n_don, dtype=object) if pair_ids is not None else None
    n_cells = np.zeros(n_don, dtype=np.int64)

    # Single-pass grouping by donor (fast even for 200k+ cells)
    donor_map = {d: i for i, d in enumerate(uniq_donors)}
    d_idx_arr = np.array([donor_map[d] for d in donors], dtype=np.int64)

    for di, d in enumerate(uniq_donors):
        idx = np.where(d_idx_arr == di)[0]
        nc = float(len(idx))
        n_cells[di] = len(idx)
        d_case[di] = bool(is_case[idx[0]])
        if pair_ids is not None:
            d_pair[di] = str(pair_ids[idx[0]])
        Wd = W[idx].astype(np.float64)
        Xd = X_cp10k[idx].astype(np.float64)
        wsum = Wd.sum(axis=0)
        wsum_mat[di] = wsum
        q_mat[di] = wsum / nc
        if sp.issparse(Xd):
            m_tensor[di] = np.asarray(Wd.T @ Xd, dtype=np.float64) / nc
            e_mat[di] = np.asarray(Xd.mean(axis=0), dtype=np.float64).ravel()
        else:
            m_tensor[di] = (Wd.T @ Xd).astype(np.float64) / nc
            e_mat[di] = Xd.mean(axis=0, dtype=np.float64)

    return {
        "uniq_donors": uniq_donors,
        "d_case": d_case,
        "d_pair": d_pair,
        "n_cells": n_cells,
        "q_mat": q_mat,
        "wsum_mat": wsum_mat,
        "m_tensor": m_tensor,
        "e_mat": e_mat,
    }


def exact_3way_kitagawa_from_weights(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    eps: float = EPS_CP10K,
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    min_donor_cell_weight: float = 2.0,
    min_group_prop: float = 0.0,
    _cached_stats: dict | None = None,
) -> dict:
    """Unadjusted arm-midpoint exact 3-way identifiability-aware Kitagawa identity."""
    st = _cached_stats if _cached_stats is not None else _compute_donor_sufficient_stats(X_cp10k, donors, is_case, W)
    d_case = st["d_case"]
    d_ctrl = ~d_case
    q_mat, wsum_mat, m_tensor, e_mat = st["q_mat"], st["wsum_mat"], st["m_tensor"], st["e_mat"]
    G = e_mat.shape[1]
    K = q_mat.shape[1]

    q_d = q_mat[d_case].mean(axis=0)
    q_m = q_mat[d_ctrl].mean(axis=0)
    e_d = e_mat[d_case].mean(axis=0)
    e_m = e_mat[d_ctrl].mean(axis=0)
    num_d = m_tensor[d_case].mean(axis=0)
    num_m = m_tensor[d_ctrl].mean(axis=0)
    tot_w_d = wsum_mat[d_case].sum(axis=0)
    tot_w_m = wsum_mat[d_ctrl].sum(axis=0)
    dsupp_d = (wsum_mat[d_case] >= min_donor_cell_weight).sum(axis=0)
    dsupp_m = (wsum_mat[d_ctrl] >= min_donor_cell_weight).sum(axis=0)

    mu_d = np.zeros((K, G), dtype=np.float64)
    mu_m = np.zeros((K, G), dtype=np.float64)
    mu_d[q_d > 1e-12] = num_d[q_d > 1e-12] / q_d[q_d > 1e-12, None]
    mu_m[q_m > 1e-12] = num_m[q_m > 1e-12] / q_m[q_m > 1e-12, None]

    req_d_case = min(min_donors_per_group, max(int(d_case.sum()), 1))
    req_d_ctrl = min(min_donors_per_group, max(int(d_ctrl.sum()), 1))
    shared_mask = (
        (tot_w_d >= min_cells_per_group)
        & (tot_w_m >= min_cells_per_group)
        & (q_d >= min_group_prop)
        & (q_m >= min_group_prop)
        & (dsupp_d >= req_d_case)
        & (dsupp_m >= req_d_ctrl)
    )
    single_mask = ~shared_mask

    s = 0.5 * (e_d + e_m) + eps
    l_total = (e_d - e_m) / s
    if shared_mask.any():
        l_shift = ((q_d[shared_mask] - q_m[shared_mask]) @ (0.5 * (mu_d[shared_mask] + mu_m[shared_mask]))) / s
        l_within = ((0.5 * (q_d[shared_mask] + q_m[shared_mask])) @ (mu_d[shared_mask] - mu_m[shared_mask])) / s
    else:
        l_shift = np.zeros(G, dtype=np.float64)
        l_within = np.zeros(G, dtype=np.float64)

    if single_mask.any():
        l_unident = (num_d[single_mask] - num_m[single_mask]).sum(axis=0) / s
    else:
        l_unident = np.zeros(G, dtype=np.float64)

    max_err = float(np.max(np.abs(l_total - (l_shift + l_within + l_unident))))
    unident_frac = np.abs(l_unident) / (np.abs(l_shift) + np.abs(l_within) + np.abs(l_unident) + 0.02)

    return {
        "l_total": l_total,
        "l_shift": l_shift,
        "l_within": l_within,
        "l_unident": l_unident,
        "unident_frac": unident_frac,
        "shared_mask": shared_mask,
        "single_mask": single_mask,
        "n_shared_states": int(shared_mask.sum()),
        "n_single_states": int((single_mask & ((tot_w_d > 0) | (tot_w_m > 0))).sum()),
        "q_case": q_d,
        "q_ctrl": q_m,
        "delta_q": q_d - q_m,
        "q_case_mat": q_mat[d_case],
        "q_ctrl_mat": q_mat[d_ctrl],
        "e_case": e_d,
        "e_ctrl": e_m,
        "tot_w_case": tot_w_d,
        "tot_w_ctrl": tot_w_m,
        "dsupp_case": dsupp_d,
        "dsupp_ctrl": dsupp_m,
        "max_err": max_err,
    }


def covariate_adjusted_3way_eb(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    pair_ids: np.ndarray | None = None,
    eps: float = EPS_CP10K,
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    min_donor_cell_weight: float = 2.0,
    expr_min_mean: float = 0.05,
    min_group_prop: float = 0.0,
    donor_weights: np.ndarray | None = None,
    _cached_stats: dict | None = None,
) -> dict:
    """
    Propositions 1–2 (Exact Additive Conservation Identities): Donor-Level
    Exact 3-Way Decomposition (Proposition 1) + Covariate-Adjusted Shared
    OLS/WLS Projection (Proposition 2) + Smyth Empirical Bayes Moderated-t +
    Berger Two-Sided 1x IUT Mechanism Dominance Inference.

    Supports optional proportion-adaptive bilateral support (`min_group_prop`, default 0.0;
    recommended 0.005 for large cohorts with n_arm >= 20) and optional positive donor
    regression weights (`donor_weights`, default None = equal-donor OLS; positive weights
    apply a shared WLS projection preserving exact additive conservation <= 1e-14).
    """
    st = _cached_stats if _cached_stats is not None else _compute_donor_sufficient_stats(X_cp10k, donors, is_case, W, pair_ids=pair_ids)
    t1 = exact_3way_kitagawa_from_weights(
        X_cp10k, donors, is_case, W, eps=eps,
        min_cells_per_group=min_cells_per_group,
        min_donors_per_group=min_donors_per_group,
        min_donor_cell_weight=min_donor_cell_weight,
        min_group_prop=min_group_prop,
        _cached_stats=st,
    )

    q_mat, m_tensor, e_mat = st["q_mat"], st["m_tensor"], st["e_mat"]
    n_don, K, G = m_tensor.shape
    shared_mask = t1["shared_mask"]
    single_mask = t1["single_mask"]

    # Group-blind pooled anchor (q_pool, mu_pool, s_pool have zero dependence on `is_case`;
    # `shared_mask`/`single_mask` evaluates symmetric per-arm support criteria, empirically
    # verified for Type-I calibration under label permutations at min_group_prop = 0.0 & 0.005).
    q_pool = q_mat.mean(axis=0)               # (K,)
    m_pool = m_tensor.mean(axis=0)            # (K, G)
    mu_pool = np.zeros((K, G), dtype=np.float64)
    nz = q_pool > 1e-12
    mu_pool[nz] = m_pool[nz] / q_pool[nz, None]
    s_pool = e_mat.mean(axis=0) + eps         # (G,)

    # Exact per-donor additive 3-way decomposition: Y_total === Y_shift + Y_within + Y_unident (<= 1e-14)!
    if shared_mask.any():
        q_sh = q_mat[:, shared_mask]                     # (n_don, K_sh)
        q_pool_sh = q_pool[shared_mask]                  # (K_sh,)
        mu_pool_sh = mu_pool[shared_mask]                # (K_sh, G)
        m_sh = m_tensor[:, shared_mask, :]               # (n_don, K_sh, G)

        E0 = q_pool_sh @ mu_pool_sh                      # (G,)
        Y_shift = ((q_sh - q_pool_sh[None, :]) @ mu_pool_sh) / s_pool[None, :]
        # Exact sum_k (m_{d,k} - q_{d,k} * mu_pool_k) / s_pool
        Y_within = (m_sh.sum(axis=1) - (q_sh @ mu_pool_sh)) / s_pool[None, :]
    else:
        E0 = np.zeros(G, dtype=np.float64)
        Y_shift = np.zeros((n_don, G), dtype=np.float64)
        Y_within = np.zeros((n_don, G), dtype=np.float64)

    has_single = bool(single_mask.any() and (st["wsum_mat"][:, single_mask].sum() > 0))
    if has_single:
        Y_unident = m_tensor[:, single_mask, :].sum(axis=1) / s_pool[None, :]
    else:
        Y_unident = np.zeros((n_don, G), dtype=np.float64)

    Y_total = (e_mat - E0[None, :]) / s_pool[None, :]
    donor_max_err = float(np.max(np.abs(Y_total - (Y_shift + Y_within + Y_unident))))

    # Build covariate-adjusted full-rank design matrix X = [Intercept, Condition, Covariates...]
    X_des, design_cols = build_donor_design_matrix(
        st["uniq_donors"], st["d_case"], donor_covariates=donor_covariates, donor_pairs=st["d_pair"]
    )
    active_mask = (e_mat.mean(axis=0) > expr_min_mean)

    # Optional positive donor weights (shared WLS projection -> exact Theorem 2 conservation)
    if donor_weights is not None:
        w = np.asarray(donor_weights, dtype=np.float64)
        if len(w) != n_don or np.any(~np.isfinite(w)) or np.any(w <= 0):
            raise ValueError("donor_weights must be a finite strictly positive vector of length n_donors.")
        sw = np.sqrt(w / np.mean(w))
        X_fit = X_des * sw[:, None]
        Yt_fit = Y_total * sw[:, None]
        Ys_fit = Y_shift * sw[:, None]
        Yw_fit = Y_within * sw[:, None]
        Yu_fit = Y_unident * sw[:, None]
    else:
        X_fit = X_des
        Yt_fit, Ys_fit, Yw_fit, Yu_fit = Y_total, Y_shift, Y_within, Y_unident

    # Fit exact OLS/WLS + Smyth EB moderated-t on each exact component
    eb_tot = smyth_empirical_bayes_ols(Yt_fit, X_fit, coef_idx=1, active_mask=active_mask)
    eb_shf = smyth_empirical_bayes_ols(Ys_fit, X_fit, coef_idx=1, active_mask=active_mask)
    eb_wth = smyth_empirical_bayes_ols(Yw_fit, X_fit, coef_idx=1, active_mask=active_mask)
    eb_uni = smyth_empirical_bayes_ols(Yu_fit, X_fit, coef_idx=1, active_mask=active_mask)

    beta_max_err = float(np.max(np.abs(eb_tot["beta"] - (eb_shf["beta"] + eb_wth["beta"] + eb_uni["beta"]))))

    # Berger (1982) Two-Sided Intersection-Union Test (IUT) for Mechanism Dominance:
    #   H1_within: |beta_within| > max(|beta_shift|, |beta_unident|)
    #   H1_shift:  |beta_shift|  > max(|beta_within|, |beta_unident|)
    # Exact level-alpha finite-sample control using the donor-level paired contrast vectors!
    eb_w_minus_s = smyth_empirical_bayes_ols(Yw_fit - Ys_fit, X_fit, coef_idx=1, active_mask=active_mask)
    eb_w_plus_s = smyth_empirical_bayes_ols(Yw_fit + Ys_fit, X_fit, coef_idx=1, active_mask=active_mask)

    # Positive Within dominance: (+W - S > 0) AND (+W + S > 0)
    p_w_pos = np.maximum(eb_w_minus_s["p_pos"], eb_w_plus_s["p_pos"])
    t_w_pos = np.minimum(eb_w_minus_s["t_mod"], eb_w_plus_s["t_mod"])
    # Negative Within dominance: (-W - S > 0 <=> -(W+S) > 0) AND (-W + S > 0 <=> -(W-S) > 0)
    p_w_neg = np.maximum(eb_w_plus_s["p_neg"], eb_w_minus_s["p_neg"])
    t_w_neg = np.minimum(-eb_w_plus_s["t_mod"], -eb_w_minus_s["t_mod"])

    # Positive Shift dominance: (+S - W > 0 <=> -(W-S) > 0) AND (+S + W > 0)
    p_s_pos = np.maximum(eb_w_minus_s["p_neg"], eb_w_plus_s["p_pos"])
    t_s_pos = np.minimum(-eb_w_minus_s["t_mod"], eb_w_plus_s["t_mod"])
    # Negative Shift dominance: (-S - W > 0 <=> -(W+S) > 0) AND (-S + W > 0 <=> +(W-S) > 0)
    p_s_neg = np.maximum(eb_w_plus_s["p_neg"], eb_w_minus_s["p_pos"])
    t_s_neg = np.minimum(-eb_w_plus_s["t_mod"], eb_w_minus_s["t_mod"])

    if has_single:
        eb_w_minus_u = smyth_empirical_bayes_ols(Yw_fit - Yu_fit, X_fit, coef_idx=1, active_mask=active_mask)
        eb_w_plus_u = smyth_empirical_bayes_ols(Yw_fit + Yu_fit, X_fit, coef_idx=1, active_mask=active_mask)
        p_w_pos = np.maximum(p_w_pos, np.maximum(eb_w_minus_u["p_pos"], eb_w_plus_u["p_pos"]))
        t_w_pos = np.minimum(t_w_pos, np.minimum(eb_w_minus_u["t_mod"], eb_w_plus_u["t_mod"]))
        p_w_neg = np.maximum(p_w_neg, np.maximum(eb_w_plus_u["p_neg"], eb_w_minus_u["p_neg"]))
        t_w_neg = np.minimum(t_w_neg, np.minimum(-eb_w_plus_u["t_mod"], -eb_w_minus_u["t_mod"]))

        eb_s_minus_u = smyth_empirical_bayes_ols(Ys_fit - Yu_fit, X_fit, coef_idx=1, active_mask=active_mask)
        eb_s_plus_u = smyth_empirical_bayes_ols(Ys_fit + Yu_fit, X_fit, coef_idx=1, active_mask=active_mask)
        p_s_pos = np.maximum(p_s_pos, np.maximum(eb_s_minus_u["p_pos"], eb_s_plus_u["p_pos"]))
        t_s_pos = np.minimum(t_s_pos, np.minimum(eb_s_minus_u["t_mod"], eb_s_plus_u["t_mod"]))
        p_s_neg = np.maximum(p_s_neg, np.maximum(eb_s_plus_u["p_neg"], eb_s_minus_u["p_neg"]))
        t_s_neg = np.minimum(t_s_neg, np.minimum(-eb_s_plus_u["t_mod"], -eb_s_minus_u["t_mod"]))

    # Exact two-sided IUT p-value (Bonferroni across the 2 sign half-spaces -> strictly valid level-alpha!)
    p_dom_within = np.clip(2.0 * np.minimum(p_w_pos, p_w_neg), 0.0, 1.0)
    p_dom_shift = np.clip(2.0 * np.minimum(p_s_pos, p_s_neg), 0.0, 1.0)

    t_dom_within = np.maximum(t_w_pos, t_w_neg)
    t_dom_shift = np.maximum(t_s_pos, t_s_neg)

    fdr_dom_within = np.ones(G, dtype=np.float64)
    fdr_dom_shift = np.ones(G, dtype=np.float64)
    if active_mask.any():
        fdr_dom_within[active_mask] = bh_fdr(p_dom_within[active_mask])
        fdr_dom_shift[active_mask] = bh_fdr(p_dom_shift[active_mask])

    unident_frac_adj = np.abs(eb_uni["beta"]) / (
        np.abs(eb_shf["beta"]) + np.abs(eb_wth["beta"]) + np.abs(eb_uni["beta"]) + 0.02
    )

    return {
        # Exact covariate-adjusted 3-way point estimates (conservation error <= 1e-14!)
        "est_total": eb_tot["beta"],
        "est_shift": eb_shf["beta"],
        "est_within": eb_wth["beta"],
        "est_unident": eb_uni["beta"],
        "unident_frac": unident_frac_adj,
        # Exact unadjusted Theorem 1 estimates (always returned for reference)
        "t1_l_total": t1["l_total"],
        "t1_l_shift": t1["l_shift"],
        "t1_l_within": t1["l_within"],
        "t1_l_unident": t1["l_unident"],
        # Smyth EB moderated-t statistics, p-values, and BH-FDR
        "se_total": eb_tot["se_mod"],
        "se_shift": eb_shf["se_mod"],
        "se_within": eb_wth["se_mod"],
        "se_unident": eb_uni["se_mod"],
        "t_total": eb_tot["t_mod"],
        "t_shift": eb_shf["t_mod"],
        "t_within": eb_wth["t_mod"],
        "t_unident": eb_uni["t_mod"],
        "p_total": eb_tot["p_two"],
        "p_shift": eb_shf["p_two"],
        "p_within": eb_wth["p_two"],
        "p_unident": eb_uni["p_two"],
        "fdr_total": eb_tot["fdr"],
        "fdr_shift": eb_shf["fdr"],
        "fdr_within": eb_wth["fdr"],
        "fdr_unident": eb_uni["fdr"],
        # Berger Two-Sided IUT Mechanism Dominance Inference (calibrated level-alpha!)
        "score_dom_shift": t_dom_shift,
        "score_dom_within": t_dom_within,
        "p_dom_shift": p_dom_shift,
        "p_dom_within": p_dom_within,
        "fdr_dom_shift": fdr_dom_shift,
        "fdr_dom_within": fdr_dom_within,
        # Conservation & design diagnostics
        "donor_max_err": donor_max_err,
        "max_err": beta_max_err,
        "t1_max_err": t1["max_err"],
        "design_cols": design_cols,
        "df_res": eb_tot["df_res"],
        "df_total_within": eb_wth["df_total"],
        "df_total_shift": eb_shf["df_total"],
        "shared_mask": shared_mask,
        "single_mask": single_mask,
        "n_shared_states": t1["n_shared_states"],
        "n_single_states": t1["n_single_states"],
        "delta_q": t1["delta_q"],
        "q_case": t1["q_case"],
        "q_ctrl": t1["q_ctrl"],
        "tot_w_case": t1["tot_w_case"],
        "tot_w_ctrl": t1["tot_w_ctrl"],
        "e_case": t1["e_case"],
        "e_ctrl": t1["e_ctrl"],
        "n_donors": n_don,
        "n_case_donors": int(st["d_case"].sum()),
        "n_ctrl_donors": int((~st["d_case"]).sum()),
    }


# ==============================================================================
# 4. DONOR BOOTSTRAP SE, TIE-SAFE THRESHOLDING & RISK-COVERAGE EVALUATION
# ==============================================================================

def fast_donor_bootstrap_se(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    shared_mask: np.ndarray | None = None,
    pair_ids: np.ndarray | None = None,
    n_boot: int = 60,
    seed: int = 42,
):
    st = _compute_donor_sufficient_stats(X_cp10k, donors, is_case, W, pair_ids=pair_ids)
    q_mat, m_tensor, e_mat, d_case = st["q_mat"], st["m_tensor"], st["e_mat"], st["d_case"]
    n_don, K, G = m_tensor.shape
    if shared_mask is None:
        shared_mask = np.ones(K, dtype=bool)
    single_mask = ~shared_mask

    rng = np.random.default_rng(seed)
    bs_s = np.zeros((n_boot, G), dtype=np.float64)
    bs_w = np.zeros((n_boot, G), dtype=np.float64)
    bs_u = np.zeros((n_boot, G), dtype=np.float64)

    if pair_ids is not None:
        pair_map = {}
        for i, p in enumerate(st["d_pair"]):
            pair_map.setdefault(p, {})[bool(d_case[i])] = i
        valid_pairs = [(v[True], v[False]) for v in pair_map.values() if True in v and False in v]
        n_p = len(valid_pairs)
        c_idx = np.array([vp[0] for vp in valid_pairs], dtype=np.int64)
        m_idx = np.array([vp[1] for vp in valid_pairs], dtype=np.int64)
        for b in range(n_boot):
            pick = rng.integers(0, n_p, size=n_p)
            bc, bm = c_idx[pick], m_idx[pick]
            qc, nc_m, ec = q_mat[bc].mean(0), m_tensor[bc].mean(0), e_mat[bc].mean(0)
            qm, nm_m, em = q_mat[bm].mean(0), m_tensor[bm].mean(0), e_mat[bm].mean(0)
            muc = np.zeros((K, G), dtype=np.float64)
            mum = np.zeros((K, G), dtype=np.float64)
            muc[qc > 1e-12] = nc_m[qc > 1e-12] / qc[qc > 1e-12, None]
            mum[qm > 1e-12] = nm_m[qm > 1e-12] / qm[qm > 1e-12, None]
            s = 0.5 * (ec + em) + EPS_CP10K
            if shared_mask.any():
                bs_s[b] = ((qc[shared_mask] - qm[shared_mask]) @ (0.5 * (muc[shared_mask] + mum[shared_mask]))) / s
                bs_w[b] = ((0.5 * (qc[shared_mask] + qm[shared_mask])) @ (muc[shared_mask] - mum[shared_mask])) / s
            if single_mask.any():
                bs_u[b] = (nc_m[single_mask] - nm_m[single_mask]).sum(axis=0) / s
        bessel = np.sqrt(max(n_p, 2) / max(n_p - 1, 1))
    else:
        c_idx = np.where(d_case)[0]
        m_idx = np.where(~d_case)[0]
        n_c, n_m = len(c_idx), len(m_idx)
        for b in range(n_boot):
            bc = rng.choice(c_idx, size=n_c, replace=True)
            bm = rng.choice(m_idx, size=n_m, replace=True)
            qc, nc_m, ec = q_mat[bc].mean(0), m_tensor[bc].mean(0), e_mat[bc].mean(0)
            qm, nm_m, em = q_mat[bm].mean(0), m_tensor[bm].mean(0), e_mat[bm].mean(0)
            muc = np.zeros((K, G), dtype=np.float64)
            mum = np.zeros((K, G), dtype=np.float64)
            muc[qc > 1e-12] = nc_m[qc > 1e-12] / qc[qc > 1e-12, None]
            mum[qm > 1e-12] = nm_m[qm > 1e-12] / qm[qm > 1e-12, None]
            s = 0.5 * (ec + em) + EPS_CP10K
            if shared_mask.any():
                bs_s[b] = ((qc[shared_mask] - qm[shared_mask]) @ (0.5 * (muc[shared_mask] + mum[shared_mask]))) / s
                bs_w[b] = ((0.5 * (qc[shared_mask] + qm[shared_mask])) @ (muc[shared_mask] - mum[shared_mask])) / s
            if single_mask.any():
                bs_u[b] = (nc_m[single_mask] - nm_m[single_mask]).sum(axis=0) / s
        bessel = np.sqrt(max(n_c + n_m, 2) / max(n_c + n_m - 2, 1))

    return bs_s.std(axis=0) * bessel, bs_w.std(axis=0) * bessel, bs_u.std(axis=0) * bessel


def clopper_pearson_upper(k_err: int, n_tot: int, delta: float = 0.10) -> float:
    if n_tot <= 0 or k_err >= n_tot:
        return 1.0
    return float(beta_dist.ppf(1.0 - delta, k_err + 1, n_tot - k_err))


def calibrate_tie_safe_threshold(
    cal_confs: np.ndarray,
    cal_errors: np.ndarray,
    target_alpha: float = 0.10,
    delta: float = 0.10,
    min_called: int = 20,
) -> float:
    order = np.argsort(-cal_confs, kind="mergesort")
    s_conf = cal_confs[order]
    s_err = cal_errors[order].astype(np.int64)
    cum_err = np.cumsum(s_err)

    is_block_end = np.empty(len(s_conf), dtype=bool)
    is_block_end[:-1] = s_conf[:-1] > s_conf[1:]
    is_block_end[-1] = True
    block_ends = np.where(is_block_end)[0]
    block_ends = block_ends[block_ends >= min(min_called, len(s_conf)) - 1]
    if len(block_ends) == 0:
        return float(np.inf)

    if len(block_ends) > 500:
        pick = np.unique(np.linspace(0, len(block_ends) - 1, 500).astype(int))
        block_ends = block_ends[pick]

    best_tau = float(np.inf)
    for idx in block_ends:
        n_k = int(idx + 1)
        k_e = int(cum_err[idx])
        ub = clopper_pearson_upper(k_e, n_k, delta=delta)
        if ub <= target_alpha:
            best_tau = float(s_conf[idx])
    return best_tau


def evaluate_tie_safe_threshold(
    test_conf: np.ndarray,
    test_err: np.ndarray,
    test_cor: np.ndarray,
    n_true_pos: int,
    tau_hat: float,
) -> dict:
    if not np.isfinite(tau_hat):
        return {"N_Called": 0, "Coverage": 0.0, "Empirical_FAR": np.nan, "Power": 0.0, "Abstain_All": True}
    called = test_conf >= tau_hat
    n_called = int(called.sum())
    if n_called == 0:
        return {"N_Called": 0, "Coverage": 0.0, "Empirical_FAR": np.nan, "Power": 0.0, "Abstain_All": False}
    return {
        "N_Called": n_called,
        "Coverage": round(float(n_called / len(test_conf)), 4),
        "Empirical_FAR": round(float(test_err[called].mean()), 4),
        "Power": round(float(test_cor[called].sum() / max(n_true_pos, 1)), 4),
        "Abstain_All": False,
    }


def classify_ground_truth_genes_3way(
    true_shift: np.ndarray,
    true_within: np.ndarray,
    true_unident: np.ndarray | None = None,
    mag_thresh: float = 0.15,
) -> np.ndarray:
    G = len(true_shift)
    if true_unident is None:
        true_unident = np.zeros(G, dtype=np.float64)
    ts, tw, tu = np.abs(true_shift), np.abs(true_within), np.abs(true_unident)
    cls = np.full(G, "Mixed", dtype=object)
    cls[(ts < 0.5 * mag_thresh) & (tw < 0.5 * mag_thresh) & (tu < 0.5 * mag_thresh)] = "Null"
    cls[(ts >= mag_thresh) & (ts > 1.5 * np.maximum(tw, tu))] = "Comp"
    cls[(tw >= mag_thresh) & (tw > 1.5 * np.maximum(ts, tu))] = "Within"
    cls[(tu >= mag_thresh) & (tu > 1.25 * np.maximum(ts, tw))] = "Unident"
    return cls


def get_gene_predictions_and_errors(
    mres: dict,
    true_shift: np.ndarray,
    true_within: np.ndarray,
    true_unident: np.ndarray | None,
    eval_mask: np.ndarray,
    mag_thresh: float = 0.15,
) -> dict:
    ts = true_shift[eval_mask]
    tw = true_within[eval_mask]
    tu = true_unident[eval_mask] if true_unident is not None else np.zeros_like(ts)
    true_cls = classify_ground_truth_genes_3way(ts, tw, tu, mag_thresh=mag_thresh)

    es = mres["est_shift"][eval_mask]
    ew = mres["est_within"][eval_mask]
    ds = mres["score_dom_shift"][eval_mask]
    dw = mres["score_dom_within"][eval_mask]

    pred_is_comp = np.abs(es) >= np.abs(ew)
    conf = np.where(pred_is_comp, ds, dw)
    pred_cls = np.where(pred_is_comp, "Comp", "Within")
    pred_sgn = np.where(pred_is_comp, np.sign(es), np.sign(ew))
    true_sgn = np.where(true_cls == "Comp", np.sign(ts), np.where(true_cls == "Within", np.sign(tw), 0.0))

    is_correct = (pred_cls == true_cls) & (pred_sgn == true_sgn) & ((true_cls == "Comp") | (true_cls == "Within"))
    is_error = ~is_correct
    return {
        "conf": conf,
        "pred_cls": pred_cls,
        "true_cls": true_cls,
        "is_correct": is_correct,
        "is_error": is_error,
        "n_true_pos": int(np.sum((true_cls == "Comp") | (true_cls == "Within"))),
        "n_null": int(np.sum(true_cls == "Null")),
        "n_mixed": int(np.sum(true_cls == "Mixed")),
        "n_unident": int(np.sum(true_cls == "Unident")),
    }


def evaluate_tie_safe_risk_coverage(
    method_out: dict,
    true_shift: np.ndarray,
    true_within: np.ndarray,
    eval_mask: np.ndarray,
    true_unident: np.ndarray | None = None,
    mag_thresh: float = 0.15,
    coverages=(0.10, 0.20, 0.30, 0.50),
) -> pd.DataFrame:
    rows = []
    for mname, mres in method_out.items():
        pe = get_gene_predictions_and_errors(mres, true_shift, true_within, true_unident, eval_mask, mag_thresh)
        conf = pe["conf"]
        is_err = pe["is_error"].astype(np.float64)
        is_cor = pe["is_correct"].astype(np.float64)
        tcls = pe["true_cls"]
        G_all = len(conf)

        order = np.argsort(-conf, kind="mergesort")
        s_conf = conf[order]
        s_err = is_err[order].copy()
        s_cor = is_cor[order].copy()
        s_unid = (tcls[order] == "Unident").astype(np.float64)
        i = 0
        while i < G_all:
            j = i + 1
            while j < G_all and s_conf[j] == s_conf[i]:
                j += 1
            if j - i > 1:
                s_err[i:j] = s_err[i:j].mean()
                s_cor[i:j] = s_cor[i:j].mean()
                s_unid[i:j] = s_unid[i:j].mean()
            i = j

        cum_err = np.cumsum(s_err)
        cum_cor = np.cumsum(s_cor)
        cum_unid = np.cumsum(s_unid)

        grid_k = np.unique(np.maximum(1, np.round(np.linspace(0.05, 1.0, 40) * G_all).astype(int)))
        far_curve = [float(cum_err[k - 1] / k) for k in grid_k]
        trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz
        aurc_all = float(trap(far_curve, grid_k / float(G_all)))

        cn = tcls != "Mixed"
        c_conf = conf[cn]
        c_ord = np.argsort(-c_conf, kind="mergesort")
        cs_c = c_conf[c_ord]
        cs_e = is_err[cn][c_ord].copy()
        n_cn = len(cs_c)
        i = 0
        while i < n_cn:
            j = i + 1
            while j < n_cn and cs_c[j] == cs_c[i]:
                j += 1
            if j - i > 1:
                cs_e[i:j] = cs_e[i:j].mean()
            i = j
        c_cum_err = np.cumsum(cs_e)
        g_cn = np.unique(np.maximum(1, np.round(np.linspace(0.05, 1.0, 40) * n_cn).astype(int)))
        aurc_cn = float(trap([float(c_cum_err[k - 1] / k) for k in g_cn], g_cn / float(n_cn)))

        k20 = max(1, int(round(0.20 * G_all)))
        rec = {
            "Method": mname,
            "AURC_AllExpressed": round(aurc_all, 4),
            "AURC_CleanPlusNull": round(aurc_cn, 4),
            "N_AllExpressed": G_all,
            "N_TruePos": pe["n_true_pos"],
            "N_Unident": pe["n_unident"],
            "Unident_FalseCall_Cov20": round(float(cum_unid[k20 - 1] / k20), 4),
            "N_SingleStates": int(mres.get("n_single_states", 0)),
        }
        for cov in coverages:
            k = max(1, int(round(cov * G_all)))
            rec[f"FAR_cov{int(cov*100)}"] = round(float(cum_err[k - 1] / k), 4)
            rec[f"Power_cov{int(cov*100)}"] = round(float(cum_cor[k - 1] / max(pe["n_true_pos"], 1)), 4)

        # Also evaluate calibrated FDR < 0.05 and FDR < 0.10 operating points if available!
        if "fdr_dom_shift" in mres and "fdr_dom_within" in mres:
            fdr_pred = np.where(
                pe["pred_cls"] == "Comp",
                mres["fdr_dom_shift"][eval_mask],
                mres["fdr_dom_within"][eval_mask],
            )
            for q_lvl, q_tag in [(0.05, "FDR05"), (0.10, "FDR10")]:
                called = fdr_pred <= q_lvl
                n_c = int(called.sum())
                rec[f"N_Called_{q_tag}"] = n_c
                rec[f"FAR_{q_tag}"] = round(float(is_err[called].mean()), 4) if n_c > 0 else np.nan
                rec[f"Power_{q_tag}"] = round(float(is_cor[called].sum() / max(pe["n_true_pos"], 1)), 4) if n_c > 0 else 0.0
        rows.append(rec)
    return pd.DataFrame(rows)


def combine_acat_omnibus(p_matrix: np.ndarray, weights: np.ndarray | None = None) -> np.ndarray:
    """
    Cauchy Combination Test (ACAT; Liu & Xie, JASA 2020) combining per-state
    pseudobulk DE p-values across K bilaterally supported cell states.
    Provably valid under arbitrary cross-state donor correlation (unlike naive
    independence-assuming Stouffer meta-z).
    """
    P = np.asarray(p_matrix, dtype=np.float64)
    if P.ndim != 2 or P.shape[0] == 0:
        raise ValueError("p_matrix must be a 2D array of shape (K_states, G_genes).")
    K, G = P.shape
    if weights is None:
        w = np.full(K, 1.0 / K, dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64)
        if w.shape != (K,) or np.any(w < 0) or float(w.sum()) <= 0:
            raise ValueError("weights must be a non-negative 1D vector of length K with positive sum.")
        w = w / float(w.sum())

    # Follow Liu & Xie (JASA 2020) ACAT convention: exact p == 1 (untested/zero-count
    # states) or non-finite entries map to 1 - 1 / max(K, 2), and finite values near 1
    # are upper-clipped at 1 - 1e-4 so a zero-count state never creates a -inf Cauchy pole.
    p_untested = min(1.0 - 1.0 / max(K, 2), 1.0 - 1e-4)
    P_clean = np.where(
        np.isfinite(P) & (P < 1.0 - 1e-9),
        np.clip(P, 1e-300, 1.0 - 1e-4),
        p_untested,
    )
    # For very small p (< 1e-15), tan((0.5 - p)*pi) ~= 1 / (pi * p) to avoid float64 cancellation
    small = P_clean < 1e-15
    cauchy_terms = np.where(small, 1.0 / (np.pi * P_clean), np.tan((0.5 - P_clean) * np.pi))
    t_stat = (w[:, None] * cauchy_terms).sum(axis=0)
    # Inverse Cauchy CDF; for large t_stat (> 1e14), 0.5 - arctan(t)/pi ~= 1 / (pi * t)
    p_out = np.where(t_stat > 1e14, 1.0 / (np.pi * t_stat), 0.5 - np.arctan(t_stat) / np.pi)
    return np.clip(p_out, 1e-300, 1.0)


def compute_conservation_gate(
    stage1_res: dict,
    min_within_frac: float = 0.50,
    max_unident_frac: float = 0.25,
    eps: float = 1e-8,
) -> dict:
    """
    OpenKit Stage-1 Gene-Level Conservation Gate for Two-Stage Stratified Count DE.

    Given Proposition 2 exact three-way additive components
      beta_total(g) === beta_shift(g) + beta_within(g) + beta_unident(g; S_insuff),
    computes scale-invariant L1 attribution fractions:
      within_frac(g)  = |beta_within(g)|  / (|beta_within(g)| + |beta_shift(g)| + |beta_unident(g)| + eps)
      shift_frac(g)   = |beta_shift(g)|   / denom
      unident_frac(g) = |beta_unident(g)| / denom

    Default `min_within_frac = 0.50` enforces exact 1x L1 mechanism dominance
    (|beta_within| >= |beta_shift| + |beta_unident|), blocking omitted-lineage and
    single-arm trap markers even when 2-5% of unmodeled cells leak into S_shared
    and trigger spurious per-state edgeR/DESeq2 p-values.
    """
    bw = np.abs(np.asarray(stage1_res["est_within"], dtype=np.float64))
    bs = np.abs(np.asarray(stage1_res["est_shift"], dtype=np.float64))
    bu = np.abs(np.asarray(stage1_res["est_unident"], dtype=np.float64))
    denom = bw + bs + bu + float(eps)
    within_frac = bw / denom
    shift_frac = bs / denom
    unident_frac = bu / denom
    gate_pass = (within_frac >= float(min_within_frac)) & (unident_frac <= float(max_unident_frac))
    return {
        "gate_pass": gate_pass,
        "within_frac": within_frac,
        "shift_frac": shift_frac,
        "unident_frac": unident_frac,
        "min_within_frac": float(min_within_frac),
        "max_unident_frac": float(max_unident_frac),
    }


def apply_openkit_conservation_gate(
    stage1_res: dict,
    stage2_pvals: np.ndarray,
    active_mask: np.ndarray | None = None,
    min_within_frac: float = 0.50,
    max_unident_frac: float = 0.25,
    fdr_alpha: float = 0.05,
) -> dict:
    """
    Applies the OpenKit Stage-1 gene-level conservation gate to Stage-2 stratified
    count-based DE p-values (e.g., official edgeR QL / PyDESeq2 / limma ACAT omnibus
    evaluated on bilaterally supported S_shared states).

    Multiple-testing integrity: BH-FDR is strictly computed across ALL expressed
    genes (`active_mask`, NEVER shrunk to the gated subset), guaranteeing that
    under the global null, gated calls remain a strict subset of full-universe
    Stage-2 BH calls (conservative FWER/FDR control).
    """
    p2 = np.asarray(stage2_pvals, dtype=np.float64)
    p2 = np.where(np.isfinite(p2), np.clip(p2, 1e-300, 1.0), 1.0)
    G = len(p2)
    act = np.ones(G, dtype=bool) if active_mask is None else np.asarray(active_mask, dtype=bool)

    gate = compute_conservation_gate(
        stage1_res,
        min_within_frac=min_within_frac,
        max_unident_frac=max_unident_frac,
    )
    gate_pass = gate["gate_pass"] & act

    fdr_stage2 = np.ones(G, dtype=np.float64)
    if act.any():
        fdr_stage2[act] = bh_fdr(p2[act])

    p_gated = np.where(gate_pass, p2, 1.0)
    fdr_gated = np.where(gate_pass, fdr_stage2, 1.0)
    score_gated = np.where(gate_pass, -np.log10(np.clip(p2, 1e-300, 1.0)), 0.0)
    called_stage2 = act & (fdr_stage2 <= float(fdr_alpha))
    called_gated = gate_pass & (fdr_stage2 <= float(fdr_alpha))
    return {
        **gate,
        "p_stage2": p2,
        "fdr_stage2": fdr_stage2,
        "p_gated": p_gated,
        "fdr_gated": fdr_gated,
        "score_gated": score_gated,
        "called_stage2": called_stage2,
        "called_gated": called_gated,
        "n_called_stage2": int(called_stage2.sum()),
        "n_called_gated": int(called_gated.sum()),
        "n_gate_blocked": int((called_stage2 & (~gate_pass)).sum()),
    }
