#!/usr/bin/env python3
"""
P2_OpenKit_v26_01_sinsuff_corrected_and_abstaining_baselines.py
================================================================================
OPENKIT v26 — CORRECTED PURE WITHIN-STATE RECALL, STRICT ZERO-DENOMINATOR N/E
DISCIPLINE, TWO ABSTENTION-CAPABLE TWO-WAY BASELINES (2W_DropReNorm &
2W_Shared2IUT), INDEPENDENT NON-CIRCULAR STRATIFIED-OLS TRUTH, BMMC
CaseOnly_EmergentState 4-METHOD AUDIT, AND STANDALONE SUFFICIENT-STATS FIXTURES!

Outputs:
  - results/v17_sprint_audit/V26_Sinsuff_4Method_IndependentValidation.tsv   (Table S51)
  - results/v17_sprint_audit/V26_Sinsuff_4Method_SymmetricJK_CIs.tsv         (Table S52)
  - results/v17_sprint_audit/V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv     (Table S55)
  - results/v17_sprint_audit/V26_Sinsuff_SentinelGenes_Audit.tsv             (Table S54)
  - results/v17_sprint_audit/V26_Fixture_EMTAB10026_96d_SufficientStats.npz
  - results/v17_sprint_audit/V26_Fixture_Wilk13d_SufficientStats.npz
  - results/v17_sprint_audit/V26_Fixture_BMMC_CaseOnly_SufficientStats.npz
================================================================================
"""

from __future__ import annotations

import gc
import hashlib
import os
import sys
import time
import warnings
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
warnings.filterwarnings("ignore")

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import t as t_dist
from sklearn.linear_model import LogisticRegression

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
OUT = BASE / "results/v17_sprint_audit"
sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))

from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    labels_to_onehot,
    normalize_log1p_cp10k,
    pack_3way_eb_method,
)
from openkit_sc.pipeline import discover_ood_clusters_group_blind
from openkit_sc.inference import (
    EPS_CP10K,
    _compute_donor_sufficient_stats,
    bh_fdr,
    build_donor_design_matrix,
    classify_ground_truth_genes_3way,
    exact_3way_kitagawa_from_weights,
    smyth_empirical_bayes_ols,
)
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import (
    construct_zero_borrowing_scenario,
    map_bmmc_major,
    normalize_log1p_cp10k_with_full_lib,
)
from P2_OpenKit_v17_00_ablation_and_scpoli_10_20_cis import verify_locked_v2
from P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation import (
    build_21_stratified_blocks,
    gate_pure_192adt_canonical_12state,
    norm_adt_isotype_z,
    parse_age_mid,
)


# ==============================================================================
# 1. EXACT SUFFICIENT-STATISTICS ENGINE (BIT-IDENTICAL TO FROZEN openkit_sc!)
# ==============================================================================

def stats_from_arrays(
    uniq_donors: list[str],
    d_case: np.ndarray,
    wsum_mat: np.ndarray,
    sum_expr_tensor: np.ndarray,
) -> dict:
    """Construct exact openkit_sc sufficient-stats dict from (wsum_mat, sum_expr_tensor)."""
    n_cells = wsum_mat.sum(axis=1)
    safe_nc = np.maximum(n_cells, 1.0)
    q_mat = wsum_mat / safe_nc[:, None]
    m_tensor = sum_expr_tensor / safe_nc[:, None, None]
    e_mat = m_tensor.sum(axis=1)
    return {
        "uniq_donors": list(uniq_donors),
        "d_case": np.asarray(d_case, dtype=bool),
        "d_pair": None,
        "n_cells": np.round(n_cells).astype(np.int64),
        "q_mat": q_mat.astype(np.float64),
        "wsum_mat": wsum_mat.astype(np.float64),
        "m_tensor": m_tensor.astype(np.float64),
        "e_mat": e_mat.astype(np.float64),
    }


def extract_donor_state_sums(X_cp, donors: np.ndarray, is_case: np.ndarray, W: np.ndarray) -> dict:
    """Compute exact (wsum_mat, sum_expr_tensor) so subsetting donors/states is O(D*K*G) & bit-exact!"""
    st = _compute_donor_sufficient_stats(X_cp, donors, is_case, W)
    nc = st["n_cells"].astype(np.float64)
    sum_expr = st["m_tensor"] * nc[:, None, None]
    return {
        "uniq_donors": st["uniq_donors"],
        "d_case": st["d_case"],
        "wsum_mat": st["wsum_mat"],
        "sum_expr": sum_expr,
    }


def run_eb_from_stats(
    st: dict,
    donor_covariates: pd.DataFrame | None,
    mode: str,
    eps: float = EPS_CP10K,
    expr_min_mean: float = 0.05,
) -> dict:
    """
    Runs ALL FOUR methods on identical frozen sufficient stats & identical `t_dom` score transform:
      - '2W_Forced':      Classical Kitagawa 2-way (min_cells=0, min_donors=0, min_donor_w=0)
      - '2W_DropReNorm':  Abstain by dropping S_insuff cells & renormalizing S_shared, then 2-way EB-IUT
      - '2W_Shared2IUT':  Abstain by masking S_insuff out of Y_shift/Y_within (no renorm), 2-term IUT only
      - 'OpenKit_3Way':   Frozen OpenKit v2.0 Theorem 2 3-way exact conservation + 3-term Berger IUT
    """
    if mode == "2W_Forced":
        min_c, min_d, min_w = 0.0, 0, 0.0
        use_3rd_iut = False
        st_use = st
    else:
        min_c, min_d, min_w = 10.0, 2, 2.0
        t1_chk = exact_3way_kitagawa_from_weights(
            None, None, None, None, eps=eps,
            min_cells_per_group=min_c, min_donors_per_group=min_d, min_donor_cell_weight=min_w,
            _cached_stats=st,
        )
        sh_chk = t1_chk["shared_mask"]
        if mode == "2W_DropReNorm":
            if sh_chk.all():
                st_use = st
            else:
                # Drop cells in S_insuff states and renormalize remaining shared states per donor!
                w_sh = st["wsum_mat"][:, sh_chk]
                sum_sh = (st["m_tensor"] * st["n_cells"][:, None, None])[:, sh_chk, :]
                keep_d = w_sh.sum(axis=1) > 0.5
                du_k = [st["uniq_donors"][i] for i in np.where(keep_d)[0]]
                st_use = stats_from_arrays(du_k, st["d_case"][keep_d], w_sh[keep_d], sum_sh[keep_d])
            min_c, min_d, min_w = 0.0, 0, 0.0
            use_3rd_iut = False
        elif mode == "2W_Shared2IUT":
            st_use = st
            use_3rd_iut = False
        elif mode == "OpenKit_3Way":
            st_use = st
            use_3rd_iut = True
        else:
            raise ValueError(f"Unknown mode: {mode}")

    t1 = exact_3way_kitagawa_from_weights(
        None, None, None, None, eps=eps,
        min_cells_per_group=min_c, min_donors_per_group=min_d, min_donor_cell_weight=min_w,
        _cached_stats=st_use,
    )
    q_mat, m_tensor, e_mat = st_use["q_mat"], st_use["m_tensor"], st_use["e_mat"]
    n_don, K, G = m_tensor.shape
    shared_mask = t1["shared_mask"]
    single_mask = t1["single_mask"]

    q_pool = q_mat.mean(axis=0)
    m_pool = m_tensor.mean(axis=0)
    mu_pool = np.zeros((K, G), dtype=np.float64)
    nz = q_pool > 1e-12
    mu_pool[nz] = m_pool[nz] / q_pool[nz, None]
    s_pool = e_mat.mean(axis=0) + eps

    if shared_mask.any():
        q_sh = q_mat[:, shared_mask]
        q_pool_sh = q_pool[shared_mask]
        mu_pool_sh = mu_pool[shared_mask]
        m_sh = m_tensor[:, shared_mask, :]
        E0 = q_pool_sh @ mu_pool_sh
        Y_shift = ((q_sh - q_pool_sh[None, :]) @ mu_pool_sh) / s_pool[None, :]
        Y_within = (m_sh.sum(axis=1) - (q_sh @ mu_pool_sh)) / s_pool[None, :]
    else:
        E0 = np.zeros(G, dtype=np.float64)
        Y_shift = np.zeros((n_don, G), dtype=np.float64)
        Y_within = np.zeros((n_don, G), dtype=np.float64)

    has_single = bool(single_mask.any() and (st_use["wsum_mat"][:, single_mask].sum() > 0))
    if has_single and mode == "OpenKit_3Way":
        Y_unident = m_tensor[:, single_mask, :].sum(axis=1) / s_pool[None, :]
    else:
        Y_unident = np.zeros((n_don, G), dtype=np.float64)

    Y_total = (e_mat - E0[None, :]) / s_pool[None, :]
    cov_sub = donor_covariates.loc[st_use["uniq_donors"]] if donor_covariates is not None else None
    X_des, _ = build_donor_design_matrix(st_use["uniq_donors"], st_use["d_case"], donor_covariates=cov_sub)
    active_mask = (e_mat.mean(axis=0) > expr_min_mean)

    eb_tot = smyth_empirical_bayes_ols(Y_total, X_des, coef_idx=1, active_mask=active_mask)
    eb_shf = smyth_empirical_bayes_ols(Y_shift, X_des, coef_idx=1, active_mask=active_mask)
    eb_wth = smyth_empirical_bayes_ols(Y_within, X_des, coef_idx=1, active_mask=active_mask)
    eb_uni = smyth_empirical_bayes_ols(Y_unident, X_des, coef_idx=1, active_mask=active_mask)
    beta_max_err = float(np.max(np.abs(eb_tot["beta"] - (eb_shf["beta"] + eb_wth["beta"] + eb_uni["beta"]))))

    eb_w_minus_s = smyth_empirical_bayes_ols(Y_within - Y_shift, X_des, coef_idx=1, active_mask=active_mask)
    eb_w_plus_s = smyth_empirical_bayes_ols(Y_within + Y_shift, X_des, coef_idx=1, active_mask=active_mask)
    p_w_pos = np.maximum(eb_w_minus_s["p_pos"], eb_w_plus_s["p_pos"])
    t_w_pos = np.minimum(eb_w_minus_s["t_mod"], eb_w_plus_s["t_mod"])
    p_w_neg = np.maximum(eb_w_plus_s["p_neg"], eb_w_minus_s["p_neg"])
    t_w_neg = np.minimum(-eb_w_plus_s["t_mod"], -eb_w_minus_s["t_mod"])

    p_s_pos = np.maximum(eb_w_minus_s["p_neg"], eb_w_plus_s["p_pos"])
    t_s_pos = np.minimum(-eb_w_minus_s["t_mod"], eb_w_plus_s["t_mod"])
    p_s_neg = np.maximum(eb_w_plus_s["p_neg"], eb_w_minus_s["p_pos"])
    t_s_neg = np.minimum(-eb_w_plus_s["t_mod"], eb_w_minus_s["t_mod"])

    if has_single and use_3rd_iut:
        eb_w_minus_u = smyth_empirical_bayes_ols(Y_within - Y_unident, X_des, coef_idx=1, active_mask=active_mask)
        eb_w_plus_u = smyth_empirical_bayes_ols(Y_within + Y_unident, X_des, coef_idx=1, active_mask=active_mask)
        p_w_pos = np.maximum(p_w_pos, np.maximum(eb_w_minus_u["p_pos"], eb_w_plus_u["p_pos"]))
        t_w_pos = np.minimum(t_w_pos, np.minimum(eb_w_minus_u["t_mod"], eb_w_plus_u["t_mod"]))
        p_w_neg = np.maximum(p_w_neg, np.maximum(eb_w_plus_u["p_neg"], eb_w_minus_u["p_neg"]))
        t_w_neg = np.minimum(t_w_neg, np.minimum(-eb_w_plus_u["t_mod"], -eb_w_minus_u["t_mod"]))

        eb_s_minus_u = smyth_empirical_bayes_ols(Y_shift - Y_unident, X_des, coef_idx=1, active_mask=active_mask)
        eb_s_plus_u = smyth_empirical_bayes_ols(Y_shift + Y_unident, X_des, coef_idx=1, active_mask=active_mask)
        p_s_pos = np.maximum(p_s_pos, np.maximum(eb_s_minus_u["p_pos"], eb_s_plus_u["p_pos"]))
        t_s_pos = np.minimum(t_s_pos, np.minimum(eb_s_minus_u["t_mod"], eb_s_plus_u["t_mod"]))
        p_s_neg = np.maximum(p_s_neg, np.maximum(eb_s_plus_u["p_neg"], eb_s_minus_u["p_neg"]))
        t_s_neg = np.minimum(t_s_neg, np.minimum(-eb_s_plus_u["t_mod"], -eb_s_minus_u["t_mod"]))

    p_dom_within = np.clip(2.0 * np.minimum(p_w_pos, p_w_neg), 0.0, 1.0)
    p_dom_shift = np.clip(2.0 * np.minimum(p_s_pos, p_s_neg), 0.0, 1.0)
    t_dom_within = np.maximum(t_w_pos, t_w_neg)
    t_dom_shift = np.maximum(t_s_pos, t_s_neg)

    fdr_dom_within = np.ones(G, dtype=np.float64)
    fdr_dom_shift = np.ones(G, dtype=np.float64)
    if active_mask.any():
        fdr_dom_within[active_mask] = bh_fdr(p_dom_within[active_mask])
        fdr_dom_shift[active_mask] = bh_fdr(p_dom_shift[active_mask])

    return {
        "est_total": eb_tot["beta"],
        "est_shift": eb_shf["beta"],
        "est_within": eb_wth["beta"],
        "est_unident": eb_uni["beta"],
        "score_dom_shift": t_dom_shift,
        "score_dom_within": t_dom_within,
        "p_dom_shift": p_dom_shift,
        "p_dom_within": p_dom_within,
        "fdr_dom_shift": fdr_dom_shift,
        "fdr_dom_within": fdr_dom_within,
        "max_err": beta_max_err,
        "shared_mask": shared_mask,
        "single_mask": single_mask,
        "n_single_states": t1["n_single_states"],
        "e_case": t1["e_case"],
        "e_ctrl": t1["e_ctrl"],
    }


def independent_stratified_ols_truth(
    st: dict, donor_covariates: pd.DataFrame | None, shared_mask: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """100% independent non-circular per-state donor-level OLS truth (ZERO OpenKit 3-way formula!)."""
    wsum, m_ten, q_mat, e_mat = st["wsum_mat"], st["m_tensor"], st["q_mat"], st["e_mat"]
    _, K, G = m_ten.shape
    min_fdr_shared = np.ones(G, dtype=np.float64)
    best_beta_shared = np.zeros(G, dtype=np.float64)
    max_mean_shared = np.zeros(G, dtype=np.float64)
    max_mean_single = np.zeros(G, dtype=np.float64)

    for k in range(K):
        valid_d = (wsum[:, k] >= 2.0)
        if not valid_d.any():
            continue
        mu_k = m_ten[valid_d, k, :] / np.maximum(q_mat[valid_d, k:k + 1], 1e-12)
        mean_k = mu_k.mean(axis=0)
        if not shared_mask[k]:
            max_mean_single = np.maximum(max_mean_single, mean_k)
            continue
        max_mean_shared = np.maximum(max_mean_shared, mean_k)
        dc_k = st["d_case"][valid_d]
        if dc_k.sum() < 2 or (~dc_k).sum() < 2:
            continue
        du_k = [st["uniq_donors"][i] for i in np.where(valid_d)[0]]
        cov_k = donor_covariates.loc[du_k] if donor_covariates is not None else None
        Xk, _ = build_donor_design_matrix(du_k, dc_k, donor_covariates=cov_k)
        act_k = mean_k > 0.05
        eb_k = smyth_empirical_bayes_ols(np.log2(mu_k + 1.0), Xk, coef_idx=1, active_mask=act_k)
        fdr_k = np.ones(G, dtype=np.float64)
        if act_k.any():
            fdr_k[act_k] = bh_fdr(eb_k["p_two"][act_k])
        better = fdr_k < min_fdr_shared
        min_fdr_shared[better] = fdr_k[better]
        best_beta_shared[better] = eb_k["beta"][better]

    em = (e_mat.mean(0) > 0.10)
    is_single_only = em & (max_mean_single >= 0.5) & (max_mean_single >= 3.0 * np.maximum(max_mean_shared, 0.05)) & (min_fdr_shared > 0.10)
    is_shared_wi = em & (min_fdr_shared <= 0.05) & (np.abs(best_beta_shared) >= 0.35) & (~is_single_only)
    cls = np.full(G, "Other", dtype=object)
    cls[is_shared_wi] = "Within"
    cls[is_single_only] = "Unident"
    sgn = np.where(cls == "Within", np.sign(best_beta_shared), 0.0)
    return cls, sgn


def tie_safe_metrics(
    mres: dict,
    gt_t2: dict,
    indep_cls: np.ndarray,
    indep_sgn: np.ndarray,
    expr_mask: np.ndarray,
) -> dict:
    """
    Exact tie-safe evaluation with STRICT separation of:
      - PureWithin_Rec20 (denominator = N_Within ONLY, joint top-20%)
      - PureWithin_WTop20 (denominator = N_Within ONLY, ranked purely by score_dom_within)
      - Combined_Power20 (denominator = N_Comp + N_Within, matching inference.py Power_cov20)
      - Unident_FC20 & Unident_CallRate_FDR05 (STRICTLY NaN when N_Unident_GT == 0 — NEVER 0.00!)
      - Indep_WiRec20, Indep_WTop20, Indep_WiFDR05, Indep_SingleArm_FDR05 (ZERO OpenKit 3-way formula!)
    """
    ev = evaluate_tie_safe_risk_coverage(
        {"M": mres}, gt_t2["est_shift"], gt_t2["est_within"], expr_mask, true_unident=gt_t2["est_unident"]
    ).iloc[0]

    ts = gt_t2["est_shift"][expr_mask]
    tw = gt_t2["est_within"][expr_mask]
    tu = gt_t2["est_unident"][expr_mask]
    tcls = classify_ground_truth_genes_3way(ts, tw, tu)
    tsgn = np.where(tcls == "Comp", np.sign(ts), np.where(tcls == "Within", np.sign(tw), 0.0))

    es = mres["est_shift"][expr_mask]
    ew = mres["est_within"][expr_mask]
    ds = mres["score_dom_shift"][expr_mask]
    dw = mres["score_dom_within"][expr_mask]
    fdr_w = mres["fdr_dom_within"][expr_mask]
    G = len(es)

    pred_is_comp = np.abs(es) >= np.abs(ew)
    conf = np.where(pred_is_comp, ds, dw)
    pred_cls = np.where(pred_is_comp, "Comp", "Within")
    pred_sgn = np.where(pred_is_comp, np.sign(es), np.sign(ew))

    def _tie_avg_top20(score_arr, indicator_arr):
        order = np.argsort(-score_arr, kind="mergesort")
        sc = score_arr[order]
        iv = indicator_arr[order].astype(np.float64).copy()
        i = 0
        while i < len(sc):
            j = i + 1
            while j < len(sc) and sc[j] == sc[i]:
                j += 1
            if j - i > 1:
                iv[i:j] = iv[i:j].mean()
            i = j
        k20 = max(1, int(round(0.20 * len(sc))))
        return float(np.sum(iv[:k20])), k20

    n_wi = int(np.sum(tcls == "Within"))
    n_cp = int(np.sum(tcls == "Comp"))
    n_un = int(np.sum(tcls == "Unident"))

    wi_joint_hit, k20 = _tie_avg_top20(conf, (pred_cls == "Within") & (tcls == "Within") & (pred_sgn == tsgn))
    wi_wtop_hit, _ = _tie_avg_top20(dw, (tcls == "Within") & (np.sign(ew) == tsgn))
    un_joint_hit, _ = _tie_avg_top20(conf, (tcls == "Unident"))

    fdr05 = (fdr_w <= 0.05)
    wi_fdr05_hit = int(np.sum(fdr05 & (tcls == "Within") & (np.sign(ew) == tsgn)))
    un_fdr05_hit = int(np.sum(fdr05 & (tcls == "Unident")))

    # Independent stratified-OLS metrics (ZERO OpenKit 3-way formula!)
    ic = indep_cls[expr_mask]
    isg = indep_sgn[expr_mask]
    n_ind_wi = int(np.sum(ic == "Within"))
    n_ind_un = int(np.sum(ic == "Unident"))
    ind_joint_hit, _ = _tie_avg_top20(conf, (pred_cls == "Within") & (ic == "Within") & (pred_sgn == isg))
    ind_wtop_hit, _ = _tie_avg_top20(dw, (ic == "Within") & (np.sign(ew) == isg))
    ind_un_wtop_hit, _ = _tie_avg_top20(dw, (ic == "Unident"))
    ind_wi_fdr05 = int(np.sum(fdr05 & (ic == "Within") & (np.sign(ew) == isg)))
    ind_un_fdr05 = int(np.sum(fdr05 & (ic == "Unident")))

    return {
        "N_Expr": G,
        "N_Sinsuff": int(mres["n_single_states"]),
        "N_Within_GT": n_wi,
        "N_Comp_GT": n_cp,
        "N_Unident_GT": n_un,
        "Unident_FC_Cov20": (un_joint_hit / k20) if n_un > 0 else np.nan,
        "Unident_N_FDR05": un_fdr05_hit if n_un > 0 else np.nan,
        "Unident_CallRate_FDR05": (un_fdr05_hit / n_un) if n_un > 0 else np.nan,
        "PureWithin_Rec20": (wi_joint_hit / n_wi) if n_wi > 0 else np.nan,
        "PureWithin_WTop20": (wi_wtop_hit / n_wi) if n_wi > 0 else np.nan,
        "PureWithin_FDR05": (wi_fdr05_hit / n_wi) if n_wi > 0 else np.nan,
        "Combined_Power_Cov20": float(ev["Power_cov20"]),
        "FAR10": float(ev["FAR_cov10"]),
        "FAR20": float(ev["FAR_cov20"]),
        "AURC": float(ev["AURC_AllExpressed"]),
        "FAR_FDR05": float(ev["FAR_FDR05"]) if int(fdr05.sum()) > 0 else np.nan,
        "N_Called_FDR05": int(fdr05.sum()),
        "N_Indep_Within": n_ind_wi,
        "N_Indep_SingleArm": n_ind_un,
        "Indep_WiRec20": (ind_joint_hit / n_ind_wi) if n_ind_wi > 0 else np.nan,
        "Indep_WTop20": (ind_wtop_hit / n_ind_wi) if n_ind_wi > 0 else np.nan,
        "Indep_WiFDR05": (ind_wi_fdr05 / n_ind_wi) if n_ind_wi > 0 else np.nan,
        "Indep_SingleArm_WTop20": (ind_un_wtop_hit / n_ind_un) if n_ind_un > 0 else np.nan,
        "Indep_SingleArm_FDR05_N": ind_un_fdr05 if n_ind_un > 0 else np.nan,
        "MaxErr": float(mres["max_err"]),
    }


def summarize_jk_strict(full_val: float, blk_vals: list[float], df: int, lower_is_better: bool = True):
    """Strict zero-denominator discipline: if full_val or ANY block is NaN -> return NaN (NEVER fake 0.00!)."""
    arr = np.asarray(blk_vals, dtype=np.float64)
    if (not np.isfinite(full_val)) or (not np.all(np.isfinite(arr))):
        return np.nan, np.nan, np.nan, "N/E (0 pos)"
    M = len(arr)
    mean_b = float(np.mean(arr))
    se = float(np.sqrt(((M - 1.0) / M) * np.sum((arr - mean_b) ** 2)))
    tc = float(t_dist.ppf(0.975, df=df))
    wins = int(np.sum(arr < 0)) if lower_is_better else int(np.sum(arr > 0))
    return round(full_val, 4), round(full_val - tc * se, 4), round(full_val + tc * se, 4), f"{wins}/{M}"


def main():
    t0 = time.time()
    verify_locked_v2()
    proto_sha = hashlib.sha256((OUT / "V26_Protocol_Sinsuff_CorrectedEndpoints_And_AbstainingBaselines.md").read_bytes()).hexdigest()
    print(f"[V26 PROTOCOL SHA256] {proto_sha}", flush=True)

    # ==========================================================================
    # 1. LOAD E-MTAB-10026 (96 DONORS, 214,362 CELLS, 192-ADT) & EXPORT FIXTURE
    # ==========================================================================
    print("\n[1] Loading E-MTAB-10026 96-donor cohort & extracting exact sufficient-stats fixture...", flush=True)
    Xr3_raw, g3_names, m3 = load_hao_10x3p_healthy_reference(BENCH)
    g3_map = {g: i for i, g in enumerate(g3_names)}
    ref_set = set(str(g) for g in g3_names)
    del Xr3_raw, m3; gc.collect()

    a = ad.read_h5ad(BASE / "data/external_emtab10026/haniffa21.processed.h5ad", backed="r")
    obs_all = a.obs.copy()
    ab_mask = (a.var["feature_types"].astype(str) == "Antibody Capture").to_numpy()
    ab_names = a.var_names[ab_mask].tolist()
    rna_names = a.var_names[~ab_mask].to_numpy()
    ab_idx = np.where(ab_mask)[0]
    rna_idx = np.where(~ab_mask)[0]
    cand_idx = np.where((obs_all["Status"].isin(["Covid", "Healthy"]) & (obs_all["Resample"].astype(str) == "Initial") & obs_all["Site"].isin(["Cambridge", "Ncl"])).to_numpy())[0]
    shared_pairs = [(iq, g3_map[g], g) for iq, g in enumerate(rna_names) if g in g3_map]
    q_shared_abs = rna_idx[np.array([p[0] for p in shared_pairs], dtype=np.int32)]
    shared_gene_names = np.array([p[2] for p in shared_pairs], dtype=object)

    X_adt_cand = np.zeros((len(cand_idx), len(ab_idx)), dtype=np.float32)
    q_lib_cand = np.zeros(len(cand_idx), dtype=np.float64)
    gene_nnz = np.zeros(len(q_shared_abs), dtype=np.int64)
    for s in range(0, len(cand_idx), 40000):
        e = min(len(cand_idx), s + 40000)
        blk = a.layers["raw"][cand_idx[s:e], :]
        blk_csr = blk.tocsr() if sp.issparse(blk) else sp.csr_matrix(blk)
        X_adt_cand[s:e] = blk_csr[:, ab_idx].toarray().astype(np.float32)
        q_lib_cand[s:e] = np.asarray(blk_csr[:, rna_idx].sum(axis=1)).ravel()
        gene_nnz += np.asarray((blk_csr[:, q_shared_abs] > 0).sum(axis=0)).ravel().astype(np.int64)

    sub_obs = obs_all.iloc[cand_idx].copy()
    sub_obs["adt_sum"] = X_adt_cand.sum(axis=1)
    don_stats = sub_obs.groupby(["patient_id", "Status", "Site", "Sex", "Age_interval"], observed=True).agg(
        n_cells=("adt_sum", "size"), frac_adt=("adt_sum", lambda x: float((x > 0).mean()))
    ).reset_index()
    good_dons = don_stats[(don_stats["frac_adt"] >= 0.90) & (don_stats["n_cells"] >= 200)]
    keep_rel = (sub_obs["patient_id"].isin(good_dons["patient_id"]).to_numpy()) & (sub_obs["adt_sum"].to_numpy() > 0)
    rng_cap = np.random.default_rng(42)
    rel_idx_all = np.where(keep_rel)[0]
    pids_elig = sub_obs["patient_id"].astype(str).to_numpy()[rel_idx_all]
    cap_rel = np.sort(np.concatenate([
        np.sort(rng_cap.choice(rel_idx_all[pids_elig == pid], size=2500, replace=False)) if (pids_elig == pid).sum() > 2500 else rel_idx_all[pids_elig == pid]
        for pid in sorted(good_dons["patient_id"].astype(str).unique())
    ]))
    final_abs_idx = cand_idx[cap_rel]
    X_adt = X_adt_cand[cap_rel]
    q_full_lib = q_lib_cand[cap_rel]
    sub = sub_obs.iloc[cap_rel].reset_index(drop=True)
    del X_adt_cand, q_lib_cand, obs_all, sub_obs; gc.collect()

    top3k = np.sort(np.argsort(-gene_nnz)[:3000])
    sel_q_abs = q_shared_abs[top3k]
    genes_3k = shared_gene_names[top3k].astype(str)
    chunks_q = []
    for s in range(0, len(final_abs_idx), 40000):
        e = min(len(final_abs_idx), s + 40000)
        blk = a.layers["raw"][final_abs_idx[s:e], :][:, sel_q_abs]
        chunks_q.append(blk.tocsr().astype(np.float32) if sp.issparse(blk) else sp.csr_matrix(blk, dtype=np.float32))
    Xq_cp, _ = normalize_log1p_cp10k(sp.vstack(chunks_q, format="csr"), lib_sizes=q_full_lib)
    a.file.close(); del chunks_q; gc.collect()

    mk_ex = np.array([
        (g not in CANONICAL_LINEAGE_MARKERS)
        and (not str(g).startswith(("MT-", "RPL", "RPS", "HLA-", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM")))
        for g in genes_3k
    ], dtype=bool)
    d_q = sub["patient_id"].astype(str).to_numpy()
    c_q = (sub["Status"].astype(str) == "Covid").to_numpy().astype(np.int32)
    d_meta = sub.groupby("patient_id", observed=True).first().reset_index()
    d_meta["patient_id"] = d_meta["patient_id"].astype(str)
    d_meta = d_meta.set_index("patient_id")
    age_vals = np.array([parse_age_mid(x) for x in d_meta["Age_interval"]], dtype=np.float64)
    cov_df = pd.DataFrame({
        "Site_Ncl": (d_meta["Site"].astype(str) == "Ncl").astype(np.float64).to_numpy(),
        "Sex_Male": (d_meta["Sex"].astype(str) == "Male").astype(np.float64).to_numpy(),
        "Age_z": (age_vals - age_vals.mean()) / max(age_vals.std(), 1e-6),
    }, index=d_meta.index)

    uniq_d = sorted(np.unique(d_q).tolist())
    d_is_case = np.array([bool(d_meta.loc[d, "Status"] == "Covid") for d in uniq_d])
    d_sites = np.array([str(d_meta.loc[d, "Site"]) for d in uniq_d])
    blk_map = build_21_stratified_blocks(uniq_d, d_is_case, d_sites)
    d_blks = np.array([blk_map[d] for d in uniq_d], dtype=np.int32)

    Az, A_iso = norm_adt_isotype_z(X_adt, ab_names)
    amap = {n: i for i, n in enumerate(ab_names)}
    y_can12, st12 = gate_pure_192adt_canonical_12state(Az, A_iso, ab_names)
    del X_adt, A_iso; gc.collect()

    y_cd169 = y_can12.copy(); y_cd169[(Az[:, amap["AB_CD14"]] > 0.45) & (Az[:, amap["AB_SIGLEC1"]] > 1.0)] = 12
    y_cd169_str = y_can12.copy(); y_cd169_str[(Az[:, amap["AB_CD14"]] > 0.45) & (Az[:, amap["AB_SIGLEC1"]] > 1.5)] = 12
    fc_vals = sub["full_clustering"].astype(str).values
    fc_u = sorted(np.unique(fc_vals).tolist()); fc2i = {s: i for i, s in enumerate(fc_u)}
    y_fullcl = np.array([fc2i[s] for s in fc_vals], dtype=np.int32)

    # Extract exact donor x state sufficient-stats matrices ONCE (bit-exact to cell-level!)
    s_can12 = extract_donor_state_sums(Xq_cp, d_q, c_q, labels_to_onehot(y_can12, 12))
    s_cd169 = extract_donor_state_sums(Xq_cp, d_q, c_q, labels_to_onehot(y_cd169, 13))
    s_cd169s = extract_donor_state_sums(Xq_cp, d_q, c_q, labels_to_onehot(y_cd169_str, 13))
    s_fullcl = extract_donor_state_sums(Xq_cp, d_q, c_q, labels_to_onehot(y_fullcl, len(fc_u)))

    # Verify bit-exact parity against cell-level covariate_adjusted_3way_eb!
    cell_chk = covariate_adjusted_3way_eb(Xq_cp, d_q, c_q, labels_to_onehot(y_cd169, 13), donor_covariates=cov_df.loc[uniq_d])
    st_chk = run_eb_from_stats(stats_from_arrays(s_cd169["uniq_donors"], s_cd169["d_case"], s_cd169["wsum_mat"], s_cd169["sum_expr"]), cov_df, "OpenKit_3Way")
    parity_err = float(np.max(np.abs(cell_chk["est_within"] - st_chk["est_within"])))
    assert parity_err < 1e-13, f"Sufficient-stats parity error too high: {parity_err}"
    print(f"  [PARITY OK] Cell-level vs Sufficient-Stats max|diff| = {parity_err:.2e}", flush=True)

    # Save compact standalone E-MTAB-10026 fixture (~8 MB compressed!)
    np.savez_compressed(
        OUT / "V26_Fixture_EMTAB10026_96d_SufficientStats.npz",
        uniq_donors=np.array(uniq_d),
        d_case=d_is_case,
        d_blocks=d_blks,
        cov_Site_Ncl=cov_df.loc[uniq_d, "Site_Ncl"].to_numpy(),
        cov_Sex_Male=cov_df.loc[uniq_d, "Sex_Male"].to_numpy(),
        cov_Age_z=cov_df.loc[uniq_d, "Age_z"].to_numpy(),
        genes_3k=genes_3k,
        mk_ex=mk_ex,
        st12_names=np.array(st12),
        wsum_can12=s_can12["wsum_mat"],
        sum_can12=s_can12["sum_expr"].astype(np.float32),
        wsum_cd169=s_cd169["wsum_mat"],
        sum_cd169=s_cd169["sum_expr"].astype(np.float32),
        wsum_cd169s=s_cd169s["wsum_mat"],
        sum_cd169s=s_cd169s["sum_expr"].astype(np.float32),
        fc_names=np.array(fc_u),
        wsum_fullcl=s_fullcl["wsum_mat"],
        sum_fullcl=s_fullcl["sum_expr"].astype(np.float32),
    )
    del Xq_cp, Az; gc.collect()

    # Build all E-MTAB scenarios cleanly in donor x state space (exact!)
    hlt_idx = [i for i, cc in enumerate(d_is_case) if not cc]
    emtab_scenarios = [
        ("TierA_Natural_ZeroDel", "EMTAB_Pure192ADT_CD169hi", "Natural (36v3d, 2107v8c)", s_cd169["wsum_mat"], s_cd169["sum_expr"]),
        ("TierA_Natural_ZeroDel", "EMTAB_Pure192ADT_CD169hi_Strict", "Natural (13v0d, 172v2c)", s_cd169s["wsum_mat"], s_cd169s["sum_expr"]),
        ("TierA_Natural_ZeroDel", "EMTAB_Clinical_FullClustering", "Natural (9 S_insuff incl. B_malig)", s_fullcl["wsum_mat"], s_fullcl["sum_expr"]),
    ]
    for st_name, st_idx in [("Platelet_CD41", 8), ("Plasmablast", 7), ("RBC_CD235ab", 9), ("CD14_Mono", 1)]:
        w0 = s_can12["wsum_mat"].copy(); se0 = s_can12["sum_expr"].copy()
        for hi in hlt_idx:
            w0[hi, st_idx] = 0.0; se0[hi, st_idx, :] = 0.0
        emtab_scenarios.append(("TierB_Controlled_PureADT", f"Ctrl_Asym_{st_name}_0Hlt", "Controlled 0 Hlt donors", w0, se0))
        keep_1h = next((hi for hi in hlt_idx if s_can12["wsum_mat"][hi, st_idx] >= 2.0), None)
        if keep_1h is not None:
            w1 = s_can12["wsum_mat"].copy(); se1 = s_can12["sum_expr"].copy()
            for hi in hlt_idx:
                if hi != keep_1h:
                    w1[hi, st_idx] = 0.0; se1[hi, st_idx, :] = 0.0
            emtab_scenarios.append(("TierB_Controlled_PureADT", f"Ctrl_Asym_{st_name}_1Hlt", f"Controlled 1 Hlt ({uniq_d[keep_1h]})", w1, se1))

    sentinel_panels = {
        "EMTAB_Pure192ADT_CD169hi": ("CD14_Mono_CD169hi", ["SIGLEC1", "IFI44L", "ISG15", "MX1", "IFIT1", "IFIT3", "RSAD2", "OAS1", "IFI6", "EPSTI1"]),
        "EMTAB_Clinical_FullClustering": ("B_malignant", ["CD79A", "CD79B", "MS4A1", "CD19", "TCL1A", "BANK1", "IGHM", "CD74", "HLA-DRA"]),
        "Ctrl_Asym_Platelet_CD41_0Hlt": ("Platelet_CD41", ["PPBP", "PF4", "NRGN", "GP9", "TUBB1", "ITGA2B", "TREML1", "CAVIN2", "TPM4"]),
        "Ctrl_Asym_Plasmablast_0Hlt": ("Plasmablast", ["MZB1", "JCHAIN", "XBP1", "IGHA1", "IGHG1", "IGHG3", "SSR4", "DERL3", "SDC1"]),
        "Ctrl_Asym_RBC_CD235ab_0Hlt": ("RBC_CD235ab", ["HBB", "HBA1", "HBA2", "ALAS2", "AHSP", "SLC25A37", "SNCA"]),
        "Ctrl_Asym_CD14_Mono_0Hlt": ("CD14_Mono", ["S100A8", "S100A9", "S100A12", "CD14", "VCAN", "LYZ", "FCN1", "MNDA"]),
    }
    methods = ["2W_Forced", "2W_DropReNorm", "2W_Shared2IUT", "OpenKit_3Way"]
    main_rows, jk_rows, sentinel_rows = [], [], []
    jk_targets = {
        "EMTAB_Pure192ADT_CD169hi", "EMTAB_Clinical_FullClustering",
        "Ctrl_Asym_Platelet_CD41_0Hlt", "Ctrl_Asym_Plasmablast_0Hlt",
        "Ctrl_Asym_RBC_CD235ab_0Hlt", "Ctrl_Asym_CD14_Mono_0Hlt",
    }

    print("\n[2] Running 4-Method Comparison + Independent Stratified-OLS Truth + 21-Block Symmetric JKs on E-MTAB-10026...", flush=True)
    for tier, sname, sdesc, wmat, semat in emtab_scenarios:
        st_full = stats_from_arrays(uniq_d, d_is_case, wmat, semat)
        gt = run_eb_from_stats(st_full, cov_df, "OpenKit_3Way")
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        icls, isgn = independent_stratified_ols_truth(st_full, cov_df, gt["shared_mask"])

        m_out = {m: run_eb_from_stats(st_full, cov_df, m) for m in methods}
        full_mets = {}
        for gsn, gmsk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            for m in methods:
                met = tie_safe_metrics(m_out[m], gt, icls, isgn, gmsk)
                if gsn == "AllExpressed":
                    full_mets[m] = met
                row = {
                    "Cohort": "EMTAB10026_96d_192ADT", "Tier": tier, "Scenario": sname,
                    "Support_Desc": sdesc, "GeneSet": gsn, "Method": m,
                    "N_Donors": len(uniq_d), "N_Cells": int(round(wmat.sum())),
                }
                for k, v in met.items():
                    if isinstance(v, float) and np.isfinite(v):
                        row[k] = round(v, 4) if k != "MaxErr" else float(f"{v:.2e}")
                    else:
                        row[k] = v
                main_rows.append(row)

        if sname in sentinel_panels:
            st_lbl, g_list = sentinel_panels[sname]
            g2i = {g: i for i, g in enumerate(genes_3k)}
            for gn in g_list:
                if gn not in g2i:
                    continue
                gi = g2i[gn]
                sentinel_rows.append({
                    "Scenario": sname, "SingleArm_State": st_lbl, "Gene": gn,
                    "GT_b_within": round(float(gt["est_within"][gi]), 3),
                    "GT_b_unident": round(float(gt["est_unident"][gi]), 3),
                    "2W_Forced_FDR": float(f"{m_out['2W_Forced']['fdr_dom_within'][gi]:.2e}"),
                    "2W_DropReNorm_FDR": float(f"{m_out['2W_DropReNorm']['fdr_dom_within'][gi]:.2e}"),
                    "2W_Shared2IUT_FDR": float(f"{m_out['2W_Shared2IUT']['fdr_dom_within'][gi]:.2e}"),
                    "OpenKit_3Way_FDR": float(f"{m_out['OpenKit_3Way']['fdr_dom_within'][gi]:.2e}"),
                    "2W_Forced_Call": "Within_Called" if m_out["2W_Forced"]["fdr_dom_within"][gi] <= 0.05 else "Abstain",
                    "2W_DropReNorm_Call": "Within_Called" if m_out["2W_DropReNorm"]["fdr_dom_within"][gi] <= 0.05 else "Abstain",
                    "OpenKit_3Way_Call": "Within_Called" if m_out["OpenKit_3Way"]["fdr_dom_within"][gi] <= 0.05 else "Abstain",
                })

        if sname in jk_targets:
            # 100% Symmetric 21-Block Paired JK: OpenKit_3Way minus each comparator!
            blk_diffs = {comp: {k: [] for k in ["PureWi20", "WTop20", "WiFDR05", "IndepWi20", "IndepWTop20", "FAR10", "AURC", "UnidFC20"]} for comp in methods[:3]}
            for b_drop in range(21):
                km = (d_blks != b_drop)
                duj = [uniq_d[i] for i in np.where(km)[0]]
                stj = stats_from_arrays(duj, d_is_case[km], wmat[km], semat[km])
                gtj = run_eb_from_stats(stj, cov_df, "OpenKit_3Way")
                emj = (0.5 * (gtj["e_case"] + gtj["e_ctrl"]) > 0.10)
                icj, isgj = independent_stratified_ols_truth(stj, cov_df, gtj["shared_mask"])
                mj = {m: tie_safe_metrics(run_eb_from_stats(stj, cov_df, m), gtj, icj, isgj, emj) for m in methods}
                m3 = mj["OpenKit_3Way"]
                for comp in methods[:3]:
                    mc = mj[comp]
                    blk_diffs[comp]["PureWi20"].append((m3["PureWithin_Rec20"] - mc["PureWithin_Rec20"]) * 100.0)
                    blk_diffs[comp]["WTop20"].append((m3["PureWithin_WTop20"] - mc["PureWithin_WTop20"]) * 100.0)
                    blk_diffs[comp]["WiFDR05"].append((m3["PureWithin_FDR05"] - mc["PureWithin_FDR05"]) * 100.0)
                    blk_diffs[comp]["IndepWi20"].append((m3["Indep_WiRec20"] - mc["Indep_WiRec20"]) * 100.0)
                    blk_diffs[comp]["IndepWTop20"].append((m3["Indep_WTop20"] - mc["Indep_WTop20"]) * 100.0)
                    blk_diffs[comp]["FAR10"].append((m3["FAR10"] - mc["FAR10"]) * 100.0)
                    blk_diffs[comp]["AURC"].append(m3["AURC"] - mc["AURC"])
                    blk_diffs[comp]["UnidFC20"].append((m3["Unident_FC_Cov20"] - mc["Unident_FC_Cov20"]) * 100.0)

            f3 = full_mets["OpenKit_3Way"]
            for comp in methods[:3]:
                fc = full_mets[comp]
                pw_pt, pw_lo, pw_hi, pw_w = summarize_jk_strict((f3["PureWithin_Rec20"] - fc["PureWithin_Rec20"]) * 100.0, blk_diffs[comp]["PureWi20"], 20, False)
                wt_pt, wt_lo, wt_hi, wt_w = summarize_jk_strict((f3["PureWithin_WTop20"] - fc["PureWithin_WTop20"]) * 100.0, blk_diffs[comp]["WTop20"], 20, False)
                f5_pt, f5_lo, f5_hi, _ = summarize_jk_strict((f3["PureWithin_FDR05"] - fc["PureWithin_FDR05"]) * 100.0, blk_diffs[comp]["WiFDR05"], 20, False)
                iw_pt, iw_lo, iw_hi, iw_w = summarize_jk_strict((f3["Indep_WiRec20"] - fc["Indep_WiRec20"]) * 100.0, blk_diffs[comp]["IndepWi20"], 20, False)
                it_pt, it_lo, it_hi, it_w = summarize_jk_strict((f3["Indep_WTop20"] - fc["Indep_WTop20"]) * 100.0, blk_diffs[comp]["IndepWTop20"], 20, False)
                f10_pt, f10_lo, f10_hi, f10_w = summarize_jk_strict((f3["FAR10"] - fc["FAR10"]) * 100.0, blk_diffs[comp]["FAR10"], 20, True)
                au_pt, au_lo, au_hi, au_w = summarize_jk_strict(f3["AURC"] - fc["AURC"], blk_diffs[comp]["AURC"], 20, True)
                un_pt, un_lo, un_hi, un_w = summarize_jk_strict((f3["Unident_FC_Cov20"] - fc["Unident_FC_Cov20"]) * 100.0, blk_diffs[comp]["UnidFC20"], 20, True)
                jk_rows.append({
                    "Cohort": "EMTAB10026_96d_192ADT", "Tier": tier, "Scenario": sname,
                    "Comparator": comp, "N_Unident_GT": f3["N_Unident_GT"],
                    "Resampling": "21-blk Site x Status JK (df=20, 100% Symmetric)",
                    "Delta_PureWi20_pp": pw_pt, "CI95_PureWi20_Lo": pw_lo, "CI95_PureWi20_Hi": pw_hi, "Wins_PureWi20": pw_w,
                    "Delta_WTop20_pp": wt_pt, "CI95_WTop20_Lo": wt_lo, "CI95_WTop20_Hi": wt_hi, "Wins_WTop20": wt_w,
                    "Delta_WiFDR05_pp": f5_pt, "CI95_WiFDR05_Lo": f5_lo, "CI95_WiFDR05_Hi": f5_hi,
                    "Delta_IndepWi20_pp": iw_pt, "CI95_IndepWi20_Lo": iw_lo, "CI95_IndepWi20_Hi": iw_hi, "Wins_IndepWi20": iw_w,
                    "Delta_IndepWTop20_pp": it_pt, "CI95_IndepWTop20_Lo": it_lo, "CI95_IndepWTop20_Hi": it_hi, "Wins_IndepWTop20": it_w,
                    "Delta_FAR10_pp": f10_pt, "CI95_FAR10_Lo": f10_lo, "CI95_FAR10_Hi": f10_hi, "Wins_FAR10": f10_w,
                    "Delta_AURC": au_pt, "CI95_AURC_Lo": au_lo, "CI95_AURC_Hi": au_hi, "Wins_AURC": au_w,
                    "Delta_UnidFC20_pp": un_pt, "CI95_UnidFC20_Lo": un_lo, "CI95_UnidFC20_Hi": un_hi, "Wins_UnidFC20": un_w,
                })
        print(f"  [EMTAB OK] {sname:32s} | N_Unid={full_mets['OpenKit_3Way']['N_Unident_GT']:3d} | PureWi20 (2WF/2WD/2WS/3W) = "
              f"{full_mets['2W_Forced']['PureWithin_Rec20']*100:5.1f}/{full_mets['2W_DropReNorm']['PureWithin_Rec20']*100:5.1f}/"
              f"{full_mets['2W_Shared2IUT']['PureWithin_Rec20']*100:5.1f}/{full_mets['OpenKit_3Way']['PureWithin_Rec20']*100:5.1f}% | "
              f"IndepWTop20 = {full_mets['2W_Forced']['Indep_WTop20']*100:4.1f}/{full_mets['2W_DropReNorm']['Indep_WTop20']*100:4.1f}/"
              f"{full_mets['2W_Shared2IUT']['Indep_WTop20']*100:4.1f}/{full_mets['OpenKit_3Way']['Indep_WTop20']*100:4.1f}%", flush=True)

    # ==========================================================================
    # 2. WILK SEQ-WELL (13 DONORS, NATURAL ZERO-DELETION ACTIVATED GRANULOCYTE)
    # ==========================================================================
    print("\n[3] Running Wilk Seq-Well (13d, Activated Granulocyte) + exporting fixture...", flush=True)
    aw = ad.read_h5ad(BENCH / "GSE150728/blish_covid_authorQC_official.h5ad")
    Xw_raw = (aw.raw.X if aw.raw is not None else aw.X).tocsr().astype(np.float32)
    w_genes = aw.raw.var_names.astype(str).values if aw.raw is not None else aw.var_names.astype(str).values
    w_lib = np.asarray(Xw_raw.sum(axis=1)).ravel().astype(np.float64)
    w_sh_idx = np.array([i for i, g in enumerate(w_genes) if g in ref_set], dtype=np.int32)
    Xw_sh = Xw_raw[:, w_sh_idx]; w_sh_genes = w_genes[w_sh_idx]
    w_top3k = np.argsort(-np.asarray((Xw_sh > 0).sum(axis=0)).ravel())[:3000]
    Xw_cp, _ = normalize_log1p_cp10k(Xw_sh[:, w_top3k].tocsr(), lib_sizes=w_lib)
    w_g3k = w_sh_genes[w_top3k].astype(str)
    w_mk_ex = np.array([
        (g not in CANONICAL_LINEAGE_MARKERS) and (not g.startswith(("MT-", "RPL", "RPS", "HLA-", "IGKC", "IGH", "IGL")))
        for g in w_g3k
    ], dtype=bool)
    dw = aw.obs["Donor"].astype(str).values
    cw = (aw.obs["Status"].astype(str).values == "COVID").astype(np.int32)
    wf_vals = aw.obs["cell.type.fine"].astype(str).values
    wf_u = sorted(np.unique(wf_vals).tolist()); wf2i = {s: i for i, s in enumerate(wf_u)}
    Ww = labels_to_onehot(np.array([wf2i[s] for s in wf_vals], dtype=np.int32), len(wf_u))
    s_wilk = extract_donor_state_sums(Xw_cp, dw, cw, Ww)

    np.savez_compressed(
        OUT / "V26_Fixture_Wilk13d_SufficientStats.npz",
        uniq_donors=np.array(s_wilk["uniq_donors"]),
        d_case=s_wilk["d_case"],
        genes_3k=w_g3k,
        mk_ex=w_mk_ex,
        state_names=np.array(wf_u),
        wsum_mat=s_wilk["wsum_mat"],
        sum_expr=s_wilk["sum_expr"].astype(np.float32),
    )

    st_w = stats_from_arrays(s_wilk["uniq_donors"], s_wilk["d_case"], s_wilk["wsum_mat"], s_wilk["sum_expr"])
    gtw = run_eb_from_stats(st_w, None, "OpenKit_3Way")
    emw = (0.5 * (gtw["e_case"] + gtw["e_ctrl"]) > 0.10)
    icw, isgw = independent_stratified_ols_truth(st_w, None, gtw["shared_mask"])
    mw_out = {m: run_eb_from_stats(st_w, None, m) for m in methods}
    fw_mets = {}
    for gsn, gmsk in [("AllExpressed", emw), ("MarkerExcluded", emw & w_mk_ex)]:
        for m in methods:
            met = tie_safe_metrics(mw_out[m], gtw, icw, isgw, gmsk)
            if gsn == "AllExpressed":
                fw_mets[m] = met
            row = {
                "Cohort": "Wilk_13d_SeqWell", "Tier": "TierA_Natural_ZeroDel",
                "Scenario": "Wilk_Natural_ActivatedGranulocyte", "Support_Desc": "Natural (6v1d, 200v6c)",
                "GeneSet": gsn, "Method": m, "N_Donors": len(s_wilk["uniq_donors"]), "N_Cells": len(dw),
            }
            for k, v in met.items():
                row[k] = (round(v, 4) if k != "MaxErr" else float(f"{v:.2e}")) if (isinstance(v, float) and np.isfinite(v)) else v
            main_rows.append(row)

    # 13-Donor Symmetric LOO JK on Wilk
    n_dw = len(s_wilk["uniq_donors"])
    w_diffs = {comp: {k: [] for k in ["PureWi20", "WTop20", "WiFDR05", "IndepWi20", "IndepWTop20", "FAR10", "AURC", "UnidFC20"]} for comp in methods[:3]}
    for di in range(n_dw):
        km = np.ones(n_dw, dtype=bool); km[di] = False
        duj = [s_wilk["uniq_donors"][i] for i in np.where(km)[0]]
        stj = stats_from_arrays(duj, s_wilk["d_case"][km], s_wilk["wsum_mat"][km], s_wilk["sum_expr"][km])
        gtj = run_eb_from_stats(stj, None, "OpenKit_3Way")
        emj = (0.5 * (gtj["e_case"] + gtj["e_ctrl"]) > 0.10)
        icj, isgj = independent_stratified_ols_truth(stj, None, gtj["shared_mask"])
        mj = {m: tie_safe_metrics(run_eb_from_stats(stj, None, m), gtj, icj, isgj, emj) for m in methods}
        m3 = mj["OpenKit_3Way"]
        for comp in methods[:3]:
            mc = mj[comp]
            w_diffs[comp]["PureWi20"].append((m3["PureWithin_Rec20"] - mc["PureWithin_Rec20"]) * 100.0)
            w_diffs[comp]["WTop20"].append((m3["PureWithin_WTop20"] - mc["PureWithin_WTop20"]) * 100.0)
            w_diffs[comp]["WiFDR05"].append((m3["PureWithin_FDR05"] - mc["PureWithin_FDR05"]) * 100.0)
            w_diffs[comp]["IndepWi20"].append((m3["Indep_WiRec20"] - mc["Indep_WiRec20"]) * 100.0)
            w_diffs[comp]["IndepWTop20"].append((m3["Indep_WTop20"] - mc["Indep_WTop20"]) * 100.0)
            w_diffs[comp]["FAR10"].append((m3["FAR10"] - mc["FAR10"]) * 100.0)
            w_diffs[comp]["AURC"].append(m3["AURC"] - mc["AURC"])
            w_diffs[comp]["UnidFC20"].append((m3["Unident_FC_Cov20"] - mc["Unident_FC_Cov20"]) * 100.0)
    f3w = fw_mets["OpenKit_3Way"]
    for comp in methods[:3]:
        fc = fw_mets[comp]
        pw_pt, pw_lo, pw_hi, pw_w = summarize_jk_strict((f3w["PureWithin_Rec20"] - fc["PureWithin_Rec20"]) * 100.0, w_diffs[comp]["PureWi20"], n_dw - 1, False)
        wt_pt, wt_lo, wt_hi, wt_w = summarize_jk_strict((f3w["PureWithin_WTop20"] - fc["PureWithin_WTop20"]) * 100.0, w_diffs[comp]["WTop20"], n_dw - 1, False)
        f5_pt, f5_lo, f5_hi, _ = summarize_jk_strict((f3w["PureWithin_FDR05"] - fc["PureWithin_FDR05"]) * 100.0, w_diffs[comp]["WiFDR05"], n_dw - 1, False)
        iw_pt, iw_lo, iw_hi, iw_w = summarize_jk_strict((f3w["Indep_WiRec20"] - fc["Indep_WiRec20"]) * 100.0, w_diffs[comp]["IndepWi20"], n_dw - 1, False)
        it_pt, it_lo, it_hi, it_w = summarize_jk_strict((f3w["Indep_WTop20"] - fc["Indep_WTop20"]) * 100.0, w_diffs[comp]["IndepWTop20"], n_dw - 1, False)
        f10_pt, f10_lo, f10_hi, f10_w = summarize_jk_strict((f3w["FAR10"] - fc["FAR10"]) * 100.0, w_diffs[comp]["FAR10"], n_dw - 1, True)
        au_pt, au_lo, au_hi, au_w = summarize_jk_strict(f3w["AURC"] - fc["AURC"], w_diffs[comp]["AURC"], n_dw - 1, True)
        un_pt, un_lo, un_hi, un_w = summarize_jk_strict((f3w["Unident_FC_Cov20"] - fc["Unident_FC_Cov20"]) * 100.0, w_diffs[comp]["UnidFC20"], n_dw - 1, True)
        jk_rows.append({
            "Cohort": "Wilk_13d_SeqWell", "Tier": "TierA_Natural_ZeroDel",
            "Scenario": "Wilk_Natural_ActivatedGranulocyte", "Comparator": comp, "N_Unident_GT": f3w["N_Unident_GT"],
            "Resampling": "13-Donor LOO JK (df=12, 100% Symmetric)",
            "Delta_PureWi20_pp": pw_pt, "CI95_PureWi20_Lo": pw_lo, "CI95_PureWi20_Hi": pw_hi, "Wins_PureWi20": pw_w,
            "Delta_WTop20_pp": wt_pt, "CI95_WTop20_Lo": wt_lo, "CI95_WTop20_Hi": wt_hi, "Wins_WTop20": wt_w,
            "Delta_WiFDR05_pp": f5_pt, "CI95_WiFDR05_Lo": f5_lo, "CI95_WiFDR05_Hi": f5_hi,
            "Delta_IndepWi20_pp": iw_pt, "CI95_IndepWi20_Lo": iw_lo, "CI95_IndepWi20_Hi": iw_hi, "Wins_IndepWi20": iw_w,
            "Delta_IndepWTop20_pp": it_pt, "CI95_IndepWTop20_Lo": it_lo, "CI95_IndepWTop20_Hi": it_hi, "Wins_IndepWTop20": it_w,
            "Delta_FAR10_pp": f10_pt, "CI95_FAR10_Lo": f10_lo, "CI95_FAR10_Hi": f10_hi, "Wins_FAR10": f10_w,
            "Delta_AURC": au_pt, "CI95_AURC_Lo": au_lo, "CI95_AURC_Hi": au_hi, "Wins_AURC": au_w,
            "Delta_UnidFC20_pp": un_pt, "CI95_UnidFC20_Lo": un_lo, "CI95_UnidFC20_Hi": un_hi, "Wins_UnidFC20": un_w,
        })

    # ==========================================================================
    # 3. BMMC 134-ADT CaseOnly_EmergentState — 4-METHOD AUDIT (END-TO-END RNA & 134-ADT)
    # ==========================================================================
    print("\n[4] Running BMMC 134-ADT CaseOnly_EmergentState 4-method audit + exporting fixture...", flush=True)
    adata_b = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (adata_b.var["feature_types"].astype(str) == "GEX").to_numpy()
    adt_m = (adata_b.var["feature_types"].astype(str) == "ADT").to_numpy()
    X_gex = adata_b.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in adata_b.layers else adata_b.X[:, gex_m].tocsr().astype(np.float32)
    X_adt_b = adata_b.layers["counts"][:, adt_m].tocsr().astype(np.float32) if "counts" in adata_b.layers else adata_b.X[:, adt_m].tocsr().astype(np.float32)
    sites_b = adata_b.obs["Site"].astype(str).to_numpy()
    donor_id_b = adata_b.obs["DonorID"].astype(str).to_numpy()
    donor_num_b = adata_b.obs["DonorNumber"].astype(str).to_numpy()
    major_b = np.array([map_bmmc_major(c) for c in adata_b.obs["cell_type"].astype(str).to_numpy()])
    keep_b = major_b != "Other"
    X_gex = X_gex[keep_b]; full_lib_b = np.asarray(X_gex.sum(axis=1)).ravel().astype(np.float64)
    X_adt_raw = X_adt_b[keep_b].toarray().astype(np.float32)
    major_b = major_b[keep_b]; sites_b = sites_b[keep_b]; donor_id_b = donor_id_b[keep_b]; donor_num_b = donor_num_b[keep_b]
    state_names_b = sorted(np.unique(major_b).tolist()); st2i_b = {s: i for i, s in enumerate(state_names_b)}
    y_author_b = np.array([st2i_b[s] for s in major_b], dtype=np.int32)
    la_b = np.log1p(X_adt_raw); adt_clr_b = la_b - la_b.mean(axis=1, keepdims=True)

    bmmc_rows = []
    bmmc_fixture = {}
    for fn, ref_m, q_m in [
        ("FoldA_TestD6toD9", np.isin(sites_b, ["site1", "site2"]), np.isin(sites_b, ["site3", "site4"]) & (donor_num_b != "donor1")),
        ("FoldB_TestD2toD5", np.isin(sites_b, ["site3", "site4"]), np.isin(sites_b, ["site1", "site2"]) & (donor_num_b != "donor1")),
    ]:
        nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
        keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
        Xg_r, Xg_q = X_gex[ref_m][:, keep_g].tocsr(), X_gex[q_m][:, keep_g].tocsr()
        lib_r, lib_q = full_lib_b[ref_m], full_lib_b[q_m]
        d_r, d_q_b, s_q_b = donor_id_b[ref_m], donor_id_b[q_m], sites_b[q_m]
        y_auth_r = y_author_b[ref_m]
        a_r, a_q = adt_clr_b[ref_m], adt_clr_b[q_m]
        mu_a, sd_a = a_r.mean(0, keepdims=True), a_r.std(0, keepdims=True) + 1e-6
        az_r, az_q = np.clip((a_r - mu_a) / sd_a, -8, 8), np.clip((a_q - mu_a) / sd_a, -8, 8)
        y_adt_r = np.zeros(len(y_auth_r), dtype=np.int32)
        for td in np.unique(d_r):
            clf = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r[d_r != td], y_auth_r[d_r != td])
            y_adt_r[d_r == td] = clf.predict(az_r[d_r == td])
        y_adt_q = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r, y_auth_r).predict(az_q).astype(np.int32)
        _, Xr_log_fl = normalize_log1p_cp10k_with_full_lib(Xg_r, lib_r)

        rng_b = np.random.default_rng(2026)
        X_sc, yq, dq, cq, fl_sc = construct_zero_borrowing_scenario(
            Xg_q, y_adt_q, d_q_b, s_q_b, state_names_b, "CaseOnly_EmergentState", rng_b,
            n_cells_per_donor=1200, asymmetric_site=False, full_lib_q=lib_q,
        )
        Xq_cp_b, Xq_log_b = normalize_log1p_cp10k_with_full_lib(X_sc, fl_sc)
        s_gt_b = extract_donor_state_sums(Xq_cp_b, dq, cq, labels_to_onehot(yq, len(state_names_b)))
        st_gt_b = stats_from_arrays(s_gt_b["uniq_donors"], s_gt_b["d_case"], s_gt_b["wsum_mat"], s_gt_b["sum_expr"])
        gt_b = run_eb_from_stats(st_gt_b, None, "OpenKit_3Way")
        em_b = (0.5 * (gt_b["e_case"] + gt_b["e_ctrl"]) > 0.10)
        ic_b, isg_b = independent_stratified_ols_truth(st_gt_b, None, gt_b["shared_mask"])

        bmmc_fixture[f"{fn}_donors"] = np.array(s_gt_b["uniq_donors"])
        bmmc_fixture[f"{fn}_d_case"] = s_gt_b["d_case"]
        bmmc_fixture[f"{fn}_gt_wsum"] = s_gt_b["wsum_mat"]
        bmmc_fixture[f"{fn}_gt_sum"] = s_gt_b["sum_expr"].astype(np.float32)

        for rname, omits in [("Omit_Myeloid", ["Myeloid_Mono_DC"]), ("Omit_Myeloid_and_B", ["Myeloid_Mono_DC", "B_Lineage"])]:
            om_idx = [st2i_b[o] for o in omits]; km_r = ~np.isin(y_adt_r, om_idx)
            pres = sorted(np.unique(y_adt_r[km_r]).tolist()); remap = {old: new for new, old in enumerate(pres)}
            yr_c = np.array([remap[v] for v in y_adt_r[km_r]], dtype=np.int32); st_c = [state_names_b[old] for old in pres]
            mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], yr_c, d_r[km_r], st_c)
            pr = mdl.predict_query(Xq_log_b, enable_anchor_recenter=True)
            y_ok, K_ok = discover_ood_clusters_group_blind(Xq_log_b, pr["y_pred"], pr["is_ood"], len(st_c), dq, n_ood_clusters=4, min_cells_per_cluster=200, seed=42)
            s_ok_b = extract_donor_state_sums(Xq_cp_b, dq, cq, labels_to_onehot(y_ok, K_ok))
            bmmc_fixture[f"{fn}_{rname}_ok_wsum"] = s_ok_b["wsum_mat"]
            bmmc_fixture[f"{fn}_{rname}_ok_sum"] = s_ok_b["sum_expr"].astype(np.float32)

            for wtag, s_use in [("OpenKit_RNA_EndToEnd", s_ok_b), ("Exact_134ADT_Labels", s_gt_b)]:
                st_use = stats_from_arrays(s_use["uniq_donors"], s_use["d_case"], s_use["wsum_mat"], s_use["sum_expr"])
                for m in methods:
                    mo = run_eb_from_stats(st_use, None, m)
                    met = tie_safe_metrics(mo, gt_b, ic_b, isg_b, em_b)
                    row = {"Fold": fn, "RefRegime": rname, "Label_Source": wtag, "Method": m}
                    for k, v in met.items():
                        row[k] = (round(v, 4) if k != "MaxErr" else float(f"{v:.2e}")) if (isinstance(v, float) and np.isfinite(v)) else v
                    bmmc_rows.append(row)

    np.savez_compressed(OUT / "V26_Fixture_BMMC_CaseOnly_SufficientStats.npz", **bmmc_fixture)

    df_main = pd.DataFrame(main_rows)
    df_jk = pd.DataFrame(jk_rows)
    df_sent = pd.DataFrame(sentinel_rows)
    df_bmmc = pd.DataFrame(bmmc_rows)

    df_main.to_csv(OUT / "V26_Sinsuff_4Method_IndependentValidation.tsv", sep="\t", index=False)
    df_jk.to_csv(OUT / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv", sep="\t", index=False)
    df_sent.to_csv(OUT / "V26_Sinsuff_SentinelGenes_Audit.tsv", sep="\t", index=False)
    df_bmmc.to_csv(OUT / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv", sep="\t", index=False)

    print("\n=== BMMC CaseOnly_EmergentState 4-METHOD MEAN SUMMARY ===")
    print(df_bmmc.groupby(["Label_Source", "Method"])[["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "PureWithin_FDR05"]].mean().round(4).to_string())

    print("\n=== E-MTAB & WILK SYMMETRIC JK SUMMARY (OpenKit_3Way minus Comparator) ===")
    cols_p = ["Scenario", "Comparator", "N_Unident_GT", "Delta_PureWi20_pp", "CI95_PureWi20_Lo", "CI95_PureWi20_Hi", "Delta_IndepWTop20_pp", "Delta_FAR10_pp", "CI95_FAR10_Lo", "CI95_FAR10_Hi", "Delta_UnidFC20_pp", "Wins_UnidFC20"]
    print(df_jk[cols_p].to_string(index=False))

    print(f"\n[V26 4-METHOD VALIDATION & STANDALONE FIXTURES COMPLETE in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
