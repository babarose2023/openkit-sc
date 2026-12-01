#!/usr/bin/env python3
"""
P2_OpenKit_v28_01_min_group_prop_and_wls_denovo_audit.py
================================================================================
Two rigorous empirical audits addressing pre-submission independent peer review:

PART A (Table S57): Proportion-Adaptive S_insuff Support (`min_group_prop`) in
  Large-Cohort End-to-End RNA Transfer (E-MTAB-10026, 96 donors, 214,362 cells)
  - Sweeps `min_group_prop` in {0.0, 0.002, 0.005, 0.01, 0.02} across all 6
    frozen RNA architectures (OpenKit Open/Closed, scANVI OpenOOD, scPoli OpenOOD,
    scAdam OpenOOD, scAdam 1-Bin) on:
      1. Untouched Natural 96-donor cohort (CanGate & CrossSite; AllExpressed & MarkerExcluded)
      2. Controlled Truly-Absent CD14_Mono (ADT + Author CD14 removed from Healthy -> pure RNA bleed-through)
      3. Controlled Pure-192ADT CD14_Mono (exact Table S53 ADT-only removal, exposing ADT-vs-RNA discordance)
      4. Controlled Pure-192ADT Plasmablast, RBC_CD235ab, Platelet_CD41
  - Also checks cross-cohort specificity on BMMC 16-omission & Wilk Seq-Well (13d).

PART B (Table S58):
  1. Donor-Weighted Least Squares (WLS) Sensitivity & Theorem 2 Generalization:
     - Equal-donor OLS (w_d = 1, default) vs sqrt-cell-count WLS (w_d = sqrt(N_d))
       vs cell-count WLS (w_d = N_d) under shared WLS projection P_{X,W} = (X^T W X)^+ X^T W.
     - Verifies exact machine-precision Theorem 2 conservation (<= 1e-14) and effect
       concordance (Pearson r of beta_within & t_dom_within) on E-MTAB-10026 (96d, 12.5x
       donor cell-count spread), Wilk Seq-Well (13d, uncapped ~10x spread), and BMMC (30 combos).
  2. De Novo Unsupervised Harmony + Leiden Clustering + Stratified Pseudobulk DE:
     - Strictly group-blind PCA (30 PCs) + donor-only Harmony + Leiden (res=0.5, 0.8),
       evaluated with BOTH:
         (a) Classical stratified per-cluster donor pseudobulk EB (limma-voom-style precision-
             weighted per-cluster log-CPM Smyth EB, aggregated by proportion-weighted meta-t AND
             Cauchy/min-p omnibus test — mirroring muscat/limma-voom workflows), and
         (b) OpenKit Theorem 2 3-Way EB-IUT plugged onto the exact same de novo Leiden clusters.
     - Evaluated on E-MTAB-10026 (96d, CanGate & CrossSite), Wilk Seq-Well (13d), and
       BMMC GSE194122 (Fold A & Fold B: 16 omission, 10 complete, 4 emergent combos).

Outputs:
  - results/v17_sprint_audit/V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv
  - results/v17_sprint_audit/V28_TableS58_DeNovoHarmonyLeiden_And_DonorWLS_Audit.tsv
================================================================================
"""

from __future__ import annotations

import gc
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
import harmonypy as hm
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy.stats import norm, pearsonr, spearmanr, t as t_dist
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
OUT = BASE / "results/v17_sprint_audit"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))

from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    labels_to_onehot,
    normalize_log1p_cp10k,
    pack_3way_eb_method,
    run_openkit_v2,
)
from openkit_sc.inference import (
    EPS_CP10K,
    _compute_donor_sufficient_stats,
    bh_fdr,
    build_donor_design_matrix,
    exact_3way_kitagawa_from_weights,
    smyth_empirical_bayes_ols,
)
from openkit_sc.pipeline import discover_ood_clusters_group_blind
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import (
    construct_zero_borrowing_scenario,
    map_bmmc_major,
    normalize_log1p_cp10k_with_full_lib,
)
from P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation import (
    gate_pure_192adt_canonical_12state,
    gate_pure_192adt_cross_site_12state,
    norm_adt_isotype_z,
    parse_age_mid,
)


# ==============================================================================
# 1. FAST CACHED THEOREM 2 ENGINE WITH `min_group_prop` AND OPTIONAL DONOR WLS
# ==============================================================================

def theorem2_eb_from_stats(
    st: dict,
    donor_covariates: pd.DataFrame | None = None,
    min_group_prop: float = 0.0,
    donor_weights: np.ndarray | None = None,
    eps: float = EPS_CP10K,
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    min_donor_cell_weight: float = 2.0,
    expr_min_mean: float = 0.05,
) -> dict:
    """Direct call into production openkit_sc v2.1.0 `covariate_adjusted_3way_eb`."""
    return covariate_adjusted_3way_eb(
        None, None, None, None,
        donor_covariates=donor_covariates,
        eps=eps,
        min_cells_per_group=min_cells_per_group,
        min_donors_per_group=min_donors_per_group,
        min_donor_cell_weight=min_donor_cell_weight,
        expr_min_mean=expr_min_mean,
        min_group_prop=min_group_prop,
        donor_weights=donor_weights,
        _cached_stats=st,
    )


# ==============================================================================
# 2. DE NOVO UNSUPERVISED HARMONY + LEIDEN & STRATIFIED PSEUDOBULK (LIMMA-VOOM/EB)
# ==============================================================================

def run_denovo_harmony_leiden(
    X_log,
    donors: np.ndarray,
    resolution: float = 0.5,
    n_hvgs: int = 1200,
    n_pcs: int = 30,
    seed: int = 42,
) -> tuple[np.ndarray, int, float]:
    """
    Strictly group-blind unsupervised de novo clustering (ZERO reference atlas,
    ZERO disease labels): HVG selection -> SVD PCA (30 PCs) -> donor-only Harmony ->
    Scanpy kNN graph (k=15) -> Leiden clustering.
    """
    t0 = time.time()
    n_cells, n_genes = X_log.shape
    # Fast variance-based HVG selection on sparse X_log
    if sp.issparse(X_log):
        mean = np.asarray(X_log.mean(axis=0)).ravel()
        mean_sq = np.asarray(X_log.multiply(X_log).mean(axis=0)).ravel()
        var = np.maximum(mean_sq - mean ** 2, 0.0)
    else:
        var = np.var(X_log, axis=0)
    nh = min(n_hvgs, n_genes)
    hvg_idx = np.sort(np.argsort(-var)[:nh])
    Xh = X_log[:, hvg_idx].toarray().astype(np.float32) if sp.issparse(X_log) else np.asarray(X_log[:, hvg_idx], dtype=np.float32)
    mu = Xh.mean(axis=0, keepdims=True)
    sd = Xh.std(axis=0, keepdims=True) + 1e-6
    Xh = np.clip((Xh - mu) / sd, -8.0, 8.0)

    npc = min(n_pcs, nh - 1, n_cells - 1)
    Z = TruncatedSVD(n_components=npc, random_state=seed).fit_transform(Xh).astype(np.float64)

    uniq_d = np.unique(donors)
    if len(uniq_d) >= 2:
        ho = hm.run_harmony(
            Z, pd.DataFrame({"donor": pd.Categorical(donors)}), "donor",
            max_iter_harmony=10, random_state=seed, verbose=False,
        )
        Z_harm = np.asarray(ho.Z_corr, dtype=np.float32)
        if Z_harm.shape[0] != n_cells:
            Z_harm = Z_harm.T
    else:
        Z_harm = Z.astype(np.float32)

    ad_tmp = ad.AnnData(X=np.zeros((n_cells, 1), dtype=np.float32))
    ad_tmp.obsm["X_harmony"] = Z_harm
    sc.pp.neighbors(ad_tmp, use_rep="X_harmony", n_neighbors=15, random_state=seed)
    sc.tl.leiden(ad_tmp, resolution=resolution, random_state=seed, flavor="igraph", n_iterations=2)
    cats = ad_tmp.obs["leiden"].astype(str).to_numpy()
    uniq_c = sorted(np.unique(cats).tolist(), key=lambda x: int(x) if x.isdigit() else x)
    c2i = {c: i for i, c in enumerate(uniq_c)}
    y_leiden = np.array([c2i[c] for c in cats], dtype=np.int32)
    return y_leiden, len(uniq_c), time.time() - t0


def stratified_pseudobulk_limma_voom_eb(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    mode: str = "voom_meta",
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    min_donor_cell_weight: float = 2.0,
) -> dict:
    """
    Classical stratified per-cluster donor pseudobulk DE (limma-voom / muscat paradigm):
      - For each bilaterally supported cluster k in S_shared:
        computes per-donor log2(CP10K + 1) cluster pseudobulk expression across
        donors with >= min_donor_cell_weight cells in cluster k, fits covariate-adjusted
        Smyth Empirical Bayes moderated-t (precision-weighted by sqrt(N_{d,k}) for limma-voom
        style variance weighting).
      - Gene-level aggregation across clusters:
          * mode == 'voom_meta': cluster-proportion-weighted Stouffer/meta-t (z_meta = sum q_k t_k / sqrt(sum q_k^2))
          * mode == 'voom_omnibus': muscat-style minimum-p / Cauchy ACAT omnibus test across clusters
      - Note: Does NOT produce a conserved three-way additive identity or contrast against beta_shift!
        Returned in OpenKit result dict format (`score_dom_within`, `fdr_dom_within`, with
        `score_dom_shift = -1e6`, `fdr_dom_shift = 1.0`, matching Whole-cohort PB evaluation protocol).
    """
    st = _compute_donor_sufficient_stats(X_cp10k, donors, is_case, W)
    t1 = exact_3way_kitagawa_from_weights(
        None, None, None, None,
        min_cells_per_group=min_cells_per_group,
        min_donors_per_group=min_donors_per_group,
        min_donor_cell_weight=min_donor_cell_weight,
        _cached_stats=st,
    )
    wsum = st["wsum_mat"]      # (n_don, K)
    q_mat = st["q_mat"]        # (n_don, K)
    m_tensor = st["m_tensor"]  # (n_don, K, G) where m_{d,k} = (wsum_{d,k}/N_d) * mu_{d,k}
    e_mat = st["e_mat"]        # (n_don, G)
    n_don, K, G = m_tensor.shape
    shared_mask = t1["shared_mask"]
    uniq_donors = st["uniq_donors"]
    d_case = st["d_case"]

    X_full, _ = build_donor_design_matrix(uniq_donors, d_case, donor_covariates=donor_covariates)
    active_global = (e_mat.mean(axis=0) > 0.05)

    cluster_ts = []
    cluster_ps = []
    cluster_betas = []
    cluster_qs = []

    for k in np.where(shared_mask)[0]:
        valid = wsum[:, k] >= min_donor_cell_weight
        if int((valid & d_case).sum()) < 2 or int((valid & (~d_case)).sum()) < 2:
            continue
        Xk = X_full[valid]
        keep_cols = [0, 1]
        for j in range(2, Xk.shape[1]):
            if np.std(Xk[:, j]) > 1e-8:
                keep_cols.append(j)
        Xk = Xk[:, keep_cols]
        if Xk.shape[0] <= Xk.shape[1]:
            continue
        mu_dk = m_tensor[valid, k, :] / np.maximum(q_mat[valid, k, None], 1e-12)
        Y_log2 = np.log2(np.maximum(mu_dk, 0.0) + 1.0)
        wk = np.sqrt(np.maximum(wsum[valid, k], 1.0))
        wk = wk / np.mean(wk)
        sw = np.sqrt(wk)
        eb_k = smyth_empirical_bayes_ols(
            Y_log2 * sw[:, None], Xk * sw[:, None], coef_idx=1, active_mask=active_global
        )
        p_clip = np.clip(eb_k["p_two"], 1e-300, 1.0)
        z_mag = norm.isf(0.5 * p_clip)
        z_signed = np.sign(eb_k["t_mod"]) * z_mag
        cluster_ts.append(z_signed)
        cluster_ps.append(p_clip)
        cluster_betas.append(eb_k["beta"])
        cluster_qs.append(float(q_mat[:, k].mean()))

    if not cluster_ts:
        return {
            "score_dom_within": np.zeros(G),
            "score_dom_shift": np.full(G, -10.0),
            "fdr_dom_within": np.ones(G),
            "fdr_dom_shift": np.ones(G),
            "est_within": np.zeros(G),
            "est_shift": np.zeros(G),
            "max_err": np.nan,
            "n_shared_clusters": 0,
        }

    Z_mat = np.vstack(cluster_ts)     # (K_eff, G)
    P_mat = np.vstack(cluster_ps)     # (K_eff, G)
    B_mat = np.vstack(cluster_betas)  # (K_eff, G)
    q_vec = np.asarray(cluster_qs, dtype=np.float64)
    q_vec = q_vec / np.sum(q_vec)

    if mode == "voom_meta":
        z_meta = (q_vec @ Z_mat) / np.sqrt(np.sum(q_vec ** 2))
        p_gene = np.clip(2.0 * norm.sf(np.abs(z_meta)), 1e-300, 1.0)
        score_w = np.abs(z_meta)
        # Signed effect matches z_meta sign (guaranteeing pred_cls == "Within" & exact sign!)
        est_w = np.where(np.abs(z_meta) > 0, z_meta, 1e-12)
    elif mode == "voom_omnibus":
        cauchy_terms = np.where(P_mat < 1e-15, 1.0 / (np.pi * P_mat), np.tan((0.5 - P_mat) * np.pi))
        T_acat = q_vec @ cauchy_terms
        p_gene = np.where(T_acat > 1e15, 1.0 / (np.pi * T_acat), 0.5 - np.arctan(T_acat) / np.pi)
        p_gene = np.clip(p_gene, 1e-300, 1.0)
        score_w = norm.isf(0.5 * p_gene)
        # Sign from the most significant cluster per gene
        best_k = np.argmin(P_mat, axis=0)
        best_b = B_mat[best_k, np.arange(G)]
        est_w = np.where(np.abs(best_b) > 0, best_b, 1e-12)
    else:
        raise ValueError(mode)

    fdr_w = np.ones(G, dtype=np.float64)
    if active_global.any():
        fdr_w[active_global] = bh_fdr(p_gene[active_global])

    return {
        "score_dom_within": score_w,
        "score_dom_shift": np.full(G, -10.0, dtype=np.float64),
        "fdr_dom_within": fdr_w,
        "fdr_dom_shift": np.ones(G, dtype=np.float64),
        "est_within": est_w,
        "est_shift": np.zeros(G, dtype=np.float64),
        "max_err": np.nan,
        "n_shared_clusters": len(cluster_ts),
    }


def _gt_classes(gt: dict, expr_mask: np.ndarray, mag_thresh: float = 0.15) -> dict:
    b_sh = np.abs(gt["est_shift"])
    b_wi = np.abs(gt["est_within"])
    b_un = np.abs(gt["est_unident"])
    return {
        "comp": expr_mask & (b_sh >= mag_thresh) & (b_sh > 1.5 * np.maximum(b_wi, b_un)),
        "within": expr_mask & (b_wi >= mag_thresh) & (b_wi > 1.5 * np.maximum(b_sh, b_un)),
        "unident": expr_mask & (b_un >= mag_thresh) & (b_un > 1.25 * np.maximum(b_sh, b_wi)),
    }


def main():
    t0 = time.time()
    print("=" * 90)
    print("OPENKIT v28 EMPIRICAL AUDIT: (A) min_group_prop RNA S_insuff RESCUE + (B) WLS & DE NOVO LEIDEN")
    print("=" * 90, flush=True)

    # ==========================================================================
    # LOAD EXACT E-MTAB-10026 96-DONOR COHORT (BIT-EXACT WITH V24/V25/V26)
    # ==========================================================================
    print("\n[1] Loading frozen Hao 3' ref + exact E-MTAB-10026 96-donor cohort...", flush=True)
    Xr3_raw, g3_names, m3 = load_hao_10x3p_healthy_reference(BENCH)
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    r_full_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)
    st8 = sorted([s for s in np.unique(maj3) if s != "Other"])
    st8_map = {s: i for i, s in enumerate(st8)}
    day0_m = (m3["time"].astype(str) == "0").to_numpy()
    rng_ref = np.random.default_rng(42)
    keep_r = []
    for s in st8:
        idx_s = np.where(day0_m & (maj3 == s))[0]
        if len(idx_s) > 2500:
            idx_s = np.sort(rng_ref.choice(idx_s, size=2500, replace=False))
        keep_r.append(idx_s)
    keep_r = np.sort(np.concatenate(keep_r))
    y_ref = np.array([st8_map[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref = m3["donor"].astype(str).to_numpy()[keep_r]
    g3_map = {g: i for i, g in enumerate(g3_names)}
    ref_set = set(str(g) for g in g3_names)

    a = ad.read_h5ad(BASE / "data/external_emtab10026/haniffa21.processed.h5ad", backed="r")
    obs_all = a.obs.copy()
    ab_mask = (a.var["feature_types"].astype(str) == "Antibody Capture").to_numpy()
    rna_mask = ~ab_mask
    ab_names = a.var_names[ab_mask].tolist()
    rna_names = a.var_names[rna_mask].to_numpy()
    ab_idx = np.where(ab_mask)[0]
    rna_idx = np.where(rna_mask)[0]

    cand_mask = (
        obs_all["Status"].isin(["Covid", "Healthy"])
        & (obs_all["Resample"].astype(str) == "Initial")
        & (obs_all["Site"].isin(["Cambridge", "Ncl"]))
    ).to_numpy()
    cand_idx = np.where(cand_mask)[0]
    shared_pairs = [(iq, g3_map[g], g) for iq, g in enumerate(rna_names) if g in g3_map]
    q_shared_abs = rna_idx[np.array([p[0] for p in shared_pairs], dtype=np.int32)]
    r_shared_idx = np.array([p[1] for p in shared_pairs], dtype=np.int32)
    shared_gene_names = np.array([p[2] for p in shared_pairs], dtype=object)

    X_adt_cand = np.zeros((len(cand_idx), len(ab_idx)), dtype=np.float32)
    q_lib_cand = np.zeros(len(cand_idx), dtype=np.float64)
    gene_nnz = np.zeros(len(q_shared_abs), dtype=np.int64)
    bs = 40000
    for s in range(0, len(cand_idx), bs):
        e = min(len(cand_idx), s + bs)
        blk = a.layers["raw"][cand_idx[s:e], :]
        blk_csr = blk.tocsr() if sp.issparse(blk) else sp.csr_matrix(blk)
        X_adt_cand[s:e] = blk_csr[:, ab_idx].toarray().astype(np.float32)
        q_lib_cand[s:e] = np.asarray(blk_csr[:, rna_idx].sum(axis=1)).ravel()
        gene_nnz += np.asarray((blk_csr[:, q_shared_abs] > 0).sum(axis=0)).ravel().astype(np.int64)

    sub_obs = obs_all.iloc[cand_idx].copy()
    sub_obs["adt_sum"] = X_adt_cand.sum(axis=1)
    don_stats = sub_obs.groupby(["patient_id", "Status", "Site", "Sex", "Age_interval"], observed=True).agg(
        n_cells=("adt_sum", "size"), frac_adt=("adt_sum", lambda x: float((x > 0).mean())),
    ).reset_index()
    good_dons = don_stats[(don_stats["frac_adt"] >= 0.90) & (don_stats["n_cells"] >= 200)].copy()
    keep_rel = (sub_obs["patient_id"].isin(good_dons["patient_id"]).to_numpy()) & (sub_obs["adt_sum"].to_numpy() > 0)
    rng_cap = np.random.default_rng(42)
    rel_idx_all = np.where(keep_rel)[0]
    pids_elig = sub_obs["patient_id"].astype(str).to_numpy()[rel_idx_all]
    cap_sel = []
    for pid in sorted(good_dons["patient_id"].astype(str).unique()):
        ip = rel_idx_all[pids_elig == pid]
        if len(ip) > 2500:
            ip = np.sort(rng_cap.choice(ip, size=2500, replace=False))
        cap_sel.append(ip)
    cap_rel = np.sort(np.concatenate(cap_sel))
    final_abs_idx = cand_idx[cap_rel]
    X_adt = X_adt_cand[cap_rel]
    q_full_lib = q_lib_cand[cap_rel]
    sub = sub_obs.iloc[cap_rel].reset_index(drop=True)
    del X_adt_cand, q_lib_cand, obs_all, sub_obs
    gc.collect()

    top3k = np.sort(np.argsort(-gene_nnz)[:3000])
    sel_q_abs = q_shared_abs[top3k]
    sel_r_idx = r_shared_idx[top3k]
    genes_3k = shared_gene_names[top3k]
    chunks_q = []
    for s in range(0, len(final_abs_idx), bs):
        e = min(len(final_abs_idx), s + bs)
        blk = a.layers["raw"][final_abs_idx[s:e], :][:, sel_q_abs]
        chunks_q.append(blk.tocsr().astype(np.float32) if sp.issparse(blk) else sp.csr_matrix(blk, dtype=np.float32))
    Xq_raw = sp.vstack(chunks_q, format="csr")
    a.file.close()
    del chunks_q
    gc.collect()

    Xr_raw = Xr3_raw[keep_r][:, sel_r_idx].tocsr().astype(np.float32)
    del Xr3_raw, m3
    gc.collect()
    _, Xr_log = normalize_log1p_cp10k(Xr_raw, lib_sizes=r_full_lib[keep_r])
    Xq_cp, Xq_log = normalize_log1p_cp10k(Xq_raw, lib_sizes=q_full_lib)
    del Xr_raw, Xq_raw
    gc.collect()

    mk_ex = np.array([
        (g not in CANONICAL_LINEAGE_MARKERS)
        and (not str(g).startswith(("MT-", "RPL", "RPS", "HLA-", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM", "IGKV", "IGHV", "IGLV")))
        for g in genes_3k
    ], dtype=bool)

    d_q = sub["patient_id"].astype(str).to_numpy()
    c_q = (sub["Status"].astype(str) == "Covid").to_numpy().astype(np.int32)
    sites_q = sub["Site"].astype(str).to_numpy()
    init_cl_q = sub["initial_clustering"].astype(str).to_numpy()
    full_cl_q = sub["full_clustering"].astype(str).to_numpy()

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
    cov_all = cov_df.loc[uniq_d]

    Az, A_iso = norm_adt_isotype_z(X_adt, ab_names)
    y_can12, st12 = gate_pure_192adt_canonical_12state(Az, A_iso, ab_names)
    y_xsite12, _ = gate_pure_192adt_cross_site_12state(Az, init_cl_q, sites_q)
    del X_adt, A_iso, Az
    gc.collect()

    # Fit OpenKit transfer + load cached GPU RNA methods
    t_fit0 = time.time()
    mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    pr = mdl.predict_query(Xq_log, enable_anchor_recenter=True)
    y_ok_rna, K_ok_rna = discover_ood_clusters_group_blind(
        Xq_log, pr["y_pred"], pr["is_ood"], len(st8), d_q, n_ood_clusters=4, min_cells_per_cluster=200, seed=42
    )
    t_ok_wall = time.time() - t_fit0
    cache = np.load(OUT / "V24_EMTAB10026_GPU_MethodCache.npz", allow_pickle=True)
    print(f"  Loaded 214,362 cells & fitted OpenKit ({t_ok_wall:.1f}s) in {time.time()-t0:.1f}s total.", flush=True)

    # ==========================================================================
    # DIAGNOSTIC: WHY DID 1,220 HEALTHY CELLS STAY CD14_Mono IN PURE-ADT REMOVAL?
    # ==========================================================================
    mask_cd14_adt = ~((c_q == 0) & (y_can12 == 1))
    rem_hlt_cd14_rna = (c_q == 0) & mask_cd14_adt & (y_ok_rna == 1)
    print(f"\n[DIAG] Healthy cells left after ADT-gate CD14 removal yet predicted CD14_Mono by RNA: {int(rem_hlt_cd14_rna.sum())}")
    print("  Breakdown by author initial_clustering:")
    print(pd.Series(init_cl_q[rem_hlt_cd14_rna]).value_counts().head(8).to_string())
    print("  Breakdown by CanonicalGate y_can12:")
    print(pd.Series([st12[i] for i in y_can12[rem_hlt_cd14_rna]]).value_counts().head(8).to_string(), flush=True)

    # True absent CD14_Mono in Healthy (removing BOTH ADT-gated CD14_Mono AND author CD14/Mono_prolif)
    mask_cd14_true = ~((c_q == 0) & ((y_can12 == 1) | np.isin(init_cl_q, ["CD14", "Mono_prolif"])))
    rem_hlt_cd14_true = (c_q == 0) & mask_cd14_true & (y_ok_rna == 1)
    print(f"  After TRUE CD14 removal (ADT + Author CD14): Healthy RNA-predicted CD14_Mono = {int(rem_hlt_cd14_true.sum())} / {int(((c_q==0)&mask_cd14_true).sum())} ({rem_hlt_cd14_true.sum()/max(((c_q==0)&mask_cd14_true).sum(),1)*100:.3f}%)", flush=True)

    # ==========================================================================
    # PART A: `min_group_prop` SWEEP ON E-MTAB-10026 (Table S57)
    # ==========================================================================
    print("\n[2] Running Part A: Fast cached `min_group_prop` sweep across 6 RNA methods x 6 scenarios...", flush=True)
    rna_methods = [
        ("OpenKit_Open", y_ok_rna, K_ok_rna, st8 + [f"OOD_{i+1}" for i in range(K_ok_rna - len(st8))]),
        ("OpenKit_Closed", pr["y_pred"], len(st8), list(st8)),
        ("scANVI_OpenOOD", cache["sv_y_open"], int(cache["sv_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["sv_K_open"]) - len(st8))]),
        ("scPoli_OpenOOD", cache["scp_y_open"], int(cache["scp_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["scp_K_open"]) - len(st8))]),
        ("scAdam_OpenOOD", cache["sca_y_open"], int(cache["sca_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["sca_K_open"]) - len(st8))]),
        ("scAdam_1Bin", cache["sca_y_1bin"], int(cache["sca_K_1bin"]), st8 + ["Unknown_1Bin"]),
    ]

    mgp_grid = [0.0, 0.002, 0.005, 0.01, 0.02]
    emtab_scenarios = [
        ("Natural_96d_CanGate", np.ones(len(d_q), bool), y_can12, 12, "Pure192ADT_CanonicalGate"),
        ("Natural_96d_CrossSite", np.ones(len(d_q), bool), y_xsite12, 12, "Pure192ADT_CrossSite"),
        ("Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt", mask_cd14_true, y_can12, 12, "Pure192ADT_CanonicalGate"),
        ("Ctrl_Asym_CD14_Mono_PureADT_0Hlt", mask_cd14_adt, y_can12, 12, "Pure192ADT_CanonicalGate"),
        ("Ctrl_Asym_Plasmablast_0Hlt", ~((c_q == 0) & ((y_can12 == 7) | (init_cl_q == "Plasmablast"))), y_can12, 12, "Pure192ADT_CanonicalGate"),
        ("Ctrl_Asym_RBC_CD235ab_0Hlt", ~((c_q == 0) & ((y_can12 == 9) | (init_cl_q == "RBC"))), y_can12, 12, "Pure192ADT_CanonicalGate"),
    ]

    s57_rows = []
    # Also save OpenKit Natural mgp=0 vs mgp=0.005 gene diagnostics!
    nat_diag = {}

    for sc_name, mask, y_gt_all, K_gt, truth_lbl in emtab_scenarios:
        Xc = Xq_cp[mask]
        dc = d_q[mask]
        cc = c_q[mask]
        du = sorted(np.unique(dc).tolist())
        cov_c = cov_df.loc[du]

        st_gt = _compute_donor_sufficient_stats(Xc, dc, cc, labels_to_onehot(y_gt_all[mask], K_gt))
        gt = theorem2_eb_from_stats(st_gt, donor_covariates=cov_c, min_group_prop=0.0)
        em_all = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        em_mk = em_all & mk_ex
        cls_all = _gt_classes(gt, em_all)

        # Report exact OpenKit_Open q_ctrl for this scenario
        for m_lbl, y_m, K_m, m_names in rna_methods:
            Wm = labels_to_onehot(y_m[mask], K_m)
            st_m = _compute_donor_sufficient_stats(Xc, dc, cc, Wm)
            for mgp in mgp_grid:
                rm = theorem2_eb_from_stats(st_m, donor_covariates=cov_c, min_group_prop=mgp)
                sins_names = [m_names[k] for k in range(K_m) if rm["single_mask"][k] and (rm["tot_w_case"][k] > 0 or rm["tot_w_ctrl"][k] > 0)]
                sins_str = ";".join(sins_names) if sins_names else "None"

                if sc_name == "Natural_96d_CanGate" and m_lbl == "OpenKit_Open" and mgp in (0.0, 0.005, 0.01):
                    nat_diag[mgp] = (rm, gt, em_all)

                gene_sets = [("AllExpressed", em_all)]
                if sc_name in ("Natural_96d_CanGate", "Natural_96d_CrossSite", "Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt"):
                    gene_sets.append(("MarkerExcluded", em_mk))

                for gsn, gmsk in gene_sets:
                    ev = evaluate_tie_safe_risk_coverage(
                        {m_lbl: rm}, gt["est_shift"], gt["est_within"], gmsk, true_unident=gt["est_unident"]
                    ).iloc[0]
                    cls_g = _gt_classes(gt, gmsk)
                    fdr05 = gmsk & (rm["fdr_dom_within"] <= 0.05)
                    n_call05 = int(fdr05.sum())
                    n_un05 = int((fdr05 & cls_g["unident"]).sum())
                    n_wi05 = int((fdr05 & cls_g["within"]).sum())
                    n_wi_gt = int(cls_g["within"].sum())
                    n_un_gt = int(cls_g["unident"].sum())
                    # Pure within-state top-20% ranking recall
                    k20 = max(1, int(round(0.20 * int(gmsk.sum()))))
                    ord_w = np.argsort(-np.where(gmsk, rm["score_dom_within"], -1e18), kind="mergesort")
                    top20_w = np.zeros(len(gmsk), dtype=bool)
                    top20_w[ord_w[:k20]] = True
                    pw_wtop20 = float((top20_w & cls_g["within"]).sum()) / max(n_wi_gt, 1)

                    s57_rows.append({
                        "Cohort": "EMTAB10026_96d_192ADT",
                        "Scenario": sc_name,
                        "Truth_Ref": truth_lbl,
                        "GeneSet": gsn,
                        "RNA_Architecture": m_lbl,
                        "min_group_prop": mgp,
                        "N_Sinsuff_Triggered": int(rm["n_single_states"]),
                        "Sinsuff_States": sins_str,
                        "N_Within_GT": n_wi_gt,
                        "N_Unident_GT": n_un_gt,
                        "Unident_FC_Cov20": round(float(ev["Unident_FalseCall_Cov20"]), 4) if n_un_gt > 0 else np.nan,
                        "N_Unident_FDR05": n_un05 if n_un_gt > 0 else np.nan,
                        "FAR10": round(float(ev["FAR_cov10"]), 4),
                        "FAR20": round(float(ev["FAR_cov20"]), 4),
                        "AURC": round(float(ev["AURC_AllExpressed"]), 4),
                        "PureWithin_WTop20": round(pw_wtop20, 4),
                        "PureWithin_FDR05": round(n_wi05 / max(n_wi_gt, 1), 4),
                        "N_Called_FDR05": n_call05,
                        "FAR_FDR05": round(float(ev["FAR_FDR05"]), 4) if n_call05 > 0 else np.nan,
                        "Max_Conservation_Err": float(f"{rm['max_err']:.2e}"),
                    })

        # Print concise summary for this scenario (AllExpressed)
        sub_df = pd.DataFrame([r for r in s57_rows if r["Scenario"] == sc_name and r["GeneSet"] == "AllExpressed"])
        print(f"\n--- Part A Summary: {sc_name} (AllExpressed, N_Wi={sub_df['N_Within_GT'].iloc[0]}, N_Unid={sub_df['N_Unident_GT'].iloc[0]}) ---")
        print(sub_df[["RNA_Architecture", "min_group_prop", "N_Sinsuff_Triggered", "Sinsuff_States", "Unident_FC_Cov20", "N_Unident_FDR05", "FAR10", "AURC", "PureWithin_WTop20", "PureWithin_FDR05", "FAR_FDR05"]].to_string(index=False), flush=True)

    # Diagnostic on WHY Natural_96d_CanGate FAR10 improved at mgp=0.005!
    if 0.0 in nat_diag and 0.005 in nat_diag:
        r0, gt0, em0 = nat_diag[0.0]
        r5, _, _ = nat_diag[0.005]
        cls0 = _gt_classes(gt0, em0)
        k10 = int(round(0.10 * int(em0.sum())))
        top0 = np.argsort(-np.maximum(np.where(em0, r0["score_dom_within"], -1e18), np.where(em0, r0["score_dom_shift"], -1e18)))[:k10]
        top5 = np.argsort(-np.maximum(np.where(em0, r5["score_dom_within"], -1e18), np.where(em0, r5["score_dom_shift"], -1e18)))[:k10]
        pred_w0 = r0["score_dom_within"][top0] >= r0["score_dom_shift"][top0]
        pred_w5 = r5["score_dom_within"][top5] >= r5["score_dom_shift"][top5]
        err0 = np.where(pred_w0, ~cls0["within"][top0], ~cls0["comp"][top0])
        err5 = np.where(pred_w5, ~cls0["within"][top5], ~cls0["comp"][top5])
        removed_errs = set(top0[err0].tolist()) - set(top5[err5].tolist())
        ig_cnt = sum(1 for g in removed_errs if str(genes_3k[g]).startswith(("IG", "MZB1", "JCHAIN", "XBP1", "DERL3", "SSR4", "TNFRSF17")))
        print(f"\n[DIAG Natural_96d_CanGate mgp=0.0 -> 0.005]: Top-10% errors {int(err0.sum())}/{k10} ({err0.mean()*100:.1f}%) -> {int(err5.sum())}/{k10} ({err5.mean()*100:.1f}%)")
        print(f"  Removed top-10% false calls: {len(removed_errs)} genes (IG/Plasmablast markers among removed: {ig_cnt})")
        print("  Sample removed false-call genes:", [str(genes_3k[g]) for g in sorted(removed_errs)[:25]], flush=True)

    # ==========================================================================
    # PART B1 & B2 ON E-MTAB-10026: DONOR-WLS + DE NOVO HARMONY + LEIDEN
    # ==========================================================================
    print("\n[3] Running Part B on E-MTAB-10026 (Donor-WLS sensitivity + De Novo Harmony+Leiden)...", flush=True)
    s58_rows = []
    # Compute donor cell counts N_d aligned with uniq_d
    d_counts = pd.Series(d_q).value_counts().reindex(uniq_d).to_numpy(dtype=np.float64)
    print(f"  E-MTAB-10026 donor cell counts: min={int(d_counts.min())}, median={int(np.median(d_counts))}, max={int(d_counts.max())} ({d_counts.max()/d_counts.min():.1f}x spread)", flush=True)

    st_ok_nat = _compute_donor_sufficient_stats(Xq_cp, d_q, c_q, labels_to_onehot(y_ok_rna, K_ok_rna))
    st_ok_closed = _compute_donor_sufficient_stats(Xq_cp, d_q, c_q, labels_to_onehot(pr["y_pred"], len(st8)))

    # Run De Novo Harmony + Leiden (res=0.5 & res=0.8) on 214,362 cells (group-blind, ZERO reference!)
    leiden_cache = {}
    for res_val in [0.5, 0.8]:
        y_ld, K_ld, t_ld = run_denovo_harmony_leiden(Xq_log, d_q, resolution=res_val, n_hvgs=1200, n_pcs=30, seed=42)
        print(f"  E-MTAB-10026 De Novo Harmony+Leiden (res={res_val}): K={K_ld} clusters in {t_ld:.1f}s", flush=True)
        W_ld = labels_to_onehot(y_ld, K_ld)
        st_ld = _compute_donor_sufficient_stats(Xq_cp, d_q, c_q, W_ld)
        leiden_cache[res_val] = (W_ld, st_ld, K_ld, t_ld)

    for truth_lbl, y_gt_tr in [("Pure192ADT_CanonicalGate", y_can12), ("Pure192ADT_CrossSite", y_xsite12)]:
        st_gt = _compute_donor_sufficient_stats(Xq_cp, d_q, c_q, labels_to_onehot(y_gt_tr, 12))
        gt = theorem2_eb_from_stats(st_gt, donor_covariates=cov_all, min_group_prop=0.0)
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

        # (B1) Donor-WLS sensitivity on OpenKit_Open and OpenKit_Closed
        for arch_lbl, st_arch in [("OpenKit_Open", st_ok_nat), ("OpenKit_Closed", st_ok_closed)]:
            res_ols = theorem2_eb_from_stats(st_arch, donor_covariates=cov_all, donor_weights=None)
            for w_lbl, w_vec in [("OLS_EqualDonor", None), ("WLS_SqrtN", np.sqrt(d_counts)), ("WLS_CellCountN", d_counts)]:
                r_w = res_ols if w_vec is None else theorem2_eb_from_stats(st_arch, donor_covariates=cov_all, donor_weights=w_vec)
                ev = evaluate_tie_safe_risk_coverage({w_lbl: r_w}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).iloc[0]
                r_beta = float(pearsonr(res_ols["est_within"][em], r_w["est_within"][em])[0])
                rho_t = float(spearmanr(res_ols["score_dom_within"][em], r_w["score_dom_within"][em])[0])
                n_c05 = int((em & (r_w["fdr_dom_within"] <= 0.05)).sum())
                s58_rows.append({
                    "Audit_Type": "Donor_WLS_Sensitivity",
                    "Cohort": "EMTAB10026_96d",
                    "Regime_Truth": truth_lbl,
                    "Method": f"{arch_lbl}_{w_lbl}",
                    "N_Clusters_States": int(st_arch["q_mat"].shape[1]),
                    "Named_Ref_Alignment": "Yes",
                    "Exact_3Way_Conservation": "Yes",
                    "Max_Conservation_Err": float(f"{r_w['max_err']:.2e}"),
                    "FAR10": round(float(ev["FAR_cov10"]), 4),
                    "FAR20": round(float(ev["FAR_cov20"]), 4),
                    "AURC": round(float(ev["AURC_AllExpressed"]), 4),
                    "N_Called_FDR05": n_c05,
                    "FAR_FDR05": round(float(ev["FAR_FDR05"]), 4) if n_c05 > 0 else np.nan,
                    "BetaWithin_r_vs_OLS": round(r_beta, 4),
                    "ScoreDom_rho_vs_OLS": round(rho_t, 4),
                    "Wall_Sec": round(t_ok_wall, 2),
                })

        # (B2) De Novo Harmony + Leiden (Stratified limma-voom EB vs OpenKit 3-Way)
        for res_val, (W_ld, st_ld, K_ld, t_ld) in leiden_cache.items():
            # 1) De Novo Harmony+Leiden + OpenKit Theorem 2 3-Way
            r_ld3 = theorem2_eb_from_stats(st_ld, donor_covariates=cov_all)
            ev3 = evaluate_tie_safe_risk_coverage({"M": r_ld3}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).iloc[0]
            nc3 = int((em & (r_ld3["fdr_dom_within"] <= 0.05)).sum())
            s58_rows.append({
                "Audit_Type": "DeNovo_HarmonyLeiden_Comparison",
                "Cohort": "EMTAB10026_96d",
                "Regime_Truth": truth_lbl,
                "Method": f"DeNovo_HarmonyLeiden_r{res_val}_OpenKit3Way",
                "N_Clusters_States": K_ld,
                "Named_Ref_Alignment": "No (De novo)",
                "Exact_3Way_Conservation": "Yes",
                "Max_Conservation_Err": float(f"{r_ld3['max_err']:.2e}"),
                "FAR10": round(float(ev3["FAR_cov10"]), 4),
                "FAR20": round(float(ev3["FAR_cov20"]), 4),
                "AURC": round(float(ev3["AURC_AllExpressed"]), 4),
                "N_Called_FDR05": nc3,
                "FAR_FDR05": round(float(ev3["FAR_FDR05"]), 4) if nc3 > 0 else np.nan,
                "BetaWithin_r_vs_OLS": np.nan,
                "ScoreDom_rho_vs_OLS": np.nan,
                "Wall_Sec": round(t_ld, 2),
            })
            # 2) Classical Stratified Pseudobulk limma-voom EB (Prop-weighted Meta-t & ACAT Omnibus)
            for pmode, plbl in [("voom_meta", "StratVoomEB_Meta"), ("voom_omnibus", "StratVoomEB_Omnibus")]:
                t_s0 = time.time()
                r_pb = stratified_pseudobulk_limma_voom_eb(Xq_cp, d_q, c_q, W_ld, donor_covariates=cov_all, mode=pmode)
                t_pb = t_ld + (time.time() - t_s0)
                evp = evaluate_tie_safe_risk_coverage({"M": r_pb}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).iloc[0]
                ncp = int((em & (r_pb["fdr_dom_within"] <= 0.05)).sum())
                s58_rows.append({
                    "Audit_Type": "DeNovo_HarmonyLeiden_Comparison",
                    "Cohort": "EMTAB10026_96d",
                    "Regime_Truth": truth_lbl,
                    "Method": f"DeNovo_HarmonyLeiden_r{res_val}_{plbl}",
                    "N_Clusters_States": K_ld,
                    "Named_Ref_Alignment": "No (De novo)",
                    "Exact_3Way_Conservation": "No",
                    "Max_Conservation_Err": np.nan,
                    "FAR10": round(float(evp["FAR_cov10"]), 4),
                    "FAR20": round(float(evp["FAR_cov20"]), 4),
                    "AURC": round(float(evp["AURC_AllExpressed"]), 4),
                    "N_Called_FDR05": ncp,
                    "FAR_FDR05": round(float(evp["FAR_FDR05"]), 4) if ncp > 0 else np.nan,
                    "BetaWithin_r_vs_OLS": np.nan,
                    "ScoreDom_rho_vs_OLS": np.nan,
                    "Wall_Sec": round(t_pb, 2),
                })

    del Xq_cp, Xq_log, Xr_log, cache, leiden_cache
    gc.collect()

    # ==========================================================================
    # PART B ON WILK SEQ-WELL (13 DONORS, UNCAPPED DONOR SIZES!) + mgp CHECK
    # ==========================================================================
    print("\n[4] Running Wilk Seq-Well (13d): min_group_prop specificity + Donor-WLS + De Novo Harmony+Leiden...", flush=True)
    aw = ad.read_h5ad(BENCH / "GSE150728/blish_covid_authorQC_official.h5ad")
    Xw_raw = aw.raw.X if aw.raw is not None else aw.X
    w_genes = aw.raw.var_names.astype(str).values if aw.raw is not None else aw.var_names.astype(str).values
    Xw_raw = Xw_raw.tocsr().astype(np.float32) if sp.issparse(Xw_raw) else sp.csr_matrix(Xw_raw, dtype=np.float32)
    w_lib = np.asarray(Xw_raw.sum(axis=1)).ravel().astype(np.float64)
    w_sh_idx = np.array([i for i, g in enumerate(w_genes) if g in ref_set], dtype=np.int32)
    w_sh_genes = w_genes[w_sh_idx]
    w_det = np.asarray((Xw_raw[:, w_sh_idx] > 0).sum(axis=0)).ravel()
    w_top3k = np.sort(np.argsort(-w_det)[:3000])
    Xw_cp, Xw_log = normalize_log1p_cp10k(Xw_raw[:, w_sh_idx[w_top3k]].tocsr(), lib_sizes=w_lib)
    dw = aw.obs["Donor"].astype(str).values
    cw = (aw.obs["Status"].astype(str).values == "COVID").astype(np.int32)
    wc_vals = aw.obs["cell.type.coarse"].astype(str).values
    wc_u = sorted(np.unique(wc_vals).tolist())
    yw_gt = np.array([{s: i for i, s in enumerate(wc_u)}[s] for s in wc_vals], dtype=np.int32)

    # Fit Hao 8-state on shared Wilk genes
    Xr3_raw2, g3_names2, m3_2 = load_hao_10x3p_healthy_reference(BENCH)
    maj3_2 = map_hao_l2_to_8_leukocytes(m3_2["celltype.l2"].astype(str).to_numpy())
    r_lib2 = np.asarray(Xr3_raw2.sum(axis=1)).ravel().astype(np.float64)
    g3_map2 = {g: i for i, g in enumerate(g3_names2)}
    r_sel_w = np.array([g3_map2[g] for g in w_sh_genes[w_top3k]], dtype=np.int32)
    _, Xr_w_log = normalize_log1p_cp10k(Xr3_raw2[keep_r][:, r_sel_w].tocsr().astype(np.float32), lib_sizes=r_lib2[keep_r])
    del Xr3_raw2, m3_2
    gc.collect()

    t_w0 = time.time()
    mdl_w = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_w_log, y_ref, d_ref, st8)
    pr_w = mdl_w.predict_query(Xw_log, enable_anchor_recenter=True)
    y_ok_w, K_ok_w = discover_ood_clusters_group_blind(Xw_log, pr_w["y_pred"], pr_w["is_ood"], len(st8), dw, n_ood_clusters=4, seed=42)
    t_ok_w = time.time() - t_w0

    st_gt_w = _compute_donor_sufficient_stats(Xw_cp, dw, cw, labels_to_onehot(yw_gt, len(wc_u)))
    gt_w = theorem2_eb_from_stats(st_gt_w)
    em_w = (0.5 * (gt_w["e_case"] + gt_w["e_ctrl"]) > 0.10)
    st_ok_w = _compute_donor_sufficient_stats(Xw_cp, dw, cw, labels_to_onehot(y_ok_w, K_ok_w))
    dw_counts = pd.Series(dw).value_counts().reindex(st_ok_w["uniq_donors"]).to_numpy(dtype=np.float64)
    print(f"  Wilk 13d donor cell counts: min={int(dw_counts.min())}, max={int(dw_counts.max())} ({dw_counts.max()/dw_counts.min():.1f}x spread)", flush=True)

    # Check min_group_prop specificity on Wilk 13d (append to S57)
    w_names = st8 + [f"OOD_{i+1}" for i in range(K_ok_w - len(st8))]
    cls_w = _gt_classes(gt_w, em_w)
    for mgp in mgp_grid:
        rw = theorem2_eb_from_stats(st_ok_w, min_group_prop=mgp)
        evw = evaluate_tie_safe_risk_coverage({"M": rw}, gt_w["est_shift"], gt_w["est_within"], em_w, true_unident=gt_w["est_unident"]).iloc[0]
        sins_w = ";".join([w_names[k] for k in range(K_ok_w) if rw["single_mask"][k] and (rw["tot_w_case"][k] > 0 or rw["tot_w_ctrl"][k] > 0)]) or "None"
        f05 = em_w & (rw["fdr_dom_within"] <= 0.05)
        n_c05 = int(f05.sum())
        k20 = max(1, int(round(0.20 * int(em_w.sum()))))
        ord_w = np.argsort(-np.where(em_w, rw["score_dom_within"], -1e18), kind="mergesort")
        top20 = np.zeros(len(em_w), dtype=bool); top20[ord_w[:k20]] = True
        s57_rows.append({
            "Cohort": "Wilk_13d_SeqWell",
            "Scenario": "Natural_CrossPlatform_SeqWell",
            "Truth_Ref": "AuthorCoarse13",
            "GeneSet": "AllExpressed",
            "RNA_Architecture": "OpenKit_Open",
            "min_group_prop": mgp,
            "N_Sinsuff_Triggered": int(rw["n_single_states"]),
            "Sinsuff_States": sins_w,
            "N_Within_GT": int(cls_w["within"].sum()),
            "N_Unident_GT": int(cls_w["unident"].sum()),
            "Unident_FC_Cov20": np.nan,
            "N_Unident_FDR05": np.nan,
            "FAR10": round(float(evw["FAR_cov10"]), 4),
            "FAR20": round(float(evw["FAR_cov20"]), 4),
            "AURC": round(float(evw["AURC_AllExpressed"]), 4),
            "PureWithin_WTop20": round(float((top20 & cls_w["within"]).sum()) / max(int(cls_w["within"].sum()), 1), 4),
            "PureWithin_FDR05": round(float((f05 & cls_w["within"]).sum()) / max(int(cls_w["within"].sum()), 1), 4),
            "N_Called_FDR05": n_c05,
            "FAR_FDR05": round(float(evw["FAR_FDR05"]), 4) if n_c05 > 0 else np.nan,
            "Max_Conservation_Err": float(f"{rw['max_err']:.2e}"),
        })

    # Wilk WLS sensitivity
    r_ols_w = theorem2_eb_from_stats(st_ok_w)
    for w_lbl, w_vec in [("OLS_EqualDonor", None), ("WLS_SqrtN", np.sqrt(dw_counts)), ("WLS_CellCountN", dw_counts)]:
        r_ww = r_ols_w if w_vec is None else theorem2_eb_from_stats(st_ok_w, donor_weights=w_vec)
        evw = evaluate_tie_safe_risk_coverage({"M": r_ww}, gt_w["est_shift"], gt_w["est_within"], em_w, true_unident=gt_w["est_unident"]).iloc[0]
        nc = int((em_w & (r_ww["fdr_dom_within"] <= 0.05)).sum())
        s58_rows.append({
            "Audit_Type": "Donor_WLS_Sensitivity",
            "Cohort": "Wilk_13d_SeqWell",
            "Regime_Truth": "AuthorCoarse13",
            "Method": f"OpenKit_Open_{w_lbl}",
            "N_Clusters_States": K_ok_w,
            "Named_Ref_Alignment": "Yes",
            "Exact_3Way_Conservation": "Yes",
            "Max_Conservation_Err": float(f"{r_ww['max_err']:.2e}"),
            "FAR10": round(float(evw["FAR_cov10"]), 4),
            "FAR20": round(float(evw["FAR_cov20"]), 4),
            "AURC": round(float(evw["AURC_AllExpressed"]), 4),
            "N_Called_FDR05": nc,
            "FAR_FDR05": round(float(evw["FAR_FDR05"]), 4) if nc > 0 else np.nan,
            "BetaWithin_r_vs_OLS": round(float(pearsonr(r_ols_w["est_within"][em_w], r_ww["est_within"][em_w])[0]), 4),
            "ScoreDom_rho_vs_OLS": round(float(spearmanr(r_ols_w["score_dom_within"][em_w], r_ww["score_dom_within"][em_w])[0]), 4),
            "Wall_Sec": round(t_ok_w, 2),
        })

    # Wilk De Novo Harmony + Leiden
    for res_val in [0.5, 0.8]:
        y_lw, K_lw, t_lw = run_denovo_harmony_leiden(Xw_log, dw, resolution=res_val, seed=42)
        W_lw = labels_to_onehot(y_lw, K_lw)
        st_lw = _compute_donor_sufficient_stats(Xw_cp, dw, cw, W_lw)
        r_lw3 = theorem2_eb_from_stats(st_lw)
        ev3 = evaluate_tie_safe_risk_coverage({"M": r_lw3}, gt_w["est_shift"], gt_w["est_within"], em_w, true_unident=gt_w["est_unident"]).iloc[0]
        nc3 = int((em_w & (r_lw3["fdr_dom_within"] <= 0.05)).sum())
        s58_rows.append({
            "Audit_Type": "DeNovo_HarmonyLeiden_Comparison",
            "Cohort": "Wilk_13d_SeqWell",
            "Regime_Truth": "AuthorCoarse13",
            "Method": f"DeNovo_HarmonyLeiden_r{res_val}_OpenKit3Way",
            "N_Clusters_States": K_lw,
            "Named_Ref_Alignment": "No (De novo)",
            "Exact_3Way_Conservation": "Yes",
            "Max_Conservation_Err": float(f"{r_lw3['max_err']:.2e}"),
            "FAR10": round(float(ev3["FAR_cov10"]), 4),
            "FAR20": round(float(ev3["FAR_cov20"]), 4),
            "AURC": round(float(ev3["AURC_AllExpressed"]), 4),
            "N_Called_FDR05": nc3,
            "FAR_FDR05": round(float(ev3["FAR_FDR05"]), 4) if nc3 > 0 else np.nan,
            "BetaWithin_r_vs_OLS": np.nan,
            "ScoreDom_rho_vs_OLS": np.nan,
            "Wall_Sec": round(t_lw, 2),
        })
        for pmode, plbl in [("voom_meta", "StratVoomEB_Meta"), ("voom_omnibus", "StratVoomEB_Omnibus")]:
            t_s0 = time.time()
            r_pb = stratified_pseudobulk_limma_voom_eb(Xw_cp, dw, cw, W_lw, mode=pmode)
            t_pb = t_lw + (time.time() - t_s0)
            evp = evaluate_tie_safe_risk_coverage({"M": r_pb}, gt_w["est_shift"], gt_w["est_within"], em_w, true_unident=gt_w["est_unident"]).iloc[0]
            ncp = int((em_w & (r_pb["fdr_dom_within"] <= 0.05)).sum())
            s58_rows.append({
                "Audit_Type": "DeNovo_HarmonyLeiden_Comparison",
                "Cohort": "Wilk_13d_SeqWell",
                "Regime_Truth": "AuthorCoarse13",
                "Method": f"DeNovo_HarmonyLeiden_r{res_val}_{plbl}",
                "N_Clusters_States": K_lw,
                "Named_Ref_Alignment": "No (De novo)",
                "Exact_3Way_Conservation": "No",
                "Max_Conservation_Err": np.nan,
                "FAR10": round(float(evp["FAR_cov10"]), 4),
                "FAR20": round(float(evp["FAR_cov20"]), 4),
                "AURC": round(float(evp["AURC_AllExpressed"]), 4),
                "N_Called_FDR05": ncp,
                "FAR_FDR05": round(float(evp["FAR_FDR05"]), 4) if ncp > 0 else np.nan,
                "BetaWithin_r_vs_OLS": np.nan,
                "ScoreDom_rho_vs_OLS": np.nan,
                "Wall_Sec": round(t_pb, 2),
            })

    del aw, Xw_raw, Xw_cp, Xw_log, Xr_w_log
    gc.collect()

    # ==========================================================================
    # PART B ON BMMC GSE194122 (ALL 30 COMBOS: 16-OMIT, 10-COMPLETE, 4-EMERG)
    # ==========================================================================
    print("\n[5] Running BMMC GSE194122 (30 combos): De Novo Harmony+Leiden + Donor-WLS + mgp specificity...", flush=True)
    adata = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (adata.var["feature_types"].astype(str) == "GEX").to_numpy()
    adt_m = (adata.var["feature_types"].astype(str) == "ADT").to_numpy()
    X_gex = adata.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in adata.layers else adata.X[:, gex_m].tocsr().astype(np.float32)
    X_adt = adata.layers["counts"][:, adt_m].tocsr().astype(np.float32) if "counts" in adata.layers else adata.X[:, adt_m].tocsr().astype(np.float32)
    sites = adata.obs["Site"].astype(str).to_numpy()
    donor_id = adata.obs["DonorID"].astype(str).to_numpy()
    donor_num = adata.obs["DonorNumber"].astype(str).to_numpy()
    major = np.array([map_bmmc_major(c) for c in adata.obs["cell_type"].astype(str).to_numpy()])
    keep = major != "Other"
    X_gex = X_gex[keep]
    full_gex_lib = np.asarray(X_gex.sum(axis=1)).ravel().astype(np.float64)
    X_adt_raw = X_adt[keep].toarray().astype(np.float32)
    major, sites, donor_id, donor_num = major[keep], sites[keep], donor_id[keep], donor_num[keep]
    state_names = sorted(np.unique(major).tolist())
    st2i = {s: i for i, s in enumerate(state_names)}
    y_author = np.array([st2i[s] for s in major], dtype=np.int32)
    K_bm = len(state_names)
    la = np.log1p(X_adt_raw)
    adt_clr = la - la.mean(axis=1, keepdims=True)
    del adata, X_adt, X_adt_raw, la
    gc.collect()

    folds = [
        ("FoldA_TestD6toD9", np.isin(sites, ["site1", "site2"]), np.isin(sites, ["site3", "site4"]) & (donor_num != "donor1")),
        ("FoldB_TestD2toD5", np.isin(sites, ["site3", "site4"]), np.isin(sites, ["site1", "site2"]) & (donor_num != "donor1")),
    ]
    rng = np.random.default_rng(2026)
    bmmc_records = []
    bmmc_mgp_records = []

    for fold_name, ref_m, q_m in folds:
        nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
        keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
        Xg_r, Xg_q = X_gex[ref_m][:, keep_g].tocsr(), X_gex[q_m][:, keep_g].tocsr()
        lib_r, lib_q = full_gex_lib[ref_m], full_gex_lib[q_m]
        d_r, d_q_all, s_q_all = donor_id[ref_m], donor_id[q_m], sites[q_m]
        y_auth_r = y_author[ref_m]

        a_r, a_q = adt_clr[ref_m], adt_clr[q_m]
        mu_a, sd_a = a_r.mean(0, keepdims=True), a_r.std(0, keepdims=True) + 1e-6
        az_r, az_q = np.clip((a_r - mu_a) / sd_a, -8, 8), np.clip((a_q - mu_a) / sd_a, -8, 8)
        y_adt_r = np.zeros(len(y_auth_r), dtype=np.int32)
        for td in np.unique(d_r):
            tr_i, va_i = (d_r != td), (d_r == td)
            y_adt_r[va_i] = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r[tr_i], y_auth_r[tr_i]).predict(az_r[va_i])
        y_adt_q = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r, y_auth_r).predict(az_q).astype(np.int32)
        _, Xr_log_fl = normalize_log1p_cp10k_with_full_lib(Xg_r, lib_r)

        ref_regimes = [
            ("Complete_Ref", []),
            ("Omit_Myeloid", ["Myeloid_Mono_DC"]),
            ("Omit_Myeloid_and_B", ["Myeloid_Mono_DC", "B_Lineage"]),
        ]
        fitted = {}
        for rname, omits in ref_regimes:
            om_idx = [st2i[o] for o in omits]
            km_r = ~np.isin(y_adt_r, om_idx)
            fitted[rname] = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], y_adt_r[km_r], d_r[km_r], state_names)

        scenarios = [
            ("Pure_Composition", False),
            ("Pure_WithinState", False),
            ("Mixed_Comp_And_Within", False),
            ("Asymmetric_SiteShift_PureComp", True),
            ("CaseOnly_EmergentState", False),
        ]
        for sc_name, asym in scenarios:
            sc_type = "Pure_Composition" if sc_name == "Asymmetric_SiteShift_PureComp" else sc_name
            X_sc, y_sc, d_sc, c_sc, fl_sc = construct_zero_borrowing_scenario(
                Xg_q, y_adt_q, d_q_all, s_q_all, state_names, sc_type, rng,
                n_cells_per_donor=1200, asymmetric_site=asym, full_lib_q=lib_q,
            )
            Xcp_fl, Xlog_fl = normalize_log1p_cp10k_with_full_lib(X_sc, fl_sc)
            gt = covariate_adjusted_3way_eb(Xcp_fl, d_sc, c_sc, labels_to_onehot(y_sc, K_bm))
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

            # De novo Harmony+Leiden runs ONCE per scenario (independent of reference atlas!)
            y_l5, K_l5, t_l5 = run_denovo_harmony_leiden(Xlog_fl, d_sc, resolution=0.5, seed=42)
            W_l5 = labels_to_onehot(y_l5, K_l5)
            st_l5 = _compute_donor_sufficient_stats(Xcp_fl, d_sc, c_sc, W_l5)
            r_l5_3w = theorem2_eb_from_stats(st_l5)
            r_l5_meta = stratified_pseudobulk_limma_voom_eb(Xcp_fl, d_sc, c_sc, W_l5, mode="voom_meta")
            r_l5_omni = stratified_pseudobulk_limma_voom_eb(Xcp_fl, d_sc, c_sc, W_l5, mode="voom_omnibus")

            ev_dn = evaluate_tie_safe_risk_coverage(
                {
                    "DeNovo_HarmonyLeiden_r0.5_OpenKit3Way": r_l5_3w,
                    "DeNovo_HarmonyLeiden_r0.5_StratVoomEB_Meta": r_l5_meta,
                    "DeNovo_HarmonyLeiden_r0.5_StratVoomEB_Omnibus": r_l5_omni,
                },
                gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"],
            ).set_index("Method")

            for rname, _ in ref_regimes:
                group_tag = (
                    "BMMC_Complete10" if rname == "Complete_Ref"
                    else ("BMMC_CaseOnlyEmerg4" if sc_name == "CaseOnly_EmergentState" else "BMMC_Omit16")
                )
                t_ok0 = time.time()
                pred_ok = fitted[rname].predict_query(Xlog_fl, enable_anchor_recenter=True)
                res_ok = run_openkit_v2(Xcp_fl, Xlog_fl, d_sc, c_sc, pred_ok, n_ood_clusters=4, seed=42)
                t_ok_sc = time.time() - t_ok0
                W_ok_sc = labels_to_onehot(res_ok["y_open"], res_ok["K_open"])
                st_ok_sc = _compute_donor_sufficient_stats(Xcp_fl, d_sc, c_sc, W_ok_sc)
                d_cnt_sc = pd.Series(d_sc).value_counts().reindex(st_ok_sc["uniq_donors"]).to_numpy(dtype=np.float64)
                res_ok_wls = theorem2_eb_from_stats(st_ok_sc, donor_weights=d_cnt_sc)

                ev_ok = evaluate_tie_safe_risk_coverage(
                    {"OpenKit_Open_OLS": res_ok, "OpenKit_Open_WLS_CellCountN": res_ok_wls},
                    gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"],
                ).set_index("Method")

                for m_name in ["OpenKit_Open_OLS", "OpenKit_Open_WLS_CellCountN"]:
                    row_ev = ev_ok.loc[m_name]
                    r_obj = res_ok if m_name == "OpenKit_Open_OLS" else res_ok_wls
                    bmmc_records.append({
                        "Group": group_tag, "Fold": fold_name, "Regime": rname, "Scenario": sc_name,
                        "Method": m_name, "K": int(res_ok["K_open"]),
                        "FAR10": float(row_ev["FAR_cov10"]), "FAR20": float(row_ev["FAR_cov20"]),
                        "AURC": float(row_ev["AURC_AllExpressed"]), "UnidFC20": float(row_ev["Unident_FalseCall_Cov20"]),
                        "MaxErr": float(r_obj["max_err"]), "Wall": t_ok_sc,
                        "BetaR": float(pearsonr(res_ok["est_within"][em], r_obj["est_within"][em])[0]),
                        "ScoreRho": float(spearmanr(res_ok["score_dom_within"][em], r_obj["score_dom_within"][em])[0]),
                    })

                for m_dn in ["DeNovo_HarmonyLeiden_r0.5_OpenKit3Way", "DeNovo_HarmonyLeiden_r0.5_StratVoomEB_Meta", "DeNovo_HarmonyLeiden_r0.5_StratVoomEB_Omnibus"]:
                    row_ev = ev_dn.loc[m_dn]
                    bmmc_records.append({
                        "Group": group_tag, "Fold": fold_name, "Regime": rname, "Scenario": sc_name,
                        "Method": m_dn, "K": K_l5,
                        "FAR10": float(row_ev["FAR_cov10"]), "FAR20": float(row_ev["FAR_cov20"]),
                        "AURC": float(row_ev["AURC_AllExpressed"]), "UnidFC20": float(row_ev["Unident_FalseCall_Cov20"]),
                        "MaxErr": float(r_l5_3w["max_err"]) if "OpenKit3Way" in m_dn else np.nan,
                        "Wall": t_l5, "BetaR": np.nan, "ScoreRho": np.nan,
                    })

                # Also check min_group_prop specificity on BMMC_Omit16 & BMMC_CaseOnlyEmerg4!
                if group_tag in ("BMMC_Omit16", "BMMC_CaseOnlyEmerg4"):
                    for mgp in mgp_grid:
                        rm_b = theorem2_eb_from_stats(st_ok_sc, min_group_prop=mgp)
                        ev_b = evaluate_tie_safe_risk_coverage({"M": rm_b}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).iloc[0]
                        bmmc_mgp_records.append({
                            "Group": group_tag, "min_group_prop": mgp,
                            "N_Sinsuff": int(rm_b["n_single_states"]),
                            "UnidFC20": float(ev_b["Unident_FalseCall_Cov20"]),
                            "FAR10": float(ev_b["FAR_cov10"]),
                            "FAR20": float(ev_b["FAR_cov20"]),
                            "AURC": float(ev_b["AURC_AllExpressed"]),
                            "MaxErr": float(rm_b["max_err"]),
                        })

    # Aggregate BMMC into Table S57 (min_group_prop specificity) & Table S58 (De novo + WLS)
    df_bm_mgp = pd.DataFrame(bmmc_mgp_records)
    for (grp, mgp), gdf in df_bm_mgp.groupby(["Group", "min_group_prop"]):
        s57_rows.append({
            "Cohort": "BMMC_134ADT_9d",
            "Scenario": f"{grp}_Mean",
            "Truth_Ref": "Orthogonal_134ADT_CLR",
            "GeneSet": "AllExpressed",
            "RNA_Architecture": "OpenKit_Open",
            "min_group_prop": mgp,
            "N_Sinsuff_Triggered": round(float(gdf["N_Sinsuff"].mean()), 2),
            "Sinsuff_States": f"Mean={gdf['N_Sinsuff'].mean():.2f} ({len(gdf)} combos)",
            "N_Within_GT": np.nan,
            "N_Unident_GT": np.nan,
            "Unident_FC_Cov20": round(float(gdf["UnidFC20"].mean()), 4),
            "N_Unident_FDR05": np.nan,
            "FAR10": round(float(gdf["FAR10"].mean()), 4),
            "FAR20": round(float(gdf["FAR20"].mean()), 4),
            "AURC": round(float(gdf["AURC"].mean()), 4),
            "PureWithin_WTop20": np.nan,
            "PureWithin_FDR05": np.nan,
            "N_Called_FDR05": np.nan,
            "FAR_FDR05": np.nan,
            "Max_Conservation_Err": float(f"{gdf['MaxErr'].max():.2e}"),
        })

    df_bm = pd.DataFrame(bmmc_records)
    for (grp, m_name), gdf in df_bm.groupby(["Group", "Method"]):
        is_wls = "OpenKit_Open_" in m_name
        is_3w = ("OpenKit_Open_" in m_name) or ("OpenKit3Way" in m_name)
        s58_rows.append({
            "Audit_Type": "Donor_WLS_Sensitivity" if is_wls else "DeNovo_HarmonyLeiden_Comparison",
            "Cohort": "BMMC_134ADT_9d",
            "Regime_Truth": f"{grp} ({len(gdf)} combos)",
            "Method": m_name,
            "N_Clusters_States": round(float(gdf["K"].mean()), 1),
            "Named_Ref_Alignment": "Yes" if is_wls else "No (De novo)",
            "Exact_3Way_Conservation": "Yes" if is_3w else "No",
            "Max_Conservation_Err": float(f"{gdf['MaxErr'].max():.2e}") if is_3w else np.nan,
            "FAR10": round(float(gdf["FAR10"].mean()), 4),
            "FAR20": round(float(gdf["FAR20"].mean()), 4),
            "AURC": round(float(gdf["AURC"].mean()), 4),
            "N_Called_FDR05": np.nan,
            "FAR_FDR05": np.nan,
            "BetaWithin_r_vs_OLS": round(float(gdf["BetaR"].mean()), 4) if is_wls else np.nan,
            "ScoreDom_rho_vs_OLS": round(float(gdf["ScoreRho"].mean()), 4) if is_wls else np.nan,
            "Wall_Sec": round(float(gdf["Wall"].mean()), 2),
        })

    # Save audited Table S57 and Table S58!
    df_s57 = pd.DataFrame(s57_rows)
    df_s58 = pd.DataFrame(s58_rows)
    p57 = OUT / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv"
    p58 = OUT / "V28_TableS58_DeNovoHarmonyLeiden_And_DonorWLS_Audit.tsv"
    df_s57.to_csv(p57, sep="\t", index=False)
    df_s58.to_csv(p58, sep="\t", index=False)

    print("\n" + "=" * 90)
    print("FINAL SUMMARY — TABLE S57 (WILK & BMMC min_group_prop SPECIFICITY)")
    print("=" * 90)
    print(df_s57[df_s57["Cohort"] != "EMTAB10026_96d_192ADT"][["Cohort", "Scenario", "min_group_prop", "N_Sinsuff_Triggered", "Unident_FC_Cov20", "FAR10", "AURC"]].to_string(index=False))

    print("\n" + "=" * 90)
    print("FINAL SUMMARY — TABLE S58 (DONOR-WLS + DE NOVO HARMONY+LEIDEN STRATIFIED PB)")
    print("=" * 90)
    print(df_s58[["Audit_Type", "Cohort", "Regime_Truth", "Method", "Exact_3Way_Conservation", "Max_Conservation_Err", "FAR10", "FAR20", "AURC", "BetaWithin_r_vs_OLS", "Wall_Sec"]].to_string(index=False))

    print(f"\n[SAVED] {p57} ({len(df_s57)} rows)")
    print(f"[SAVED] {p58} ({len(df_s58)} rows)")
    print(f"[DONE in {time.time()-t0:.1f}s]")


if __name__ == "__main__":
    main()
