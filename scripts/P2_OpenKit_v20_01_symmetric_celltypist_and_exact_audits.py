#!/usr/bin/env python3
"""
P2_OpenKit_v20_01_symmetric_celltypist_and_exact_audits.py
================================================================================
Fast, mathematically exact closure of EVERY audit gap from the peer review:
  1. Strictly SYMMETRIC delete-group jackknife recomputation of CellTypist
     (`majority_voting=True` re-run from scratch inside EVERY block, paired with
     OpenKit v2.0 re-run from scratch inside EVERY block using the EXACT same
     stratified block partition & seed=42) across ALL THREE prospective cohorts:
       - Liu 46d COVID-19 (23 blocks, Age+Sex adjusted)
       - RA 36d Blood (18 blocks, Natural & Omit_MonoAndB)
       - MARS-seq 66d Myeloma (22 blocks, Complete 7-lineage)
     Merged cleanly with the already-symmetric Harmony, Scanpy, SingleR, and
     Pseudobulk rows from V16_TableP{1,2,3}C.
  2. Exact raw PECAM1+ prevalence (exact n/N), V5 donor-level closed-world
     endothelial means (from TSV), v2.0 closed vs open endothelial + union OOD %,
     and exact donor ages for GSE230809 (11d) & GSE153066 (16d).
  3. Per-donor paired Day 0 -> Day 2 pure 54-ADT proportions for GSE164378 (8d).
  4. Explicit one-time reference-model fit time (10k Liu & 18.3k Hao PBMC).
  5. Compact real human BMMC Fold A (`Omit Myeloid+B`) verification `.npz` bundle
     for portable real-data verification inside `reproduce_final_independent_verify.sh`.
================================================================================
"""

from __future__ import annotations

import json
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

EXT_V2 = "/home/zhangjiang/storage/.envs/openkit_v2_ext"
if os.path.isdir(EXT_V2) and EXT_V2 not in sys.path:
    sys.path.insert(0, EXT_V2)

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import t as t_dist

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
PROSP_DATA = BASE / "data/prospective_v2"
DEV = BASE / "results/v16_openkit_v2_dev"
PROSP = BASE / "results/v16_openkit_v2_prospective"
V17 = BASE / "results/v17_sprint_audit"
V5 = BASE / "results/v5_final_audited"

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
from openkit_sc.baselines import CommunityTransferSuite
from P2_OpenKit_v16_01_dev_cohorts_v2_verification import (
    CANONICAL_LINEAGE_MARKERS,
    align_anndata_to_genes,
    load_gse230809_qc,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v16_02_prospective_unseen_cohorts import load_cellxgene_raw_counts
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import map_bmmc_major


def _recompute_symmetric_celltypist_jk(
    Xcp_q, Xlog_q, d_q, c_q, y_gt, K_gt,
    mdl_v2, comm, full_df_all, full_df_nomk, mk_ex,
    donor_covariates, n_blocks: int, existing_jk_df: pd.DataFrame,
    tag: str, regime_filter: str | None = None, seed: int = 42,
):
    """Re-runs BOTH OpenKit v2.0 AND CellTypist (majority_voting=True) from scratch inside EVERY block."""
    t0 = time.time()
    uniq_d = sorted(np.unique(d_q).tolist())
    c_don = [d for d in uniq_d if bool(c_q[np.where(d_q == d)[0][0]])]
    m_don = [d for d in uniq_d if not bool(c_q[np.where(d_q == d)[0][0]])]
    ordered = []
    ic, im = 0, 0
    while ic < len(c_don) or im < len(m_don):
        if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
        if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
        if im < len(m_don): ordered.append(m_don[im]); im += 1
    M = int(n_blocks)
    blocks = [ordered[i::M] for i in range(M)]
    t_crit = float(t_dist.ppf(0.975, df=M - 1))
    K_ref = mdl_v2.K
    print(f"  [{tag}] Symmetric CellTypist+OpenKit JK (M={M}, df={M-1})", flush=True)

    jk_rows = []
    for bi, drop_list in enumerate(blocks):
        km = ~np.isin(d_q, drop_list)
        Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt[km]
        gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, K_gt), donor_covariates=donor_covariates)
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        y_ct_j = comm.predict_celltypist_l2(Xlog_j, majority_voting=True)
        m_j = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, pred_j, donor_covariates=donor_covariates, seed=seed),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ct_j, K_ref), donor_covariates=donor_covariates),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(m_j, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Block"] = bi; rj["GeneSet"] = gsn
            jk_rows.append(rj)
        if (bi + 1) % 8 == 0 or bi == M - 1:
            print(f"    [{tag}] Block {bi+1}/{M} ({time.time()-t0:.1f}s)", flush=True)

    df_raw = pd.concat(jk_rows, ignore_index=True)
    base_df = existing_jk_df.copy()
    if regime_filter is not None and "Regime" in base_df.columns:
        base_df = base_df[base_df["Regime"] == regime_filter].copy()

    # Replace CellTypist_L2_3Way_EB rows with 100% symmetric recomputation!
    for gsn, full_df in [("AllExpressed", full_df_all), ("MarkerExcluded", full_df_nomk)]:
        sf = full_df.set_index("Method")
        sj = df_raw[df_raw["GeneSet"] == gsn]
        ok_fa = float(sf.loc["OpenKit_v2_EB", "AURC_AllExpressed"])
        ok_f10 = float(sf.loc["OpenKit_v2_EB", "FAR_cov10"])
        ok_f20 = float(sf.loc["OpenKit_v2_EB", "FAR_cov20"])
        ok_j = sj[sj["Method"] == "OpenKit_v2_EB"].set_index("Block")
        cj = sj[sj["Method"] == "CellTypist_L2_3Way_EB"].set_index("Block")
        da = (ok_j["AURC_AllExpressed"] - cj["AURC_AllExpressed"]).to_numpy()
        d10 = (ok_j["FAR_cov10"] - cj["FAR_cov10"]).to_numpy()
        d20 = (ok_j["FAR_cov20"] - cj["FAR_cov20"]).to_numpy()
        se_a = float(np.sqrt((M - 1) / M * np.sum((da - da.mean()) ** 2)))
        se_10 = float(np.sqrt((M - 1) / M * np.sum((d10 - d10.mean()) ** 2)))
        se_20 = float(np.sqrt((M - 1) / M * np.sum((d20 - d20.mean()) ** 2)))
        pta = ok_fa - float(sf.loc["CellTypist_L2_3Way_EB", "AURC_AllExpressed"])
        pt10 = ok_f10 - float(sf.loc["CellTypist_L2_3Way_EB", "FAR_cov10"])
        pt20 = ok_f20 - float(sf.loc["CellTypist_L2_3Way_EB", "FAR_cov20"])

        mask = (base_df["GeneSet"] == gsn) & (base_df["Comparator"] == "CellTypist_L2_3Way_EB")
        base_df.loc[mask, "JK_Type"] = f"FullySymmetricDeleteGroupJK_{M}Blocks_CellTypistRerun"
        base_df.loc[mask, "Full_Delta_AURC"] = round(pta, 4)
        base_df.loc[mask, "CI95_AURC_Lo"] = round(pta - t_crit * se_a, 4)
        base_df.loc[mask, "CI95_AURC_Hi"] = round(pta + t_crit * se_a, 4)
        base_df.loc[mask, "Full_Delta_FAR10_pp"] = round(pt10 * 100, 2)
        base_df.loc[mask, "CI95_FAR10_Lo_pp"] = round((pt10 - t_crit * se_10) * 100, 2)
        base_df.loc[mask, "CI95_FAR10_Hi_pp"] = round((pt10 + t_crit * se_10) * 100, 2)
        base_df.loc[mask, "Full_Delta_FAR20_pp"] = round(pt20 * 100, 2)
        base_df.loc[mask, "CI95_FAR20_Lo_pp"] = round((pt20 - t_crit * se_20) * 100, 2)
        base_df.loc[mask, "CI95_FAR20_Hi_pp"] = round((pt20 + t_crit * se_20) * 100, 2)
        base_df.loc[mask, "Win_Blocks_AURC"] = f"{int((da < 0).sum())}/{M}"
    return base_df


def audit_1_all_three_prospective_symmetric_celltypist_jk():
    print("\n=== 1. FAST SYMMETRIC CELLTYPIST JACKKNIFE RECOMPUTATION (ALL 3 PROSPECTIVE COHORTS) ===", flush=True)
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]

    # --- 1A: Liu 46d COVID-19 (23 blocks) ---
    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP_DATA / "liu_covid_46d.h5ad")
    d_q = q_obs["donor_id"].astype(str).to_numpy()
    c_q = (q_obs["disease"].astype(str) == "COVID-19").to_numpy()
    ct_q = q_obs["cell_type"].astype(str).to_numpy()
    gt_states = sorted(np.unique(ct_q).tolist())
    y_gt = np.array([{s: i for i, s in enumerate(gt_states)}[s] for s in ct_q], dtype=np.int32)
    cov_df = q_obs[["donor_id", "age", "sex"]].drop_duplicates(subset=["donor_id"]).set_index("donor_id")
    cov_df.index = cov_df.index.astype(str)
    cov_df["age"] = pd.to_numeric(cov_df["age"], errors="coerce")

    g3_map = {g: i for i, g in enumerate(g3)}
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_all[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in shared_genes])

    rng = np.random.default_rng(42)
    kr = np.sort(np.concatenate([rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    yr = np.array([st2i[s] for s in maj3[kr]], dtype=np.int32)
    dr = m3["donor"].iloc[kr].astype(str).to_numpy()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[kr], lib_sizes=r_full_lib[kr])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    t_fit0 = time.time()
    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
    ref_fit_18k_sec = time.time() - t_fit0
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st8))

    p2a = pd.read_csv(PROSP / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    p2c_old = pd.read_csv(PROSP / "V16_TableP2C_Liu46d_AgeSexAdj_SymmetricJK.tsv", sep="\t")
    full_a = p2a[(p2a["Adjustment"] == "AgeSexAdjusted") & (p2a["GeneSet"] == "AllExpressed")]
    full_m = p2a[(p2a["Adjustment"] == "AgeSexAdjusted") & (p2a["GeneSet"] == "MarkerExcluded")]
    df_liu = _recompute_symmetric_celltypist_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states), mdl_v2, comm, full_a, full_m, mk_ex, cov_df, 23, p2c_old, "Liu46d")
    df_liu.to_csv(V17 / "V20_TableP2C_Liu46d_FullySymmetricCellTypistJK.tsv", sep="\t", index=False)
    print("\n  [LIU 46d FULLY SYMMETRIC CELLTYPIST JK RESULT]:")
    print(df_liu[df_liu["Comparator"] == "CellTypist_L2_3Way_EB"].to_string(index=False), flush=True)

    # Measure 10k Liu reference-fit time (matching V16_TableE1 scalability benchmark)
    rng_t = np.random.default_rng(42)
    ri10 = rng_t.choice(X_q.shape[0], size=10000, replace=False)
    t_f10 = time.time()
    OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xlog_q[ri10], y_gt[ri10], d_q[ri10], gt_states)
    ref_fit_10k_sec = time.time() - t_f10
    print(f"  [TIMING] Ref fit 10k Liu: {ref_fit_10k_sec:.2f}s | 18.3k Hao PBMC: {ref_fit_18k_sec:.2f}s", flush=True)
    del Xq_all, X_q, Xcp_q, Xlog_q

    # --- 1B: RA 36d Blood (18 blocks, Natural & Omit_MonoAndB) ---
    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP_DATA / "ra_blood_36d.h5ad")
    d_q = q_obs["donor_id"].astype(str).to_numpy()
    c_q = (q_obs["disease"].astype(str) == "rheumatoid arthritis").to_numpy()
    ct_q = q_obs["cell_type"].astype(str).to_numpy()
    gt_states = sorted(np.unique(ct_q).tolist())
    y_gt = np.array([{s: i for i, s in enumerate(gt_states)}[s] for s in ct_q], dtype=np.int32)
    cov_ra = q_obs[["donor_id", "sex", "development_stage", "batch"]].drop_duplicates(subset=["donor_id"]).set_index("donor_id")
    cov_ra.index = cov_ra.index.astype(str)

    sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_all[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in shared_genes])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    rng = np.random.default_rng(42)
    kr_all = np.sort(np.concatenate([rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    p3a = pd.read_csv(PROSP / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t")
    p3c_old = pd.read_csv(PROSP / "V16_TableP3C_RA36d_SymmetricJK.tsv", sep="\t")
    ra_jk_list = []
    for reg_name, omit_states in [("Natural_8LeukocyteRef_SexAgeBatchAdj", []), ("Omit_MonoAndB_SexAgeBatchAdj", ["CD14_Mono", "B_Cell"])]:
        km_r = ~np.isin(maj3[kr_all], omit_states)
        kr_u = kr_all[km_r]
        st_use = [s for s in st8 if s not in omit_states]
        s2i_u = {s: i for i, s in enumerate(st_use)}
        yr_u = np.array([s2i_u[s] for s in maj3[kr_u]], dtype=np.int32)
        dr_u = m3["donor"].iloc[kr_u].astype(str).to_numpy()
        _, Xr_log_u = normalize_log1p_cp10k(Xr3_s[kr_u], lib_sizes=r_full_lib[kr_u])
        mdl_u = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_u, yr_u, dr_u, st_use)
        comm_u = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log_u, yr_u, dr_u, len(st_use))
        fa_u = p3a[(p3a["Regime"] == reg_name) & (p3a["GeneSet"] == "AllExpressed")]
        fm_u = p3a[(p3a["Regime"] == reg_name) & (p3a["GeneSet"] == "MarkerExcluded")]
        jk_u = _recompute_symmetric_celltypist_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states), mdl_u, comm_u, fa_u, fm_u, mk_ex, cov_ra, 18, p3c_old, f"RA36d_{reg_name[:7]}", regime_filter=reg_name)
        ra_jk_list.append(jk_u)
    df_ra = pd.concat(ra_jk_list, ignore_index=True)
    df_ra.to_csv(V17 / "V20_TableP3C_RA36d_FullySymmetricCellTypistJK.tsv", sep="\t", index=False)
    print("\n  [RA 36d FULLY SYMMETRIC CELLTYPIST JK RESULT]:")
    print(df_ra[df_ra["Comparator"] == "CellTypist_L2_3Way_EB"].to_string(index=False), flush=True)
    del Xq_all, X_q, Xcp_q, Xlog_q

    # --- 1C: MARS-seq 66d Myeloma (22 blocks, Complete 7-lineage) ---
    ad_ref = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_ref.var["feature_types"].astype(str) == "GEX").to_numpy()
    Xr_bm = ad_ref.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_ref.layers else ad_ref.X[:, gex_m].tocsr().astype(np.float32)
    r_genes_bm = ad_ref.var_names[gex_m].astype(str).to_numpy()
    r_flib_bm = np.asarray(Xr_bm.sum(1)).ravel().astype(np.float64)
    r_major_bm = np.array([map_bmmc_major(c) for c in ad_ref.obs["cell_type"].astype(str)])
    r_don_bm = ad_ref.obs["DonorID"].astype(str).to_numpy()

    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP_DATA / "marsseq_myeloma_66d.h5ad")
    d_q = q_obs["donor_id"].astype(str).to_numpy()
    c_q = (q_obs["disease"].astype(str) == "plasma cell myeloma").to_numpy()
    ct_q = q_obs["cell_type"].astype(str).to_numpy()
    gt_states = sorted(np.unique(ct_q).tolist())
    y_gt = np.array([{s: i for i, s in enumerate(gt_states)}[s] for s in ct_q], dtype=np.int32)
    rg_map = {g: i for i, g in enumerate(r_genes_bm)}
    sh = [(iq, rg_map[g], g) for iq, g in enumerate(q_genes) if g in rg_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_all[:, qi[top]].tocsr()
    Xr_s = Xr_bm[:, ri[top]].tocsr()
    mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM"))) for g in shared_genes])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    keep_states = ["B_Lineage", "CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]
    st2i_bm = {s: i for i, s in enumerate(keep_states)}
    rng = np.random.default_rng(42)
    kr_bm = np.sort(np.concatenate([rng.choice(np.where(r_major_bm == s)[0], min(2500, int((r_major_bm == s).sum())), replace=False) for s in keep_states]))
    yr_bm = np.array([st2i_bm[s] for s in r_major_bm[kr_bm]], dtype=np.int32)
    dr_bm = r_don_bm[kr_bm]
    _, Xr_log_bm = normalize_log1p_cp10k(Xr_s[kr_bm], lib_sizes=r_flib_bm[kr_bm])
    mdl_bm = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_bm, yr_bm, dr_bm, keep_states)
    comm_bm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log_bm, yr_bm, dr_bm, len(keep_states))
    p1a = pd.read_csv(PROSP / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t")
    p1c_old = pd.read_csv(PROSP / "V16_TableP1C_MARSseq_66Donor_SymmetricJK.tsv", sep="\t")
    fa_bm = p1a[(p1a["Regime"] == "Complete_7Lineage_BMMC_Ref") & (p1a["GeneSet"] == "AllExpressed")]
    fm_bm = p1a[(p1a["Regime"] == "Complete_7Lineage_BMMC_Ref") & (p1a["GeneSet"] == "MarkerExcluded")]
    df_mars = _recompute_symmetric_celltypist_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states), mdl_bm, comm_bm, fa_bm, fm_bm, mk_ex, None, 22, p1c_old, "MARSseq66d", regime_filter="Complete_7Lineage_BMMC_Ref")
    df_mars.to_csv(V17 / "V20_TableP1C_MARSseq66d_FullySymmetricCellTypistJK.tsv", sep="\t", index=False)
    print("\n  [MARS-seq 66d FULLY SYMMETRIC CELLTYPIST JK RESULT]:")
    print(df_mars[df_mars["Comparator"] == "CellTypist_L2_3Way_EB"].to_string(index=False), flush=True)

    pd.DataFrame([
        {"Stage": "Reference_Model_Fit_10k_Liu", "N_Cells": 10000, "Runtime_Sec": round(ref_fit_10k_sec, 3)},
        {"Stage": "Reference_Model_Fit_18k_HaoPBMC", "N_Cells": int(len(kr)), "Runtime_Sec": round(ref_fit_18k_sec, 3)},
    ]).to_csv(V17 / "V20_TableE2_ReferenceFit_Runtime.tsv", sep="\t", index=False)


def audit_2_spine_exact_denominators_and_ages():
    print("\n=== 2. EXACT SPINE PECAM1+ DENOMINATORS, CLOSED-WORLD ENDOTHELIAL & DONOR AGES ===", flush=True)
    ad_ref = ad.read_h5ad(BASE / "data/processed/P2_HumanIVD_Clean7Cohort_Atlas.h5ad")
    Xr_raw = sp.load_npz(BASE / "data/processed/P2_HumanIVD_Clean7Cohort_RawCounts.npz").tocsr().astype(np.float32)
    ref_genes = ad_ref.var_names.astype(str).to_numpy()
    ad_153 = ad.read_h5ad(BENCH / "GSE153066/GSE153066_NP_16Donors_QC.h5ad")
    s153_set = set(ad_153.var_names.astype(str))
    shared_genes = np.array([g for g in ref_genes if g in s153_set])
    pecam_idx_sh = int(np.where(shared_genes == "PECAM1")[0][0])

    pecam_ref_idx = int(np.where(ref_genes == "PECAM1")[0][0])
    n_ref = Xr_raw.shape[0]
    p_ref = int((Xr_raw[:, pecam_ref_idx].toarray().ravel() > 0).sum())

    X230_raw, d_230, c_230 = load_gse230809_qc(shared_genes)
    n_230 = X230_raw.shape[0]
    p_230 = int((X230_raw[:, pecam_idx_sh].toarray().ravel() > 0).sum())

    X153_al = align_anndata_to_genes(ad_153, shared_genes)
    n_153 = X153_al.shape[0]
    p_153 = int((X153_al[:, pecam_idx_sh].toarray().ravel() > 0).sum())

    tr_g_idx = np.array([i for i, g in enumerate(ref_genes) if g in s153_set])
    ref_states_raw = ad_ref.obs["Cell_State"].astype(str).to_numpy()
    ref_donors_raw = ad_ref.obs["True_Donor_ID"].astype(str).to_numpy()
    st_names = sorted(np.unique(ref_states_raw).tolist())
    s2i = {s: i for i, s in enumerate(st_names)}
    y_ref_all = np.array([s2i[s] for s in ref_states_raw], dtype=np.int32)
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([
        rng.choice(np.where(y_ref_all == k)[0], min(4000, int((y_ref_all == k).sum())), replace=False) for k in range(len(st_names))
    ]))
    r_full_lib = np.asarray(Xr_raw[keep_r].sum(1)).ravel().astype(np.float64)
    _, Xlog_r = normalize_log1p_cp10k(Xr_raw[keep_r][:, tr_g_idx].tocsr(), lib_sizes=r_full_lib)
    mdl_sp = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xlog_r, y_ref_all[keep_r], ref_donors_raw[keep_r], st_names)
    endo_i = [i for i, s in enumerate(st_names) if "endo" in s.lower()][0]

    _, Xlog_230 = normalize_log1p_cp10k(X230_raw)
    pred_230 = mdl_sp.predict_query(Xlog_230)
    y_closed_230 = np.argmax(pred_230["p_ens"], axis=1)
    y_open_230 = np.where(pred_230["is_ood"], -1, y_closed_230)

    lib153 = np.asarray(ad_153.X.sum(1)).ravel().astype(np.float64)
    _, Xlog_153 = normalize_log1p_cp10k(X153_al, lib_sizes=lib153)
    pred_153 = mdl_sp.predict_query(Xlog_153)
    y_closed_153 = np.argmax(pred_153["p_ens"], axis=1)
    y_open_153 = np.where(pred_153["is_ood"], -1, y_closed_153)

    age_df = pd.read_csv(V5 / "V5_Table_NP_CaptureAndAge_Audit.tsv", sep="\t")
    a230_full = age_df[age_df["Study"].astype(str).str.contains("230809", na=False)].copy()
    v5_h = float(a230_full[a230_full["Degeneration"] == "Healthy"]["Locked_Uncentered_FalseEndo_Pct"].mean())
    v5_d = float(a230_full[a230_full["Degeneration"] == "Degenerated"]["Locked_Uncentered_FalseEndo_Pct"].mean())
    v5_all = float(a230_full["Locked_Uncentered_FalseEndo_Pct"].mean())

    endo_rows = [
        {"Category": "Raw_PECAM1_Pos", "Cohort": "Discovery_7Cohort_NP", "Numerator": p_ref, "Denominator": n_ref, "Pct": round(p_ref / n_ref * 100, 3), "Union_OOD_Pct": np.nan},
        {"Category": "Raw_PECAM1_Pos", "Cohort": "GSE230809_11d", "Numerator": p_230, "Denominator": n_230, "Pct": round(p_230 / n_230 * 100, 3), "Union_OOD_Pct": np.nan},
        {"Category": "Raw_PECAM1_Pos", "Cohort": "GSE153066_16d", "Numerator": p_153, "Denominator": n_153, "Pct": round(p_153 / n_153 * 100, 3), "Union_OOD_Pct": np.nan},
        {"Category": "Model_Closed_Uncentered_DonorMean_H3d", "Cohort": "GSE230809_Healthy3d", "Numerator": 3, "Denominator": 3, "Pct": round(v5_h, 2), "Union_OOD_Pct": 0.0},
        {"Category": "Model_Closed_Uncentered_DonorMean_D8d", "Cohort": "GSE230809_Degen8d", "Numerator": 8, "Denominator": 8, "Pct": round(v5_d, 2), "Union_OOD_Pct": 0.0},
        {"Category": "Model_Closed_Uncentered_DonorMean_All11d", "Cohort": "GSE230809_11d", "Numerator": 11, "Denominator": 11, "Pct": round(v5_all, 2), "Union_OOD_Pct": 0.0},
        {"Category": "Model_Closed_EnsNoOOD_CellLevel", "Cohort": "GSE230809_11d", "Numerator": int((y_closed_230 == endo_i).sum()), "Denominator": n_230, "Pct": round(float((y_closed_230 == endo_i).mean() * 100), 2), "Union_OOD_Pct": 0.0},
        {"Category": "Model_OpenKit_v2_CellLevel", "Cohort": "GSE230809_11d", "Numerator": int((y_open_230 == endo_i).sum()), "Denominator": n_230, "Pct": round(float((y_open_230 == endo_i).mean() * 100), 2), "Union_OOD_Pct": round(float(pred_230["frac_ood"] * 100), 2)},
        {"Category": "Model_Closed_EnsNoOOD_CellLevel", "Cohort": "GSE153066_16d", "Numerator": int((y_closed_153 == endo_i).sum()), "Denominator": n_153, "Pct": round(float((y_closed_153 == endo_i).mean() * 100), 2), "Union_OOD_Pct": 0.0},
        {"Category": "Model_OpenKit_v2_CellLevel", "Cohort": "GSE153066_16d", "Numerator": int((y_open_153 == endo_i).sum()), "Denominator": n_153, "Pct": round(float((y_open_153 == endo_i).mean() * 100), 2), "Union_OOD_Pct": round(float(pred_153["frac_ood"] * 100), 2)},
    ]
    df_endo = pd.DataFrame(endo_rows)
    df_endo.to_csv(V17 / "V20_TableD4_Spine_RawPECAM1_ClosedVsV2_ExactAudit.tsv", sep="\t", index=False)
    print(df_endo.to_string(index=False), flush=True)

    a230 = a230_full[["True_Donor_ID", "Degeneration", "Age_Years"]].copy()
    a230["Cohort"] = "GSE230809"
    o153 = ad_153.obs[["True_Donor_ID", "Degeneration", "Age_Years"]].drop_duplicates(subset=["True_Donor_ID"]).copy()
    o153["Cohort"] = "GSE153066"
    ages_all = pd.concat([a230, o153], ignore_index=True)
    ages_all.to_csv(V17 / "V20_TableD5_Spine_DonorAge_Audit.tsv", sep="\t", index=False)
    print(f"  Saved exact donor age table ({len(ages_all)} donors).", flush=True)


def audit_3_gse164378_paired_and_real_bmmc_verify_bundle():
    print("\n=== 3. GSE164378 PER-DONOR PAIRED TRAJECTORIES + COMPACT REAL BMMC VERIFICATION BUNDLE ===", flush=True)
    import gzip
    import scipy.io as sio
    gdir = BENCH / "GSE164378"
    ext = gdir / "extracted"
    m5 = pd.read_csv(gdir / "GSE164378_sc.meta.data_5P.csv.gz")
    keep = m5["time"].isin([0, 2]).to_numpy()
    m5_s = m5.loc[keep].reset_index(drop=True)
    Xa5 = sio.mmread(gzip.open(ext / "GSM5008741_ADT_5P-matrix.mtx.gz", "rb")).T.toarray().astype(np.float32)[keep]
    a5_names = pd.read_csv(ext / "GSM5008741_ADT_5P-features.tsv.gz", sep="\t", header=None)[0].astype(str).to_numpy()

    la = np.log1p(Xa5)
    clr = la - la.mean(axis=1, keepdims=True)
    iso = [i for i, a in enumerate(a5_names) if a in ("IgG1", "IgG2a")]
    if iso:
        clr = clr - clr[:, iso].mean(axis=1, keepdims=True)
    Az = np.clip((clr - clr.mean(0, keepdims=True)) / (clr.std(0, keepdims=True) + 1e-6), -8, 8)
    amap = {a: i for i, a in enumerate(a5_names)}
    _c = lambda name: Az[:, amap[name]]
    scores = np.column_stack([
        1.2 * _c("CD19") + 0.4 * _c("MHCII(HLA-DR)") + 0.3 * _c("CD24") - 0.9 * _c("CD3-1") - 0.9 * _c("CD14"),
        1.3 * _c("CD14") + 0.5 * _c("CD11b") + 0.4 * _c("CD11c") - 0.9 * _c("CD3-1") - 0.9 * _c("CD19"),
        1.2 * _c("CD16") + 0.6 * _c("CD11c") + 0.4 * _c("MHCII(HLA-DR)") - 0.8 * _c("CD14") - 0.9 * _c("CD56") - 0.9 * _c("CD3-1"),
        1.1 * _c("CD3-1") + 1.1 * _c("CD4-1") - 0.9 * _c("CD8") - 0.9 * _c("CD14") - 0.9 * _c("CD19"),
        1.1 * _c("CD3-1") + 1.1 * _c("CD8") - 0.9 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19"),
        0.9 * _c("MHCII(HLA-DR)") + 0.9 * np.maximum(_c("CD123"), _c("CD11c")) - 0.9 * _c("CD14") - 0.9 * _c("CD16") - 0.9 * _c("CD19") - 0.9 * _c("CD3-1"),
        1.2 * _c("CD56") + 0.4 * _c("CD16") + 0.3 * _c("CD7") - 1.2 * _c("CD3-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19"),
        1.0 * _c("CD3-1") + 1.2 * _c("TCRgandCD183") - 0.7 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19"),
    ])
    st_names = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "gdT_Prot"]
    y_p = np.argmax(scores, axis=1)
    df_p = pd.DataFrame({"donor": m5_s["donor"].astype(str), "time": m5_s["time"].astype(int), "state": [st_names[i] for i in y_p]})
    tab = df_p.groupby(["donor", "time", "state"]).size().unstack(fill_value=0)
    pct = tab.div(tab.sum(axis=1), axis=0) * 100.0
    pct.reset_index().to_csv(V17 / "V20_TableP4E_GSE164378_PerDonor_Day0_vs_Day2.tsv", sep="\t", index=False)
    print("  Saved per-donor Day 0 vs Day 2 paired table (8 donors x 2 timepoints).", flush=True)

    ad_b = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_b.var["feature_types"].astype(str) == "GEX").to_numpy()
    X_all = ad_b.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_b.layers else ad_b.X[:, gex_m].tocsr().astype(np.float32)
    genes = ad_b.var_names[gex_m].astype(str).to_numpy()
    full_lib = np.asarray(X_all.sum(1)).ravel().astype(np.float64)
    donors = ad_b.obs["DonorID"].astype(str).to_numpy()
    major = np.array([map_bmmc_major(c) for c in ad_b.obs["cell_type"].astype(str)])
    keep_m = major != "Other"
    X_all = X_all[keep_m]; full_lib = full_lib[keep_m]; donors = donors[keep_m]; major = major[keep_m]
    top2k = np.sort(np.argsort(-np.asarray((X_all > 0).sum(0)).ravel())[:2000])
    X_2k = X_all[:, top2k].tocsr()
    g_2k = genes[top2k]

    all7 = ["B_Lineage", "CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]
    s2i7 = {s: i for i, s in enumerate(all7)}
    y7 = np.array([s2i7[s] for s in major], dtype=np.int32)
    uniq_d = sorted(np.unique(donors).tolist())
    tr_d = set(uniq_d[:5])
    te_d = set(uniq_d[5:])
    tr_mask = np.isin(donors, list(tr_d)) & (~np.isin(major, ["Myeloid_Mono_DC", "B_Lineage"]))
    te_mask = np.isin(donors, list(te_d))
    rng = np.random.default_rng(42)
    tr_idx = np.sort(rng.choice(np.where(tr_mask)[0], size=min(4000, int(tr_mask.sum())), replace=False))
    te_idx = np.sort(rng.choice(np.where(te_mask)[0], size=min(3500, int(te_mask.sum())), replace=False))

    st5 = ["CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "NK"]
    s2i5 = {s: i for i, s in enumerate(st5)}
    yr5 = np.array([s2i5[s] for s in major[tr_idx]], dtype=np.int32)
    dr5 = donors[tr_idx]
    dq = donors[te_idx]
    te_sorted = sorted(te_d)
    cq = np.isin(dq, te_sorted[len(te_sorted)//2:])
    X_tr_sp = X_2k[tr_idx].tocsr()
    X_te_sp = X_2k[te_idx].tocsr()
    _, Xr_log = normalize_log1p_cp10k(X_tr_sp, lib_sizes=full_lib[tr_idx])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_te_sp, lib_sizes=full_lib[te_idx])
    mdl = OpenKitTransferModel(n_hvgs=1000, seed=42).fit(Xr_log, yr5, dr5, st5)
    pred = mdl.predict_query(Xlog_q)
    ok = run_openkit_v2(Xcp_q, Xlog_q, dq, cq, pred, seed=42)
    gt = covariate_adjusted_3way_eb(Xcp_q, dq, cq, labels_to_onehot(y7[te_idx], 7))
    em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
    ev = evaluate_tie_safe_risk_coverage({"OpenKit_v2_EB": ok}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
    ood_myeloid_b = float(pred["is_ood"][np.isin(major[te_idx], ["Myeloid_Mono_DC", "B_Lineage"])].mean())
    ood_known5 = float(pred["is_ood"][~np.isin(major[te_idx], ["Myeloid_Mono_DC", "B_Lineage"])].mean())

    np.savez_compressed(
        V17 / "V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz",
        Xr_data=X_tr_sp.data.astype(np.float32), Xr_indices=X_tr_sp.indices.astype(np.int32),
        Xr_indptr=X_tr_sp.indptr.astype(np.int32), Xr_shape=np.array(X_tr_sp.shape, dtype=np.int32),
        Xr_lib=full_lib[tr_idx].astype(np.float64), yr5=yr5, dr5=dr5.astype("U32"), st5=np.array(st5, dtype="U32"),
        Xq_data=X_te_sp.data.astype(np.float32), Xq_indices=X_te_sp.indices.astype(np.int32),
        Xq_indptr=X_te_sp.indptr.astype(np.int32), Xq_shape=np.array(X_te_sp.shape, dtype=np.int32),
        Xq_lib=full_lib[te_idx].astype(np.float64), yq7=y7[te_idx], dq=dq.astype("U32"), cq=cq,
        genes=g_2k.astype("U32"), major_q=major[te_idx].astype("U32"),
    )
    exp = {
        "n_ref_cells": int(len(tr_idx)), "n_query_cells": int(len(te_idx)), "n_genes": int(len(g_2k)),
        "omitted_lineages": ["Myeloid_Mono_DC", "B_Lineage"],
        "ood_recall_omitted_myeloid_b": round(ood_myeloid_b, 4),
        "ood_rate_known_5lineages": round(ood_known5, 4),
        "theorem2_max_abs_err": float(ok["max_err"]),
        "aurc_all_expressed": round(float(ev["AURC_AllExpressed"].iloc[0]), 4),
        "far_cov10": round(float(ev["FAR_cov10"].iloc[0]), 4),
    }
    (V17 / "V20_RealData_BMMC_FoldA_ExpectedMetrics.json").write_text(json.dumps(exp, indent=2))
    sz_mb = (V17 / "V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz").stat().st_size / 1e6
    print(f"  Saved real human BMMC verification bundle ({sz_mb:.2f} MB): {exp}", flush=True)


if __name__ == "__main__":
    audit_1_all_three_prospective_symmetric_celltypist_jk()
    audit_2_spine_exact_denominators_and_ages()
    audit_3_gse164378_paired_and_real_bmmc_verify_bundle()
    print("\n[ALL V20 EXACT AUDITS & SYMMETRIC CELLTYPIST JACKKNIVES COMPLETE]")
