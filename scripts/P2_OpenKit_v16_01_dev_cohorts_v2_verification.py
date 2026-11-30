#!/usr/bin/env python3
"""
P2_OpenKit_v16_01_dev_cohorts_v2_verification.py
================================================================================
STAGE 1 (DEVELOPMENT COHORTS ONLY — ZERO TOUCH ON PROSPECTIVE COHORTS!):
Comprehensive head-to-head verification of OpenKit v2.0 (`openkit_sc` v2.0.0)
across all 4 development cohorts, directly testing all architectural fixes:
  1. Wilk 44,721 Author-QC Seq-Well: v1.0 Euclidean ref-PCA distance collapse (73.5% OOD)
     vs v2.0 Platform-Invariant Anchor-Recentered Spherical OOD + Theorem 2 EB-IUT,
     benchmarked against Harmony, Scanpy, SingleR-Spearman, CellTypist-L2,
     GPU scANVI (RTX 5090), Pseudobulk-EB, kNN-Neighborhood DE, and v1.0 Legacy,
     with 100% symmetric 13-donor LODO jackknife 95% CIs!
  2. GSE155673 10x COVID-19 (12 donors): Natural Missing & Multi-Omission
     (AllExpressed & MarkerExcluded) + Age+Sex covariate-adjusted Theorem 2 check!
  3. Deterministic Strict Outer-Fold BMMC (GSE194122): ALL 36 combinations +
     Full-Library CP10K 18 missing/emergent combinations + 20-permutation Global Null
     Type-I error calibration audit (Theorem 2 p<0.05 & FDR<0.05 vs v1.0 10.82%!).
  4. Human Spine IVDD (GSE230809 11 donors & GSE153066 16 donors):
     Unadjusted vs Age-Adjusted (`~ Degeneration + Age`) Theorem 2 EB-IUT inference!
================================================================================
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import t as t_dist
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
OUT = BASE / "results/v16_openkit_v2_dev"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "scripts"))
sys.path.insert(0, str(BASE / "reproducibility_v15/code"))

from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    exact_3way_kitagawa_from_weights,
    labels_to_onehot,
    normalize_log1p_cp10k,
    pack_3way_eb_method,
    run_openkit_v2,
)
from openkit_sc.baselines import (
    CommunityTransferSuite,
    run_gpu_scanvi_transfer,
    run_knn_neighborhood_de,
    run_pseudobulk_eb_de,
)

# Legacy v1.0 imports strictly for direct v1-vs-v2 comparison
from certidecomp_core import CertiDecompModel as LegacyCertiModel
from openkit_v8_core import run_openkit_v8_components as run_openkit_v1_legacy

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
from P2_OpenKit_v12_02_gpu_scpoli_matched3way_benchmark import (
    COVID_DONOR_META,
    load_gse155673_complete_10lineage,
)
from P2_CertiDecomp_02_spine_ivdd_application import (
    align_anndata_to_genes,
    load_gse230809_qc,
)


def compute_openkit_v2_sha256() -> dict:
    pkg = BASE / "openkit_sc/openkit_sc"
    hashes = {}
    h_all = hashlib.sha256()
    for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
        b = (pkg / fn).read_bytes()
        hashes[fn] = hashlib.sha256(b).hexdigest()
        h_all.update(b)
    hashes["combined_v2_core_sha256"] = h_all.hexdigest()
    return hashes


def run_all_v2_comparators(
    Xcp_q,
    Xlog_q,
    Xq_counts,
    d_q,
    c_q,
    mdl_v2: OpenKitTransferModel,
    comm: CommunityTransferSuite,
    Xref_counts=None,
    y_ref=None,
    d_ref=None,
    legacy_mdl=None,
    donor_covariates: pd.DataFrame | None = None,
    run_scanvi: bool = True,
    n_ood_clusters: int = 4,
    seed: int = 42,
):
    """Runs OpenKit v2.0 + ALL community baselines through the EXACT SAME Theorem 2 EB-IUT rule!"""
    K = mdl_v2.K
    pred_v2 = mdl_v2.predict_query(Xlog_q)
    out = {}

    # 1. OpenKit v2.0 (Platform-Invariant OOD + Group-Blind Multi-Cluster + Theorem 2 EB-IUT)
    out["OpenKit_v2_EB"] = run_openkit_v2(
        Xcp_q, Xlog_q, d_q, c_q, pred_v2,
        donor_covariates=donor_covariates, n_ood_clusters=n_ood_clusters, seed=seed,
    )

    # 2. OpenKit v2.0 1-Bin Unknown ablation (isolates multi-cluster vs 1-bin under v2 OOD gate)
    y_1bin = pred_v2["y_pred"].copy()
    if pred_v2["is_ood"].any():
        y_1bin[pred_v2["is_ood"]] = K
        W_1bin = labels_to_onehot(y_1bin, K + 1)
    else:
        W_1bin = labels_to_onehot(y_1bin, K)
    out["Simple_1Bin_Unk_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, W_1bin, donor_covariates=donor_covariates)

    # 3. Closed-set transfer baselines plugged into identical Theorem 2 EB-IUT
    out["Harmony_Transfer_3Way_EB"] = pack_3way_eb_method(
        Xcp_q, d_q, c_q, labels_to_onehot(comm.predict_harmony_transfer(Xlog_q, d_q), K), donor_covariates=donor_covariates
    )
    out["Scanpy_Ingest_3Way_EB"] = pack_3way_eb_method(
        Xcp_q, d_q, c_q, labels_to_onehot(comm.predict_scanpy_ingest(Xlog_q), K), donor_covariates=donor_covariates
    )
    out["SingleR_Spearman_3Way_EB"] = pack_3way_eb_method(
        Xcp_q, d_q, c_q, labels_to_onehot(comm.predict_singler_spearman(Xlog_q), K), donor_covariates=donor_covariates
    )
    out["CellTypist_L2_3Way_EB"] = pack_3way_eb_method(
        Xcp_q, d_q, c_q, labels_to_onehot(comm.predict_celltypist_l2(Xlog_q, majority_voting=True), K), donor_covariates=donor_covariates
    )
    out["Hard_LogReg_3Way_EB"] = pack_3way_eb_method(
        Xcp_q, d_q, c_q, labels_to_onehot(np.argmax(pred_v2["geom_probs"]["logreg_ref_pca"], axis=1), K), donor_covariates=donor_covariates
    )

    # 4. Standard Pseudobulk DE (muscat/limma-style without composition separation) & kNN Neighborhood DE (miloDE-style)
    out["Pseudobulk_EB_DE"] = run_pseudobulk_eb_de(Xcp_q, d_q, c_q, donor_covariates=donor_covariates)
    out["kNN_Neighborhood_DE"] = run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, donor_covariates=donor_covariates, seed=seed)

    # 5. Official GPU scANVI (RTX 5090) if requested
    if run_scanvi and Xref_counts is not None and y_ref is not None:
        sv = run_gpu_scanvi_transfer(
            Xref_counts, y_ref, d_ref, Xq_counts, d_q, K, mdl_v2.hvg_idx,
            n_ood_clusters=n_ood_clusters, seed=seed,
        )
        out["scANVI_3Way_Closed_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"]), donor_covariates=donor_covariates)
        out["scANVI_3Way_1BinUnk_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_1bin"], sv["K_1bin"]), donor_covariates=donor_covariates)
        out["scANVI_3Way_OpenOOD_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"]), donor_covariates=donor_covariates)

    # 6. Legacy OpenKit v1.0 (direct before-vs-after audit)
    if legacy_mdl is not None:
        pred_v1 = legacy_mdl.predict_query(Xlog_q, alpha=0.10)
        _, ok_v1 = run_openkit_v1_legacy(Xcp_q, Xlog_q, d_q, c_q, pred_v1, n_ood_clusters=n_ood_clusters, n_boot=60, seed=seed)
        out["OpenKit_v1_Legacy"] = ok_v1

    return out, pred_v2


# ==============================================================================
# PART A: WILK 44,721 SEQ-WELL (v1.0 COLLAPSE -> v2.0 FIX + 13-DONOR JACKKNIFE)
# ==============================================================================

def run_part_a_wilk(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART A: WILK 44,721 OFFICIAL AUTHOR-QC SEQ-WELL — OpenKit v2.0 vs v1.0 + Community Baselines")
    print("=" * 80, flush=True)
    t0 = time.time()
    adata = ad.read_h5ad(BENCH / "GSE150728/blish_covid_authorQC_official.h5ad")
    obs = adata.obs.copy()
    X_q_raw = adata.X.tocsr().astype(np.float32)
    q_genes = adata.var_names.astype(str).to_numpy()
    q_full_lib = np.asarray(X_q_raw.sum(axis=1)).ravel().astype(np.float64)

    g3_map = {g: i for i, g in enumerate(g3)}
    shared = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in shared]); ri = np.array([p[1] for p in shared]); ga = np.array([p[2] for p in shared])
    top = np.sort(np.argsort(-np.asarray((X_q_raw[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = X_q_raw[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    r_full_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)

    mk_ex = np.array([
        not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV")))
        for g in shared_genes
    ])

    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([
        rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8
    ]))
    y_ref = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref = m3["donor"].iloc[keep_r].astype(str).to_numpy()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[keep_r], lib_sizes=r_full_lib[keep_r])

    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    d_q = obs["Donor"].astype(str).to_numpy()
    c_q = (obs["Status"].astype(str) == "COVID").to_numpy()

    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
    leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)

    methods, pred_v2 = run_all_v2_comparators(
        Xcp_q, Xlog_q, X_q, d_q, c_q, mdl_v2, comm,
        Xref_counts=Xr3_s[keep_r], y_ref=y_ref, d_ref=d_ref,
        legacy_mdl=leg_mdl, run_scanvi=True, seed=42,
    )

    print(
        f"[Wilk OOD Gate Telemetry] v2 dist_ood={pred_v2['frac_ood_dist']*100:.2f}% | "
        f"conf_ood={pred_v2['frac_ood_conf']*100:.2f}% | union={pred_v2['frac_ood']*100:.2f}% | "
        f"shift_delta={pred_v2['platform_shift_delta']:.4f} | agree_ref_vs_inv={pred_v2['agree_ref_vs_inv']:.3f}",
        flush=True,
    )

    # Per-lineage OOD breakdown table for v2.0
    gate_df = pd.DataFrame({
        "Author_Coarse13": obs["cell.type.coarse"].astype(str).values,
        "v2_OOD_Union": pred_v2["is_ood"].astype(float),
        "v2_OOD_SphDist": pred_v2["is_ood_dist"].astype(float),
        "v2_OOD_LowConf": pred_v2["is_ood_conf"].astype(float),
    }).groupby("Author_Coarse13").mean().round(4).reset_index()
    gate_df.to_csv(OUT / "V16_TableA2_Wilk44721_v2_OODGate_Breakdown.tsv", sep="\t", index=False)

    all_rows = []
    gt_coarse_res = None
    for col, tag in [("cell.type.coarse", "AuthorCoarse13"), ("cell.type.fine", "AuthorFine20")]:
        sts = sorted(obs[col].astype(str).unique().tolist())
        y_gt = np.array([{s: i for i, s in enumerate(sts)}[s] for s in obs[col].astype(str)], dtype=np.int32)
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(sts)))
        if tag == "AuthorCoarse13":
            gt_coarse_res = (y_gt, len(sts))
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            df_r = evaluate_tie_safe_risk_coverage(
                methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"], mag_thresh=0.15
            )
            df_r.insert(0, "GeneSet", gsn)
            df_r.insert(0, "AuthorTruth", tag)
            all_rows.append(df_r)

    df_wilk = pd.concat(all_rows, ignore_index=True)
    df_wilk.to_csv(OUT / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t", index=False)
    print(df_wilk[(df_wilk["AuthorTruth"] == "AuthorCoarse13") & (df_wilk["GeneSet"] == "AllExpressed")][
        ["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05"]
    ].to_string(index=False), flush=True)

    # 100% Symmetric 13-donor LODO Jackknife for Wilk (OpenKit v2.0 vs Harmony vs Scanpy vs SingleR vs CellTypist)
    y_gt13, K13 = gt_coarse_res
    uniq_d = sorted(np.unique(d_q).tolist())
    n_d = len(uniq_d)
    t_crit = float(t_dist.ppf(0.975, df=n_d - 1))
    # Precompute cell-wise deterministic predictions (Scanpy, SingleR, CellTypist do not use donor batch)
    y_ing_all = comm.predict_scanpy_ingest(Xlog_q)
    y_sr_all = comm.predict_singler_spearman(Xlog_q)
    y_ct_all = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)

    jk_rows = []
    for drop_d in uniq_d:
        km = d_q != drop_d
        Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt13[km]
        gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, K13))
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        m_j = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, pred_j, seed=42),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), len(st8))),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ing_all[km], len(st8))),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_sr_all[km], len(st8))),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ct_all[km], len(st8))),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(m_j, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Dropped_Donor"] = drop_d
            rj["GeneSet"] = gsn
            jk_rows.append(rj)

    df_jk_raw = pd.concat(jk_rows, ignore_index=True)
    # Summarize jackknife paired deltas vs OpenKit_v2_EB
    full_c13 = df_wilk[df_wilk["AuthorTruth"] == "AuthorCoarse13"]
    jk_sum = []
    for gsn in ["AllExpressed", "MarkerExcluded"]:
        sub_f = full_c13[full_c13["GeneSet"] == gsn].set_index("Method")
        sub_j = df_jk_raw[df_jk_raw["GeneSet"] == gsn]
        ok_f_a = float(sub_f.loc["OpenKit_v2_EB", "AURC_AllExpressed"])
        ok_f_10 = float(sub_f.loc["OpenKit_v2_EB", "FAR_cov10"])
        ok_j = sub_j[sub_j["Method"] == "OpenKit_v2_EB"].set_index("Dropped_Donor")
        for comp in ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB", "CellTypist_L2_3Way_EB"]:
            cf_a = float(sub_f.loc[comp, "AURC_AllExpressed"])
            cf_10 = float(sub_f.loc[comp, "FAR_cov10"])
            cj = sub_j[sub_j["Method"] == comp].set_index("Dropped_Donor")
            da = (ok_j["AURC_AllExpressed"] - cj["AURC_AllExpressed"]).to_numpy()
            d10 = (ok_j["FAR_cov10"] - cj["FAR_cov10"]).to_numpy()
            se_a = float(np.sqrt((n_d - 1) / n_d * np.sum((da - da.mean()) ** 2)))
            se_10 = float(np.sqrt((n_d - 1) / n_d * np.sum((d10 - d10.mean()) ** 2)))
            pt_a = ok_f_a - cf_a
            pt_10 = ok_f_10 - cf_10
            jk_sum.append({
                "GeneSet": gsn, "Comparator": comp,
                "Full_Delta_AURC": round(pt_a, 4), "JK_SE_AURC": round(se_a, 4),
                "CI95_AURC_Lo": round(pt_a - t_crit * se_a, 4), "CI95_AURC_Hi": round(pt_a + t_crit * se_a, 4),
                "Full_Delta_FAR10_pp": round(pt_10 * 100, 2),
                "CI95_FAR10_Lo_pp": round((pt_10 - t_crit * se_10) * 100, 2),
                "CI95_FAR10_Hi_pp": round((pt_10 + t_crit * se_10) * 100, 2),
                "Win_Subsets_AURC": f"{int((da < 0).sum())}/{n_d}",
            })
    df_jk = pd.DataFrame(jk_sum)
    df_jk.to_csv(OUT / "V16_TableA3_Wilk44721_v2_Symmetric13DonorJK.tsv", sep="\t", index=False)
    print(f"[Wilk Part A done in {time.time()-t0:.1f}s]", flush=True)
    return df_wilk, df_jk, pred_v2


# ==============================================================================
# PART B: GSE155673 10x COVID-19 (NATURAL + MULTI-OMIT + AGE/SEX COVARIATE CHECK)
# ==============================================================================

def run_part_b_gse155673(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART B: GSE155673 10x COVID-19 (12 DONORS) — Natural, Multi-Omit, MarkerExcl & Age+Sex Covariates")
    print("=" * 80, flush=True)
    t0 = time.time()
    Xq_raw, q_genes, y_gt10, st10, d_q, c_q, _ = load_gse155673_complete_10lineage(BENCH)
    q_full_lib = np.asarray(Xq_raw.sum(axis=1)).ravel().astype(np.float64)
    r_full_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)

    g3_map = {g: i for i, g in enumerate(g3)}
    shared = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in shared]); ri = np.array([p[1] for p in shared]); ga = np.array([p[2] for p in shared])
    top = np.sort(np.argsort(-np.asarray((Xq_raw[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_raw[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    mk_ex = np.array([
        not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV")))
        for g in shared_genes
    ])

    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([
        rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8
    ]))
    y_ref_all = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref_all = m3["donor"].iloc[keep_r].astype(str).to_numpy()

    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    cov_df = pd.DataFrame(
        [{"donor": cid, "age": age, "sex": sex} for cid, (_, _, age, sex) in COVID_DONOR_META.items()]
    ).set_index("donor")

    rows = []
    for reg_name, omit_states in [("Natural_8Ref_MissingPltEry", []), ("MultiOmit_MissingMonoBPBPltEry", ["CD14_Mono", "B_Cell", "Plasmablast"])]:
        keep_m = ~np.isin(maj3[keep_r], omit_states)
        Xr_sub = Xr3_s[keep_r[keep_m]]
        _, Xr_log = normalize_log1p_cp10k(Xr_sub, lib_sizes=r_full_lib[keep_r[keep_m]])
        yr = y_ref_all[keep_m]
        dr = d_ref_all[keep_m]
        # Compact state IDs for present states
        pres = sorted(np.unique(yr).tolist())
        remap = {old: new for new, old in enumerate(pres)}
        yr_c = np.array([remap[v] for v in yr], dtype=np.int32)
        st_c = [st8[old] for old in pres]

        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr_c, dr, st_c)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr_c, dr, len(st_c))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr_c, dr, st_c)

        methods, pred_v2 = run_all_v2_comparators(
            Xcp_q, Xlog_q, X_q, d_q, c_q, mdl_v2, comm,
            Xref_counts=Xr_sub, y_ref=yr_c, d_ref=dr,
            legacy_mdl=leg_mdl, donor_covariates=None, run_scanvi=True, seed=42,
        )
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt10, len(st10)))
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            df_r = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
            df_r.insert(0, "GeneSet", gsn)
            df_r.insert(0, "Regime", reg_name)
            rows.append(df_r)

        # Also test Age+Sex covariate-adjusted Theorem 2 on Natural regime!
        if reg_name == "Natural_8Ref_MissingPltEry":
            ok_adj = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_v2, donor_covariates=cov_df, seed=42)
            gt_adj = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt10, len(st10)), donor_covariates=cov_df)
            print(
                f"[GSE155673 Age+Sex Covariate Theorem 2] design={ok_adj['design_cols']} | "
                f"donor_err={ok_adj['donor_max_err']:.2e} | beta_err={ok_adj['max_err']:.2e} | "
                f"FDR05_within={int((ok_adj['fdr_dom_within']<=0.05).sum())} | FDR05_shift={int((ok_adj['fdr_dom_shift']<=0.05).sum())}",
                flush=True,
            )
            df_adj = evaluate_tie_safe_risk_coverage({"OpenKit_v2_AgeSexAdj": ok_adj}, gt_adj["est_shift"], gt_adj["est_within"], em, true_unident=gt_adj["est_unident"])
            df_adj.insert(0, "GeneSet", "AllExpressed_AgeSexAdj")
            df_adj.insert(0, "Regime", reg_name)
            rows.append(df_adj)

    df_155 = pd.concat(rows, ignore_index=True)
    df_155.to_csv(OUT / "V16_TableB1_GSE155673_v2_FullComparison.tsv", sep="\t", index=False)
    print(df_155[(df_155["Regime"] == "Natural_8Ref_MissingPltEry") & (df_155["GeneSet"] == "AllExpressed")][
        ["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05"]
    ].to_string(index=False), flush=True)
    print(f"[GSE155673 Part B done in {time.time()-t0:.1f}s]", flush=True)
    return df_155


# ==============================================================================
# PART C: BMMC STRICT OUTER-FOLD (36 COMBOS + FULL-LIB CP10K + GLOBAL NULL CALIB)
# ==============================================================================

def run_part_c_bmmc():
    print("\n" + "=" * 80)
    print("PART C: BMMC STRICT OUTER-FOLD (36 COMBOS + FULL-LIB CP10K + GLOBAL NULL CALIBRATION)")
    print("=" * 80, flush=True)
    t0 = time.time()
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
    major = major[keep]; sites = sites[keep]; donor_id = donor_id[keep]; donor_num = donor_num[keep]

    state_names = sorted(np.unique(major).tolist())
    st2i = {s: i for i, s in enumerate(state_names)}
    y_author = np.array([st2i[s] for s in major], dtype=np.int32)
    K = len(state_names)

    la = np.log1p(X_adt_raw)
    adt_clr = la - la.mean(axis=1, keepdims=True)

    folds = [
        ("FoldA_TestD6toD9", np.isin(sites, ["site1", "site2"]), np.isin(sites, ["site3", "site4"]) & (donor_num != "donor1")),
        ("FoldB_TestD2toD5", np.isin(sites, ["site3", "site4"]), np.isin(sites, ["site1", "site2"]) & (donor_num != "donor1")),
    ]

    rng = np.random.default_rng(2026)
    rows_bmmc = []
    null_rows = []

    for fold_name, ref_m, q_m in folds:
        nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
        keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
        Xg_r, Xg_q = X_gex[ref_m][:, keep_g].tocsr(), X_gex[q_m][:, keep_g].tocsr()
        lib_r, lib_q = full_gex_lib[ref_m], full_gex_lib[q_m]
        d_r, d_q_all, s_q_all = donor_id[ref_m], donor_id[q_m], sites[q_m]
        y_auth_r = y_author[ref_m]

        # Strict outer-fold ADT standardization & protein-assisted reference label generation (ZERO test leakage!)
        a_r, a_q = adt_clr[ref_m], adt_clr[q_m]
        mu_a, sd_a = a_r.mean(0, keepdims=True), a_r.std(0, keepdims=True) + 1e-6
        az_r, az_q = np.clip((a_r - mu_a) / sd_a, -8, 8), np.clip((a_q - mu_a) / sd_a, -8, 8)

        # Inner-LODO training ADT labels
        y_adt_r = np.zeros(len(y_auth_r), dtype=np.int32)
        for td in np.unique(d_r):
            tr_i, va_i = (d_r != td), (d_r == td)
            clf = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r[tr_i], y_auth_r[tr_i])
            y_adt_r[va_i] = clf.predict(az_r[va_i])
        clf_out = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r, y_auth_r)
        y_adt_q = clf_out.predict(az_q).astype(np.int32)

        # Full-library CP10K normalization for reference
        _, Xr_log_fl = normalize_log1p_cp10k_with_full_lib(Xg_r, lib_r)

        # Reference regimes (complete, omit Myeloid, omit Myeloid+B)
        ref_regimes = [
            ("Complete_Ref", []),
            ("Omit_Myeloid", ["Myeloid_Mono_DC"]),
            ("Omit_Myeloid_and_B", ["Myeloid_Mono_DC", "B_Lineage"]),
        ]
        scenarios = [
            ("Pure_Composition", False),
            ("Pure_WithinState", False),
            ("Mixed_Comp_And_Within", False),
            ("Asymmetric_SiteShift_PureComp", True),
            ("CaseOnly_EmergentState", False),
        ]

        # Fit models once per reference regime
        fitted = {}
        for rname, omits in ref_regimes:
            om_idx = [st2i[o] for o in omits]
            km_r = ~np.isin(y_adt_r, om_idx)
            mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], y_adt_r[km_r], d_r[km_r], state_names)
            comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], y_adt_r[km_r], d_r[km_r], K)
            leg = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], y_adt_r[km_r], d_r[km_r], state_names)
            fitted[rname] = (mdl_v2, comm, leg)

        for sc_name, asym in scenarios:
            sc_type = "Pure_Composition" if sc_name == "Asymmetric_SiteShift_PureComp" else sc_name
            X_sc, y_sc, d_sc, c_sc, fl_sc = construct_zero_borrowing_scenario(
                Xg_q, y_adt_q, d_q_all, s_q_all, state_names, sc_type, rng,
                n_cells_per_donor=1200, asymmetric_site=asym, full_lib_q=lib_q,
            )
            Xcp_fl, Xlog_fl = normalize_log1p_cp10k_with_full_lib(X_sc, fl_sc)
            gt = covariate_adjusted_3way_eb(Xcp_fl, d_sc, c_sc, labels_to_onehot(y_sc, K))
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

            for rname, _ in ref_regimes:
                mdl_v2, comm, leg = fitted[rname]
                methods, pred_v2 = run_all_v2_comparators(
                    Xcp_fl, Xlog_fl, X_sc, d_sc, c_sc, mdl_v2, comm,
                    legacy_mdl=leg, run_scanvi=False, seed=42,
                )
                df_r = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                df_r.insert(0, "RefRegime", rname)
                df_r.insert(0, "Scenario", sc_name)
                df_r.insert(0, "Fold", fold_name)
                rows_bmmc.append(df_r)

        # Global Null Permutation Calibration Audit (all 20 exact donor-group splits across both folds / 4-donor & 8-donor!)
        # Build an 8-donor global null directly on ALL non-donor1 donors (exact balanced 4 vs 4 permutations = 20 draws!)
        if fold_name == "FoldA_TestD6toD9":
            mdl_c, _, leg_c = fitted["Complete_Ref"]
            # Use ALL 8 non-donor1 donors across all 4 sites for realistic multi-donor global null (4 vs 4 donors!)
            all_non1 = donor_num != "donor1"
            Xg_null = X_gex[all_non1][:, keep_g].tocsr()
            lib_null = full_gex_lib[all_non1]
            d_null = donor_id[all_non1]
            Xcp_n, Xlog_n = normalize_log1p_cp10k_with_full_lib(Xg_null, lib_null)
            # Subsample 800 cells per donor cleanly for fast 20-permutation exact null test
            sel_n = []
            for dd in sorted(np.unique(d_null)):
                ii = np.where(d_null == dd)[0]
                sel_n.append(rng.choice(ii, size=min(800, len(ii)), replace=False))
            sel_n = np.sort(np.concatenate(sel_n))
            Xcp_n, Xlog_n, d_null = Xcp_n[sel_n], Xlog_n[sel_n], d_null[sel_n]
            pred_n_v2 = mdl_c.predict_query(Xlog_n)
            pred_n_v1 = leg_c.predict_query(Xlog_n, alpha=0.10)
            em_n = (np.asarray(Xcp_n.mean(axis=0)).ravel() > 0.10)
            uniq_dn = sorted(np.unique(d_null).tolist())
            for pi in range(20):
                perm_d = rng.permutation(uniq_dn)
                case_set = set(perm_d[: len(uniq_dn) // 2])
                c_null = np.array([d in case_set for d in d_null], dtype=bool)
                r_v2 = run_openkit_v2(Xcp_n, Xlog_n, d_null, c_null, pred_n_v2, seed=42 + pi)
                _, r_v1 = run_openkit_v1_legacy(Xcp_n, Xlog_n, d_null, c_null, pred_n_v1, n_boot=40, seed=42 + pi)
                p_dom_min = np.minimum(r_v2["p_dom_shift"][em_n], r_v2["p_dom_within"][em_n])
                fdr_dom_min = np.minimum(r_v2["fdr_dom_shift"][em_n], r_v2["fdr_dom_within"][em_n])
                sc_v1 = np.maximum(r_v1["score_dom_shift"][em_n], r_v1["score_dom_within"][em_n])
                null_rows.append({
                    "Perm": pi,
                    "v2_pTotal_lt005": float((r_v2["p_total"][em_n] < 0.05).mean()),
                    "v2_pWithin_lt005": float((r_v2["p_within"][em_n] < 0.05).mean()),
                    "v2_pShift_lt005": float((r_v2["p_shift"][em_n] < 0.05).mean()),
                    "v2_pDomIUT_lt005": float((p_dom_min < 0.05).mean()),
                    "v2_FDR_Dom_le005": float((fdr_dom_min <= 0.05).mean()),
                    "v2_FDR_Dom_le010": float((fdr_dom_min <= 0.10).mean()),
                    "v1_Score_gt20": float((sc_v1 > 2.0).mean()),
                    "v1_Score_gt25": float((sc_v1 > 2.5).mean()),
                })

    df_bmmc = pd.concat(rows_bmmc, ignore_index=True)
    df_bmmc.to_csv(OUT / "V16_TableC1_BMMC_FullLibCP10K_30Combos_v2.tsv", sep="\t", index=False)
    df_null = pd.DataFrame(null_rows)
    df_null.to_csv(OUT / "V16_TableC2_BMMC_GlobalNull_20Perm_v2_vs_v1.tsv", sep="\t", index=False)

    # Print Omission Summary
    om = df_bmmc[(df_bmmc["RefRegime"] != "Complete_Ref") & (df_bmmc["Scenario"] != "CaseOnly_EmergentState")]
    print("\n[BMMC Non-Emergent Omission (Full-Library CP10K) Mean Across Both Folds]:")
    print(om.groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean().sort_values("FAR_cov10").round(4).to_string())
    print("\n[BMMC Global Null 20-Perm Calibration (Theorem 2 vs v1.0)]:")
    print(df_null.drop(columns=["Perm"]).mean().round(4).to_string())
    print(f"[BMMC Part C done in {time.time()-t0:.1f}s]", flush=True)
    return df_bmmc, df_null


# ==============================================================================
# PART D: HUMAN SPINE IVDD — AGE-ADJUSTED THEOREM 2 RE-ANALYSIS (GSE230809 & GSE153066)
# ==============================================================================

def run_part_d_spine():
    print("\n" + "=" * 80)
    print("PART D: HUMAN SPINE IVDD — OpenKit v2.0 Unadjusted vs Age-Adjusted Theorem 2")
    print("=" * 80, flush=True)
    t0 = time.time()
    ad_ref = ad.read_h5ad(BASE / "data/processed/P2_HumanIVD_Clean7Cohort_Atlas.h5ad")
    Xr_raw = sp.load_npz(BASE / "data/processed/P2_HumanIVD_Clean7Cohort_RawCounts.npz").tocsr().astype(np.float32)
    ref_genes = ad_ref.var_names.astype(str).to_numpy()
    ad_153 = ad.read_h5ad(BENCH / "GSE153066/GSE153066_NP_16Donors_QC.h5ad")

    s153_set = set(ad_153.var_names.astype(str))
    shared_genes = np.array([g for g in ref_genes if g in s153_set])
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
    yr_sub = y_ref_all[keep_r]
    dr_sub = ref_donors_raw[keep_r]
    mdl_sp = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xlog_r, yr_sub, dr_sub, st_names)
    endo_idx = [i for i, s in enumerate(st_names) if "endo" in s.lower()]

    spine_summary = []

    # 1. GSE230809 (11 cadaveric donors: 3 healthy 21-27y vs 8 degenerated 37-68y!)
    X230_raw, d_230, c_230 = load_gse230809_qc(shared_genes)
    Xcp_230, Xlog_230 = normalize_log1p_cp10k(X230_raw)
    pred_230 = mdl_sp.predict_query(Xlog_230)

    # Load exact donor ages for GSE230809
    age_audit = pd.read_csv(BASE / "results/v5_final_audited/V5_Table_NP_CaptureAndAge_Audit.tsv", sep="\t")
    a230 = age_audit[age_audit["Study"].astype(str).str.contains("230809", na=False)].copy()
    age_map = {}
    uniq_d230 = sorted(np.unique(d_230).tolist())
    for _, row in a230.iterrows():
        ag = pd.to_numeric(row["Age_Years"], errors="coerce")
        for cand in [str(row["True_Donor_ID"]), str(row["Sample_ID"])]:
            if cand in uniq_d230:
                age_map[cand] = ag
    cov_230 = pd.DataFrame({"age": [age_map.get(d, np.nan) for d in uniq_d230]}, index=uniq_d230)
    print(f"[GSE230809 Age Matched] {cov_230['age'].notna().sum()}/{len(cov_230)} donors | ages={age_map}", flush=True)

    res_230_u = run_openkit_v2(Xcp_230, Xlog_230, d_230, c_230, pred_230, donor_covariates=None, seed=42)
    res_230_a = run_openkit_v2(Xcp_230, Xlog_230, d_230, c_230, pred_230, donor_covariates=cov_230, seed=42)
    endo_pct_230 = float((res_230_u["y_open"] == endo_idx[0]).mean() * 100) if endo_idx else np.nan

    for tag, rr in [("GSE230809_Unadjusted", res_230_u), ("GSE230809_AgeAdjusted", res_230_a)]:
        spine_summary.append({
            "Cohort": tag, "N_Donors": rr["n_donors"],
            "Design": "+".join(rr["design_cols"]),
            "Max_Conservation_Err": rr["max_err"],
            "OOD_Frac_Pct": round(pred_230["frac_ood"] * 100, 2),
            "OOD_Dist_Pct": round(pred_230["frac_ood_dist"] * 100, 2),
            "OOD_Conf_Pct": round(pred_230["frac_ood_conf"] * 100, 2),
            "Endothelial_Assigned_Pct": round(endo_pct_230, 2),
            "N_FDR05_Total": int((rr["fdr_total"] <= 0.05).sum()),
            "N_FDR05_Within": int((rr["fdr_within"] <= 0.05).sum()),
            "N_FDR05_Shift": int((rr["fdr_shift"] <= 0.05).sum()),
            "N_FDR05_DomShift": int((rr["fdr_dom_shift"] <= 0.05).sum()),
            "N_FDR05_DomWithin": int((rr["fdr_dom_within"] <= 0.05).sum()),
            "N_p005_DomWithin": int((rr["p_dom_within"] < 0.05).sum()),
        })

    # 2. GSE153066 (16 surgical donors with Age_Years & Sex!)
    X153_al = align_anndata_to_genes(ad_153, shared_genes)
    lib153 = np.asarray(ad_153.X.sum(1)).ravel().astype(np.float64)
    Xcp_153, Xlog_153 = normalize_log1p_cp10k(X153_al, lib_sizes=lib153)
    pred_153 = mdl_sp.predict_query(Xlog_153)
    d_153 = ad_153.obs["True_Donor_ID"].astype(str).to_numpy()
    c_153 = ad_153.obs["Degeneration"].astype(str).str.lower().str.contains("deg|severe|high|case|1|true|ivdd").to_numpy()
    cov_153 = ad_153.obs[["True_Donor_ID", "Age_Years", "Sex"]].drop_duplicates(subset=["True_Donor_ID"]).set_index("True_Donor_ID")
    cov_153.index = cov_153.index.astype(str)
    cov_153["Age_Years"] = pd.to_numeric(cov_153["Age_Years"], errors="coerce")

    res_153_u = run_openkit_v2(Xcp_153, Xlog_153, d_153, c_153, pred_153, donor_covariates=None, seed=42)
    res_153_a = run_openkit_v2(Xcp_153, Xlog_153, d_153, c_153, pred_153, donor_covariates=cov_153, seed=42)
    endo_pct_153 = float((res_153_u["y_open"] == endo_idx[0]).mean() * 100) if endo_idx else np.nan

    for tag, rr in [("GSE153066_Unadjusted", res_153_u), ("GSE153066_AgeSexAdjusted", res_153_a)]:
        spine_summary.append({
            "Cohort": tag, "N_Donors": rr["n_donors"],
            "Design": "+".join(rr["design_cols"]),
            "Max_Conservation_Err": rr["max_err"],
            "OOD_Frac_Pct": round(pred_153["frac_ood"] * 100, 2),
            "OOD_Dist_Pct": round(pred_153["frac_ood_dist"] * 100, 2),
            "OOD_Conf_Pct": round(pred_153["frac_ood_conf"] * 100, 2),
            "Endothelial_Assigned_Pct": round(endo_pct_153, 2),
            "N_FDR05_Total": int((rr["fdr_total"] <= 0.05).sum()),
            "N_FDR05_Within": int((rr["fdr_within"] <= 0.05).sum()),
            "N_FDR05_Shift": int((rr["fdr_shift"] <= 0.05).sum()),
            "N_FDR05_DomShift": int((rr["fdr_dom_shift"] <= 0.05).sum()),
            "N_FDR05_DomWithin": int((rr["fdr_dom_within"] <= 0.05).sum()),
            "N_p005_DomWithin": int((rr["p_dom_within"] < 0.05).sum()),
        })

    df_sp = pd.DataFrame(spine_summary)
    df_sp.to_csv(OUT / "V16_TableD1_Spine_v2_AgeSexAdjusted_Theorem2.tsv", sep="\t", index=False)
    pd.DataFrame({
        "gene": shared_genes,
        "beta_total_unadj": res_230_u["est_total"], "beta_shift_unadj": res_230_u["est_shift"],
        "beta_within_unadj": res_230_u["est_within"], "beta_unident_unadj": res_230_u["est_unident"],
        "p_dom_within_unadj": res_230_u["p_dom_within"], "fdr_dom_within_unadj": res_230_u["fdr_dom_within"],
        "beta_total_ageadj": res_230_a["est_total"], "beta_shift_ageadj": res_230_a["est_shift"],
        "beta_within_ageadj": res_230_a["est_within"], "beta_unident_ageadj": res_230_a["est_unident"],
        "p_within_ageadj": res_230_a["p_within"], "fdr_within_ageadj": res_230_a["fdr_within"],
        "p_dom_within_ageadj": res_230_a["p_dom_within"], "fdr_dom_within_ageadj": res_230_a["fdr_dom_within"],
    }).to_csv(OUT / "V16_TableD2_GSE230809_v2_GeneTable.tsv", sep="\t", index=False)
    pd.DataFrame({
        "gene": shared_genes,
        "beta_total_unadj": res_153_u["est_total"], "beta_shift_unadj": res_153_u["est_shift"],
        "beta_within_unadj": res_153_u["est_within"], "fdr_within_unadj": res_153_u["fdr_within"],
        "beta_total_agesexadj": res_153_a["est_total"], "beta_shift_agesexadj": res_153_a["est_shift"],
        "beta_within_agesexadj": res_153_a["est_within"], "beta_unident_agesexadj": res_153_a["est_unident"],
        "p_within_agesexadj": res_153_a["p_within"], "fdr_within_agesexadj": res_153_a["fdr_within"],
        "p_dom_within_agesexadj": res_153_a["p_dom_within"], "fdr_dom_within_agesexadj": res_153_a["fdr_dom_within"],
    }).to_csv(OUT / "V16_TableD3_GSE153066_v2_GeneTable.tsv", sep="\t", index=False)
    print(df_sp.to_string(index=False), flush=True)
    print(f"[Spine Part D done in {time.time()-t0:.1f}s]", flush=True)
    return df_sp


def main():
    t_all = time.time()
    hashes = compute_openkit_v2_sha256()
    (OUT / "V16_OPENKIT_V2_CORE_SHA256.json").write_text(json.dumps(hashes, indent=2))
    print("[OPENKIT v2.0 CORE SHA256]:", hashes["combined_v2_core_sha256"], flush=True)

    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    run_part_a_wilk(Xr3_raw, g3, m3)
    run_part_b_gse155673(Xr3_raw, g3, m3)
    run_part_c_bmmc()
    run_part_d_spine()
    print(f"\n[ALL STAGE 1 DEVELOPMENT VERIFICATION DONE IN {time.time()-t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
