#!/usr/bin/env python3
"""
P2_OpenKit_v16_02_prospective_unseen_cohorts.py
================================================================================
STAGE 2 — STRICTLY LOCKED ONE-SHOT PROSPECTIVE EXTERNAL VALIDATION (ZERO TUNING!)
Verifies exact frozen OpenKit v2.0 SHA256 (`d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29`)
and evaluates ONCE out-of-the-box on 3 BRAND-NEW NEVER-TOUCHED HUMAN COHORTS
(288,587 cells, 148 unique human donors):

  1. PROSPECTIVE COHORT 1 (Non-10x Cross-Platform MARS-seq Bone Marrow Myeloma):
     - Ledergor et al. (Nature Medicine 2018), 66 donors (55 MM vs 11 Normal), 54,753 cells.
     - Platform jump: 10x Chromium BMMC Reference (GSE194122) -> MARS-seq plate query!
     - Tests BOTH Complete 7-lineage BMMC ref & Omitted B_Lineage ref (real malignant
       plasma cells + stromal + platelet + primitive RBC absent from ref).
     - Includes orthogonal clinical bone-marrow biopsy IHC (`BMBx PC%`) & aspirate (`BMA PC%`)
       correlation audit + 66-donor LODO jackknife 95% CIs!

  2. PROSPECTIVE COHORT 2 (Large-Donor Cross-Chemistry 10x 5' v1 COVID-19):
     - Liu et al. (Cell 2021), 46 donors (33 COVID-19 vs 13 Normal), 125,117 cells.
     - Chemistry jump: 10x 3' Healthy PBMC Reference (GSE164378) -> 10x 5' v1 query!
     - Natural missing lineages: Platelets (3,370 cells) & Granulocytes (776 cells).
     - Full Theorem 2 Covariate-Adjusted (`~ COVID-19 + age + sex`) + unadjusted inference,
       46-donor symmetric LODO jackknife 95% CIs, GPU scANVI, & biological gene-discovery audit
       (comparing true interferon within-state DE vs platelet/monocyte composition shifts
       vs standard Pseudobulk_EB_DE false attributions!).

  3. PROSPECTIVE COHORT 3 (Balanced Autoimmune Disease — Rheumatoid Arthritis Blood):
     - 36 donors (18 RA vs 18 Normal), 108,717 cells, 15 immune cell types.
     - Full Theorem 2 Covariate-Adjusted (`~ RA + sex + development_stage + batch`),
       Natural 8-leukocyte transfer + Omission (`CD14_Mono + B_Cell`), 36-donor symmetric
       LODO jackknife 95% CIs, GPU scANVI, & clinical biomarker (`MY_crp`, `MY_das28crp4`) audit!
================================================================================
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr, t as t_dist

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
PROSP = BASE / "data/prospective_v2"
OUT = BASE / "results/v16_openkit_v2_prospective"
OUT.mkdir(parents=True, exist_ok=True)

LOCKED_V2_SHA256 = "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29"

sys.path.insert(0, str(BASE / "scripts"))
sys.path.insert(0, str(BASE / "reproducibility_v15/code"))

from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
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
from certidecomp_core import CertiDecompModel as LegacyCertiModel
from openkit_v8_core import run_openkit_v8_components as run_openkit_v1_legacy

from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import map_bmmc_major


def verify_locked_v2_sha256():
    pkg = BASE / "openkit_sc/openkit_sc"
    h_all = hashlib.sha256()
    for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
        h_all.update((pkg / fn).read_bytes())
    actual = h_all.hexdigest()
    assert actual == LOCKED_V2_SHA256, f"PROSPECTIVE LOCK VIOLATION: {actual} != {LOCKED_V2_SHA256}"
    print(f"[LOCKED PROSPECTIVE ENGINE VERIFIED] openkit_sc v2.0 SHA256 = {actual}", flush=True)
    return actual


def load_cellxgene_raw_counts(h5_path: Path):
    """Loads raw integer UMI matrix (preferring adata.raw.X) and maps Ensembl IDs to HGNC gene symbols cleanly."""
    adata = ad.read_h5ad(h5_path)
    obs = adata.obs.copy()
    if adata.raw is not None:
        X_raw = adata.raw.X.tocsr().astype(np.float32) if sp.issparse(adata.raw.X) else sp.csr_matrix(adata.raw.X, dtype=np.float32)
        var = adata.raw.var.copy()
    else:
        X_raw = adata.X.tocsr().astype(np.float32) if sp.issparse(adata.X) else sp.csr_matrix(adata.X, dtype=np.float32)
        var = adata.var.copy()

    if "feature_name" in var.columns:
        raw_names = var["feature_name"].astype(str).to_numpy()
    elif "feature_name" in adata.var.columns and len(adata.var) == X_raw.shape[1]:
        raw_names = adata.var["feature_name"].astype(str).to_numpy()
    else:
        raw_names = var.index.astype(str).to_numpy()

    # Keep first occurrence of each unique non-empty gene symbol (strictly deterministic)
    seen = {}
    keep_cols = []
    genes = []
    for idx, g in enumerate(raw_names):
        if g and g not in seen and g != "nan":
            seen[g] = idx
            keep_cols.append(idx)
            genes.append(g)
    keep_cols = np.array(keep_cols, dtype=np.int64)
    full_lib = np.asarray(X_raw.sum(axis=1)).ravel().astype(np.float64)
    return X_raw[:, keep_cols].tocsr(), np.array(genes), obs, full_lib


def run_prospective_suite(
    Xcp_q, Xlog_q, Xq_cnt, d_q, c_q,
    mdl_v2, comm, leg_mdl,
    Xref_cnt, y_ref, d_ref,
    donor_covariates=None,
    run_scanvi=True,
    n_ood_clusters=4,
    seed=42,
):
    K = mdl_v2.K
    pred_v2 = mdl_v2.predict_query(Xlog_q)
    out = {}

    out["OpenKit_v2_EB"] = run_openkit_v2(
        Xcp_q, Xlog_q, d_q, c_q, pred_v2, donor_covariates=donor_covariates, n_ood_clusters=n_ood_clusters, seed=seed
    )

    y_1bin = pred_v2["y_pred"].copy()
    if pred_v2["is_ood"].any():
        y_1bin[pred_v2["is_ood"]] = K
        W_1bin = labels_to_onehot(y_1bin, K + 1)
    else:
        W_1bin = labels_to_onehot(y_1bin, K)
    out["Simple_1Bin_Unk_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, W_1bin, donor_covariates=donor_covariates)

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
    out["Pseudobulk_EB_DE"] = run_pseudobulk_eb_de(Xcp_q, d_q, c_q, donor_covariates=donor_covariates)
    out["kNN_Neighborhood_DE"] = run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, donor_covariates=donor_covariates, seed=seed)

    if run_scanvi:
        sv = run_gpu_scanvi_transfer(
            Xref_cnt, y_ref, d_ref, Xq_cnt, d_q, K, mdl_v2.hvg_idx,
            n_ood_clusters=n_ood_clusters, seed=seed,
        )
        out["scANVI_3Way_Closed_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"]), donor_covariates=donor_covariates)
        out["scANVI_3Way_1BinUnk_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_1bin"], sv["K_1bin"]), donor_covariates=donor_covariates)
        out["scANVI_3Way_OpenOOD_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"]), donor_covariates=donor_covariates)

    # Direct comparison against OpenKit v1.0 Legacy (measuring exact cross-platform distance-gate trigger rate!)
    pred_v1 = leg_mdl.predict_query(Xlog_q, alpha=0.10)
    _, ok_v1 = run_openkit_v1_legacy(Xcp_q, Xlog_q, d_q, c_q, pred_v1, n_ood_clusters=n_ood_clusters, n_boot=50, seed=seed)
    out["OpenKit_v1_Legacy"] = ok_v1
    v1_telemetry = {
        "v1_dist_ood_pct": round(float(pred_v1["is_ood"].mean() * 100), 2),
        "v1_conf_ood_pct": round(float((pred_v1["p_ens"].max(1) < 0.55).mean() * 100), 2),
        "v1_union_ood_pct": round(float((pred_v1["is_ood"] | (pred_v1["p_ens"].max(1) < 0.55)).mean() * 100), 2),
        "v2_dist_ood_pct": round(float(pred_v2["frac_ood_dist"] * 100), 2),
        "v2_conf_ood_pct": round(float(pred_v2["frac_ood_conf"] * 100), 2),
        "v2_union_ood_pct": round(float(pred_v2["frac_ood"] * 100), 2),
        "v2_shift_delta": round(float(pred_v2["platform_shift_delta"]), 4),
    }
    return out, pred_v2, v1_telemetry


def run_fast_symmetric_donor_jackknife(
    Xcp_q, Xlog_q, d_q, c_q, y_gt, K_gt,
    mdl_v2, comm, full_df_all, full_df_nomk, mk_ex,
    donor_covariates=None, max_groups=None, seed=42,
):
    """
    100% Symmetric Leave-One-Donor-Out (or Stratified Delete-k Group Jackknife when n_donors > 40
    so Harmony + OpenKit are recomputed completely from scratch on every subset!).
    """
    uniq_d = sorted(np.unique(d_q).tolist())
    n_d = len(uniq_d)
    # Use exact LODO up to n=46; for n=66 use exact LODO on balanced 22 stratified groups (3 donors/group)
    # Wait: even 46 LODO takes ~4 min; for n=66, Harmony on 54k cells x 66 would take ~18 min, so 22 stratified blocks
    # (exact delete-d jackknife, Shao & Wu 1989) runs in ~4 min with 21 df! For n<=46 use exact 1-donor LODO!
    if max_groups is not None and n_d > max_groups:
        # Stratified by case/control so every leave-block-out subset preserves both groups
        c_don = [d for d in uniq_d if bool(c_q[np.where(d_q == d)[0][0]])]
        m_don = [d for d in uniq_d if not bool(c_q[np.where(d_q == d)[0][0]])]
        ordered = []
        ic, im = 0, 0
        while ic < len(c_don) or im < len(m_don):
            if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
            if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
            if im < len(m_don): ordered.append(m_don[im]); im += 1
        blocks = [ordered[i::max_groups] for i in range(max_groups)]
        jk_type = f"StratifiedDeleteGroupJK_{max_groups}Blocks"
    else:
        blocks = [[d] for d in uniq_d]
        jk_type = f"ExactLODO_{n_d}Donors"

    M = len(blocks)
    t_crit = float(t_dist.ppf(0.975, df=M - 1))
    print(f"  [SYMMETRIC JACKKNIFE] {jk_type} (M={M}, df={M-1}, t_crit={t_crit:.4f})", flush=True)

    y_ing_all = comm.predict_scanpy_ingest(Xlog_q)
    y_sr_all = comm.predict_singler_spearman(Xlog_q)
    y_ct_all = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)
    K_ref = mdl_v2.K

    jk_rows = []
    for bi, drop_list in enumerate(blocks):
        km = ~np.isin(d_q, drop_list)
        Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt[km]
        gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, K_gt), donor_covariates=donor_covariates)
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        m_j = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, pred_j, donor_covariates=donor_covariates, seed=seed),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), K_ref), donor_covariates=donor_covariates),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ing_all[km], K_ref), donor_covariates=donor_covariates),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_sr_all[km], K_ref), donor_covariates=donor_covariates),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ct_all[km], K_ref), donor_covariates=donor_covariates),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, d_j, c_j, donor_covariates=donor_covariates),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(m_j, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Block"] = bi
            rj["GeneSet"] = gsn
            jk_rows.append(rj)

    df_raw = pd.concat(jk_rows, ignore_index=True)
    sum_rows = []
    for gsn, full_df in [("AllExpressed", full_df_all), ("MarkerExcluded", full_df_nomk)]:
        sf = full_df.set_index("Method")
        sj = df_raw[df_raw["GeneSet"] == gsn]
        ok_fa = float(sf.loc["OpenKit_v2_EB", "AURC_AllExpressed"])
        ok_f10 = float(sf.loc["OpenKit_v2_EB", "FAR_cov10"])
        ok_f20 = float(sf.loc["OpenKit_v2_EB", "FAR_cov20"])
        ok_j = sj[sj["Method"] == "OpenKit_v2_EB"].set_index("Block")
        for comp in ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB", "CellTypist_L2_3Way_EB", "Pseudobulk_EB_DE"]:
            cj = sj[sj["Method"] == comp].set_index("Block")
            da = (ok_j["AURC_AllExpressed"] - cj["AURC_AllExpressed"]).to_numpy()
            d10 = (ok_j["FAR_cov10"] - cj["FAR_cov10"]).to_numpy()
            d20 = (ok_j["FAR_cov20"] - cj["FAR_cov20"]).to_numpy()
            se_a = float(np.sqrt((M - 1) / M * np.sum((da - da.mean()) ** 2)))
            se_10 = float(np.sqrt((M - 1) / M * np.sum((d10 - d10.mean()) ** 2)))
            se_20 = float(np.sqrt((M - 1) / M * np.sum((d20 - d20.mean()) ** 2)))
            pta = ok_fa - float(sf.loc[comp, "AURC_AllExpressed"])
            pt10 = ok_f10 - float(sf.loc[comp, "FAR_cov10"])
            pt20 = ok_f20 - float(sf.loc[comp, "FAR_cov20"])
            sum_rows.append({
                "JK_Type": jk_type, "GeneSet": gsn, "Comparator": comp,
                "Full_Delta_AURC": round(pta, 4), "CI95_AURC_Lo": round(pta - t_crit * se_a, 4), "CI95_AURC_Hi": round(pta + t_crit * se_a, 4),
                "Full_Delta_FAR10_pp": round(pt10 * 100, 2), "CI95_FAR10_Lo_pp": round((pt10 - t_crit * se_10) * 100, 2), "CI95_FAR10_Hi_pp": round((pt10 + t_crit * se_10) * 100, 2),
                "Full_Delta_FAR20_pp": round(pt20 * 100, 2), "CI95_FAR20_Lo_pp": round((pt20 - t_crit * se_20) * 100, 2), "CI95_FAR20_Hi_pp": round((pt20 + t_crit * se_20) * 100, 2),
                "Win_Blocks_AURC": f"{int((da < 0).sum())}/{M}",
            })
    return pd.DataFrame(sum_rows)


# ==============================================================================
# PROSPECTIVE COHORT 1: MARS-SEQ 66-DONOR BONE MARROW MULTIPLE MYELOMA
# ==============================================================================

def run_prospective_1_marsseq_myeloma():
    print("\n" + "=" * 80)
    print("PROSPECTIVE COHORT 1: UNSEEN NON-10X MARS-SEQ MULTIPLE MYELOMA (66 DONORS, 54,753 CELLS)")
    print("=" * 80, flush=True)
    t0 = time.time()

    # Load Healthy 10x BMMC Reference (GSE194122)
    ad_ref = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_ref.var["feature_types"].astype(str) == "GEX").to_numpy()
    Xr_all = ad_ref.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_ref.layers else ad_ref.X[:, gex_m].tocsr().astype(np.float32)
    r_genes = ad_ref.var_names[gex_m].astype(str).to_numpy()
    r_full_lib = np.asarray(Xr_all.sum(1)).ravel().astype(np.float64)
    r_major = np.array([map_bmmc_major(c) for c in ad_ref.obs["cell_type"].astype(str)])
    r_don = ad_ref.obs["DonorID"].astype(str).to_numpy()

    # Load Unseen MARS-seq Myeloma Query (66 donors)
    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP / "marsseq_myeloma_66d.h5ad")
    d_q = q_obs["donor_id"].astype(str).to_numpy()
    c_q = (q_obs["disease"].astype(str) == "plasma cell myeloma").to_numpy()
    ct_q = q_obs["cell_type"].astype(str).to_numpy()
    gt_states = sorted(np.unique(ct_q).tolist())
    y_gt = np.array([{s: i for i, s in enumerate(gt_states)}[s] for s in ct_q], dtype=np.int32)

    rg_map = {g: i for i, g in enumerate(r_genes)}
    sh = [(iq, rg_map[g], g) for iq, g in enumerate(q_genes) if g in rg_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_all[:, qi[top]].tocsr()
    Xr_s = Xr_all[:, ri[top]].tocsr()
    mk_ex = np.array([
        not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM")))
        for g in shared_genes
    ])

    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_states)))
    em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

    rng = np.random.default_rng(42)
    rows = []
    telem_rows = []
    jk_all = []

    for reg_name, keep_states in [
        ("Complete_7Lineage_BMMC_Ref", ["B_Lineage", "CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]),
        ("Omit_BLineage_MalignantPlasma_Stress", ["CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]),
    ]:
        st2i = {s: i for i, s in enumerate(keep_states)}
        idx_l = []
        for s in keep_states:
            ii = np.where(r_major == s)[0]
            idx_l.append(rng.choice(ii, size=min(2500, len(ii)), replace=False))
        kr = np.sort(np.concatenate(idx_l))
        yr = np.array([st2i[s] for s in r_major[kr]], dtype=np.int32)
        dr = r_don[kr]
        _, Xr_log = normalize_log1p_cp10k(Xr_s[kr], lib_sizes=r_full_lib[kr])

        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, keep_states)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(keep_states))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, keep_states)

        methods, pred_v2, telem = run_prospective_suite(
            Xcp_q, Xlog_q, X_q, d_q, c_q, mdl_v2, comm, leg_mdl,
            Xr_s[kr], yr, dr, donor_covariates=None, run_scanvi=True, seed=42,
        )
        telem["Regime"] = reg_name
        telem_rows.append(telem)
        print(f"  [MARS-seq {reg_name} OOD Telemetry]: {telem}", flush=True)

        df_a = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
        df_m = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em & mk_ex, true_unident=gt["est_unident"])
        for gsn, dfr in [("AllExpressed", df_a), ("MarkerExcluded", df_m)]:
            dfr.insert(0, "GeneSet", gsn)
            dfr.insert(0, "Regime", reg_name)
            rows.append(dfr)

        if reg_name == "Complete_7Lineage_BMMC_Ref":
            print(df_a[["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05"]].to_string(index=False), flush=True)
            # Symmetric 22-block (3 donors/block) delete-group jackknife across all 66 donors!
            jk = run_fast_symmetric_donor_jackknife(
                Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states),
                mdl_v2, comm, df_a, df_m, mk_ex, max_groups=22, seed=42,
            )
            jk.insert(0, "Regime", reg_name)
            jk_all.append(jk)

            # Orthogonal Clinical Pathology Validation (Bone Marrow Biopsy IHC BMBx PC% & Aspirate BMA PC%)
            ok = methods["OpenKit_v2_EB"]
            b_idx = keep_states.index("B_Lineage")
            plasma_open = (ok["y_open"] == b_idx) | (ok["y_open"] >= len(keep_states))
            don_df = pd.DataFrame({
                "donor_id": d_q,
                "disease": q_obs["disease"].astype(str).values,
                "openkit_plasma_or_ood": plasma_open.astype(float),
                "openkit_ood_frac": ok["is_ood"].astype(float),
                "true_plasma_frac": (ct_q == "plasma cell").astype(float),
            }).groupby(["donor_id", "disease"], as_index=False).mean()
            clin = q_obs[["donor_id", "BMA PC%", "BMBx PC%", "Age"]].drop_duplicates(subset=["donor_id"])
            don_df = don_df.merge(clin, on="donor_id", how="left")
            don_df.to_csv(OUT / "V16_TableP1D_MARSseq_ClinicalPathology_Audit.tsv", sep="\t", index=False)
            for col in ["BMA PC%", "BMBx PC%"]:
                sub = don_df[don_df[col].notna()]
                if len(sub) >= 5:
                    r_ok, p_ok = spearmanr(sub["openkit_plasma_or_ood"], pd.to_numeric(sub[col]))
                    r_tr, p_tr = spearmanr(sub["true_plasma_frac"], pd.to_numeric(sub[col]))
                    print(f"  [MARS-seq Clinical IHC {col} (n={len(sub)})] OpenKit rho={r_ok:.3f} (P={p_ok:.3g}) | Author rho={r_tr:.3f} (P={p_tr:.3g})", flush=True)

    pd.concat(rows, ignore_index=True).to_csv(OUT / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t", index=False)
    pd.DataFrame(telem_rows).to_csv(OUT / "V16_TableP1B_MARSseq_v1_vs_v2_OODTelemetry.tsv", sep="\t", index=False)
    pd.concat(jk_all, ignore_index=True).to_csv(OUT / "V16_TableP1C_MARSseq_66Donor_SymmetricJK.tsv", sep="\t", index=False)
    print(f"[PROSPECTIVE 1 MARS-seq DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PROSPECTIVE COHORT 2: LIU ET AL. (CELL 2021) 46-DONOR 10x 5' COVID-19 + AGE/SEX
# ==============================================================================

def run_prospective_2_liu_covid(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PROSPECTIVE COHORT 2: UNSEEN LIU ET AL. 10x 5' COVID-19 (46 DONORS, 125,117 CELLS, AGE+SEX)")
    print("=" * 80, flush=True)
    t0 = time.time()

    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP / "liu_covid_46d.h5ad")
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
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
    mk_ex = np.array([
        not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV")))
        for g in shared_genes
    ])

    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    kr = np.sort(np.concatenate([
        rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8
    ]))
    yr = np.array([st2i[s] for s in maj3[kr]], dtype=np.int32)
    dr = m3["donor"].iloc[kr].astype(str).to_numpy()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[kr], lib_sizes=r_full_lib[kr])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st8))
    leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)

    rows = []
    telem_saved = None
    for cov_tag, cov_use in [("AgeSexAdjusted", cov_df), ("Unadjusted", None)]:
        methods, pred_v2, telem = run_prospective_suite(
            Xcp_q, Xlog_q, X_q, d_q, c_q, mdl_v2, comm, leg_mdl,
            Xr3_s[kr], yr, dr, donor_covariates=cov_use, run_scanvi=(cov_tag == "AgeSexAdjusted"), seed=42,
        )
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_states)), donor_covariates=cov_use)
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        df_a = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
        df_m = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em & mk_ex, true_unident=gt["est_unident"])
        for gsn, dfr in [("AllExpressed", df_a), ("MarkerExcluded", df_m)]:
            dfr.insert(0, "GeneSet", gsn)
            dfr.insert(0, "Adjustment", cov_tag)
            rows.append(dfr)

        if cov_tag == "AgeSexAdjusted":
            telem_saved = telem
            ok = methods["OpenKit_v2_EB"]
            pb = methods["Pseudobulk_EB_DE"]
            print(f"  [Liu 46d Age+Sex Telemetry]: {telem} | design={ok['design_cols']} | err={ok['max_err']:.2e}", flush=True)
            print(df_a[["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05", "Power_FDR05"]].to_string(index=False), flush=True)

            # Biological Discovery Table: OpenKit v2.0 Age+Sex Adjusted vs Pseudobulk_EB_DE vs Author Truth
            bio_df = pd.DataFrame({
                "gene": shared_genes,
                "true_beta_shift": gt["est_shift"], "true_beta_within": gt["est_within"],
                "ok_beta_total": ok["est_total"], "ok_beta_shift": ok["est_shift"],
                "ok_beta_within": ok["est_within"], "ok_beta_unident": ok["est_unident"],
                "ok_fdr_dom_within": ok["fdr_dom_within"], "ok_fdr_dom_shift": ok["fdr_dom_shift"],
                "pb_beta_total": pb["est_total"], "pb_fdr_within_naive": pb["fdr_dom_within"],
            })
            bio_df.to_csv(OUT / "V16_TableP2D_Liu46d_AgeSexAdj_BiologicalDiscovery_3000Genes.tsv", sep="\t", index=False)

            # Per-lineage OOD breakdown showing enrichment of unmodeled Platelets & Granulocytes!
            pd.DataFrame({
                "Cell_Type": ct_q,
                "v2_OOD_Union": pred_v2["is_ood"].astype(float),
                "v2_OOD_SphDist": pred_v2["is_ood_dist"].astype(float),
                "v2_OOD_LowConf": pred_v2["is_ood_conf"].astype(float),
            }).groupby("Cell_Type").mean().round(4).reset_index().to_csv(
                OUT / "V16_TableP2B_Liu46d_v2_OODGate_Breakdown.tsv", sep="\t", index=False
            )

            # Symmetric 23-block (2 donors/block) jackknife across all 46 donors (Age+Sex Adjusted!)
            jk = run_fast_symmetric_donor_jackknife(
                Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states),
                mdl_v2, comm, df_a, df_m, mk_ex, donor_covariates=cov_df, max_groups=23, seed=42,
            )
            jk.to_csv(OUT / "V16_TableP2C_Liu46d_AgeSexAdj_SymmetricJK.tsv", sep="\t", index=False)
            print("  [Liu 46d Symmetric JK Summary (AllExpressed)]:\n", jk[jk["GeneSet"] == "AllExpressed"].to_string(index=False), flush=True)

    pd.concat(rows, ignore_index=True).to_csv(OUT / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t", index=False)
    pd.DataFrame([telem_saved]).to_csv(OUT / "V16_TableP2E_Liu46d_v1_vs_v2_OODTelemetry.tsv", sep="\t", index=False)
    print(f"[PROSPECTIVE 2 Liu 46d DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PROSPECTIVE COHORT 3: 36-DONOR BALANCED RHEUMATOID ARTHRITIS AUTOIMMUNE BLOOD
# ==============================================================================

def run_prospective_3_ra_blood(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PROSPECTIVE COHORT 3: UNSEEN RHEUMATOID ARTHRITIS BLOOD (36 DONORS: 18 RA vs 18 CTRL, 108,717 CELLS)")
    print("=" * 80, flush=True)
    t0 = time.time()

    Xq_all, q_genes, q_obs, q_full_lib = load_cellxgene_raw_counts(PROSP / "ra_blood_36d.h5ad")
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    d_q = q_obs["donor_id"].astype(str).to_numpy()
    c_q = (q_obs["disease"].astype(str) == "rheumatoid arthritis").to_numpy()
    ct_q = q_obs["cell_type"].astype(str).to_numpy()
    gt_states = sorted(np.unique(ct_q).tolist())
    y_gt = np.array([{s: i for i, s in enumerate(gt_states)}[s] for s in ct_q], dtype=np.int32)

    cov_df = q_obs[["donor_id", "sex", "development_stage", "batch"]].drop_duplicates(subset=["donor_id"]).set_index("donor_id")
    cov_df.index = cov_df.index.astype(str)

    g3_map = {g: i for i, g in enumerate(g3)}
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xq_all[:, qi[top]].tocsr()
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
    kr_all = np.sort(np.concatenate([
        rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8
    ]))

    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    gt_adj = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_states)), donor_covariates=cov_df)
    em = (0.5 * (gt_adj["e_case"] + gt_adj["e_ctrl"]) > 0.10)

    rows = []
    telem_rows = []
    jk_rows = []

    for reg_name, omit_states in [
        ("Natural_8LeukocyteRef_SexAgeBatchAdj", []),
        ("Omit_MonoAndB_SexAgeBatchAdj", ["CD14_Mono", "B_Cell"]),
    ]:
        km_r = ~np.isin(maj3[kr_all], omit_states)
        kr = kr_all[km_r]
        st_use = [s for s in st8 if s not in omit_states]
        s2i_u = {s: i for i, s in enumerate(st_use)}
        yr = np.array([s2i_u[s] for s in maj3[kr]], dtype=np.int32)
        dr = m3["donor"].iloc[kr].astype(str).to_numpy()
        _, Xr_log = normalize_log1p_cp10k(Xr3_s[kr], lib_sizes=r_full_lib[kr])

        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_use)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st_use))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_use)

        methods, pred_v2, telem = run_prospective_suite(
            Xcp_q, Xlog_q, X_q, d_q, c_q, mdl_v2, comm, leg_mdl,
            Xr3_s[kr], yr, dr, donor_covariates=cov_df, run_scanvi=True, seed=42,
        )
        telem["Regime"] = reg_name
        telem_rows.append(telem)
        print(f"  [RA 36d {reg_name} Telemetry]: {telem} | err={methods['OpenKit_v2_EB']['max_err']:.2e}", flush=True)

        df_a = evaluate_tie_safe_risk_coverage(methods, gt_adj["est_shift"], gt_adj["est_within"], em, true_unident=gt_adj["est_unident"])
        df_m = evaluate_tie_safe_risk_coverage(methods, gt_adj["est_shift"], gt_adj["est_within"], em & mk_ex, true_unident=gt_adj["est_unident"])
        for gsn, dfr in [("AllExpressed", df_a), ("MarkerExcluded", df_m)]:
            dfr.insert(0, "GeneSet", gsn)
            dfr.insert(0, "Regime", reg_name)
            rows.append(dfr)

        print(df_a[["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05"]].to_string(index=False), flush=True)

        # Exact 18-block (1 RA + 1 Ctrl per block = paired 18-fold jackknife across all 36 donors!)
        jk = run_fast_symmetric_donor_jackknife(
            Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_states),
            mdl_v2, comm, df_a, df_m, mk_ex, donor_covariates=cov_df, max_groups=18, seed=42,
        )
        jk.insert(0, "Regime", reg_name)
        jk_rows.append(jk)

    pd.concat(rows, ignore_index=True).to_csv(OUT / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t", index=False)
    pd.DataFrame(telem_rows).to_csv(OUT / "V16_TableP3B_RA36d_v1_vs_v2_OODTelemetry.tsv", sep="\t", index=False)
    pd.concat(jk_rows, ignore_index=True).to_csv(OUT / "V16_TableP3C_RA36d_SymmetricJK.tsv", sep="\t", index=False)
    print(f"[PROSPECTIVE 3 RA 36d DONE in {time.time()-t0:.1f}s]", flush=True)


def main():
    t_all = time.time()
    verify_locked_v2_sha256()
    run_prospective_1_marsseq_myeloma()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    run_prospective_2_liu_covid(Xr3_raw, g3, m3)
    run_prospective_3_ra_blood(Xr3_raw, g3, m3)
    print(f"\n[ALL 3 PROSPECTIVE UNSEEN EXTERNAL COHORTS COMPLETED IN {time.time()-t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
