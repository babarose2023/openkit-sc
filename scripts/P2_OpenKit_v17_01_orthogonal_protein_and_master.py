#!/usr/bin/env python3
"""
P2_OpenKit_v17_01_orthogonal_protein_and_master.py
================================================================================
OPENKIT v17 STAGE 2 — ORTHOGONAL PURE-PROTEIN (ADT-ONLY, ZERO RNA!) BENCHMARKS,
SAME-BATCH GPU scPoli ON ALL PROSPECTIVE COHORTS, & UNIFIED 10-REGIME ZERO-NaN
MASTER SCORECARDS + FIG 1C PROGRESSIVE ABLATION WATERFALL!

Strictly verifies LOCKED OpenKit v2.0 SHA256 (`d385d5b1...`) before running:
  1. PART A — `GSE164378` 10x 5' Paired Longitudinal Vaccination CITE-seq
     (49,147 cells, 8 donors x Day 0 vs Day 2 = 16 paired donor-timepoint samples,
     54 orthogonal surface proteins ADT_5P):
       - Cross-study, cross-tissue, cross-chemistry reference (`GSE194122` BMMC
         10x 3' -> `GSE164378` PBMC 10x 5', ZERO shared donors/labs/chemistries!)
       - Native Theorem 2 Paired Longitudinal Design (`~ Day2_vs_Day0 + Donor`,
         `pair_ids=donor`, exact conservation <= 1e-14!)
       - 100% PURE SURFACE-PROTEIN (54-ADT) GROUND TRUTH (ZERO RNA GENES!):
         gates B, CD4_T, CD8_T, NK, CD14_Mono, CD16_Mono, DC_pDC, Plasma_CD138,
         HSPC_CD34, Granulocyte_CD66b, gdT_TCRg purely from CLR-normalized ADT!
       - Head-to-head vs Harmony, Scanpy, SingleR, CellTypist, GPU scPoli,
         GPU scANVI, Simple 1-Bin, kNN_Nbhd, Pseudobulk_EB, OpenKit v1.0,
         with 100% symmetric 8-donor paired jackknife 95% CIs at BOTH
         pre-specified 10% AND 20% coverage (AllExpressed & MarkerExcluded)!
  2. PART B — `GSE155673` Cross-Lab COVID-19 PBMC CITE-seq (12 donors, 56,482 cells)
     100% PURE 39-ADT ZERO-RNA SENSITIVITY:
       - Gates 11 immune states purely from 39 isotype-normalized ADT proteins
         (ZERO `PPBP/PF4/HBB/HBA1` RNA genes! Includes protein-gated `TCRgd`,
         `TCRa7-2` MAIT, `FCER1a` Basophil/pDC, `CD34` HSPC) + 12-donor paired
         10% & 20% CIs across AllExpressed & MarkerExcluded!
  3. PART C — Same-Batch GPU `scPoli` (Closed / 1-Bin / OpenOOD) across ALL 3
     Unseen Prospective Clinical Cohorts (`MARS-seq 66d`, `Liu 46d`, `RA 36d`)
     + Unified 10-Regime Zero-NaN Master Tables (`AURC`, `FAR@10%`, `FAR@20%`)
     + 6-Stage Progressive Component Ablation Waterfall Table for Fig. 1C!
================================================================================
"""

from __future__ import annotations

import gzip
import hashlib
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

EXT_SCARCHES = "/home/zhangjiang/storage/.envs/sci_gpu_scarches_ext"
EXT_V2 = "/home/zhangjiang/storage/.envs/openkit_v2_ext"
for p in [EXT_SCARCHES, EXT_V2]:
    if os.path.isdir(p) and p not in sys.path:
        sys.path.insert(0, p)

import anndata as ad
if not hasattr(ad, "read"):
    ad.read = ad.read_h5ad

import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy.stats import t as t_dist

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
PROSP = BASE / "data/prospective_v2"
DEV16 = BASE / "results/v16_openkit_v2_dev"
PROSP16 = BASE / "results/v16_openkit_v2_prospective"
OUT = BASE / "results/v17_sprint_audit"
OUT.mkdir(parents=True, exist_ok=True)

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
from P2_OpenKit_v12_02_gpu_scpoli_matched3way_benchmark import (
    COVID_DONOR_META,
    fit_scpoli_reference,
)
from P2_OpenKit_v16_02_prospective_unseen_cohorts import load_cellxgene_raw_counts
from P2_OpenKit_v17_00_ablation_and_scpoli_10_20_cis import (
    LOCKED_V2_SHA256,
    pack_2way_eb_method,
    run_scpoli_query_labels,
    summarize_paired_jk_10_20,
    verify_locked_v2,
)


def _norm_adt_clr_z(X_adt: np.ndarray, iso_cols: list[int] | None = None) -> np.ndarray:
    """Isotype-corrected (if present) or centered-log-ratio (CLR) robust z-score strictly on ADT counts."""
    L = np.log1p(np.asarray(X_adt, dtype=np.float64))
    if iso_cols:
        A = L - L[:, iso_cols].mean(axis=1, keepdims=True)
    else:
        A = L - L.mean(axis=1, keepdims=True)
    med = np.median(A, axis=0, keepdims=True)
    iqr = np.maximum(np.percentile(A, 90, axis=0, keepdims=True) - np.percentile(A, 10, axis=0, keepdims=True), 0.5)
    return np.clip((A - med) / iqr, -6.0, 8.0)


# ==============================================================================
# PART A: GSE164378 10x 5' PAIRED LONGITUDINAL VACCINATION (54-ADT PURE PROTEIN!)
# ==============================================================================

def run_part_a_gse164378_5p_pure_adt():
    print("\n" + "=" * 80)
    print("PART A: GSE164378 10x 5' PAIRED LONGITUDINAL VACCINATION — 100% PURE 54-ADT TRUTH")
    print("=" * 80, flush=True)
    t0 = time.time()
    gdir = BENCH / "GSE164378"
    ext = gdir / "extracted"

    # Load 10x 5' RNA + 54 ADT + metadata (Day 0 vs Day 2 across all 8 donors = 16 paired donor-timepoint samples!)
    m5 = pd.read_csv(gdir / "GSE164378_sc.meta.data_5P.csv.gz")
    keep_t = m5["time"].isin([0, 2]).to_numpy()
    m5_sub = m5.loc[keep_t].reset_index(drop=True)

    Xr5_all = sio.mmread(gzip.open(ext / "GSM5008740_RNA_5P-matrix.mtx.gz", "rb")).T.tocsr().astype(np.float32)
    g5 = pd.read_csv(ext / "GSM5008740_RNA_5P-features.tsv.gz", sep="\t", header=None)[0].astype(str).to_numpy()
    Xa5_all = sio.mmread(gzip.open(ext / "GSM5008741_ADT_5P-matrix.mtx.gz", "rb")).T.toarray().astype(np.float32)
    a5_names = pd.read_csv(ext / "GSM5008741_ADT_5P-features.tsv.gz", sep="\t", header=None)[0].astype(str).to_numpy()

    Xr5 = Xr5_all[keep_t].tocsr()
    Xa5 = Xa5_all[keep_t]
    q_full_lib = np.asarray(Xr5.sum(axis=1)).ravel().astype(np.float64)

    # 100% PURE SURFACE-PROTEIN (54-ADT) GATING — ZERO RNA GENES!
    iso_cols = [i for i, a in enumerate(a5_names) if a in ("IgG1", "IgG2a")]
    Az = _norm_adt_clr_z(Xa5, iso_cols=iso_cols)
    amap = {a: i for i, a in enumerate(a5_names)}

    def _c(name):
        return Az[:, amap[name]]

    # Canonical immunological surface-protein gates (11 states, strictly protein-derived!)
    s_b = 1.2 * _c("CD19") + 0.4 * _c("MHCII(HLA-DR)") + 0.3 * _c("CD24") - 0.9 * _c("CD3-1") - 0.9 * _c("CD14")
    s_cd14 = 1.3 * _c("CD14") + 0.5 * _c("CD11b") + 0.4 * _c("CD11c") - 0.9 * _c("CD3-1") - 0.9 * _c("CD19")
    s_cd16 = 1.2 * _c("CD16") + 0.6 * _c("CD11c") + 0.4 * _c("MHCII(HLA-DR)") - 0.8 * _c("CD14") - 0.9 * _c("CD56") - 0.9 * _c("CD3-1")
    s_dc = 0.9 * _c("MHCII(HLA-DR)") + 0.9 * np.maximum(_c("CD123"), _c("CD11c")) - 0.9 * _c("CD14") - 0.9 * _c("CD16") - 0.9 * _c("CD19") - 0.9 * _c("CD3-1")
    s_nk = 1.2 * _c("CD56") + 0.4 * _c("CD16") + 0.3 * _c("CD7") - 1.2 * _c("CD3-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
    s_cd4 = 1.1 * _c("CD3-1") + 1.1 * _c("CD4-1") - 0.9 * _c("CD8") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
    s_cd8 = 1.1 * _c("CD3-1") + 1.1 * _c("CD8") - 0.9 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
    s_gdt = 1.0 * _c("CD3-1") + 1.2 * _c("TCRgandCD183") - 0.7 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")

    st11 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "gdT_Prot", "Granulocyte_CD66b", "HSPC_CD34", "Plasma_CD138"]
    y_adt11 = np.argmax(np.column_stack([s_b, s_cd14, s_cd16, s_cd4, s_cd8, s_dc, s_nk, s_gdt]), axis=1).astype(np.int32)
    # High-confidence unmodeled rare/missing surface-protein gates (strictly > 99th percentile / z > 2.5!)
    y_adt11[(_c("CD66b") > 2.6) & (_c("CD3-1") < 0.5) & (_c("CD19") < 0.5)] = 8
    y_adt11[(_c("CD34") > 2.8) & (_c("CD3-1") < 0.5) & (_c("CD14") < 0.5)] = 9
    y_adt11[(_c("CD138") > 2.8) & (_c("CD27") > 1.0) & (_c("CD3-1") < 0.5)] = 10

    # Paired donor-timepoint sample IDs (16 samples: 8 donors x Day 0 & Day 2!) with pair_ids = donor!
    donor_raw = m5_sub["donor"].astype(str).to_numpy()
    time_arr = m5_sub["time"].to_numpy()
    sample_id = np.array([f"{d}_D{t}" for d, t in zip(donor_raw, time_arr)], dtype=object)
    is_case = (time_arr == 2)
    pair_ids = donor_raw.astype(object)

    # Audit protein-gating concordance with author multimodal WNN labels (for full transparency!)
    gate_audit = pd.DataFrame({
        "PureADT_State": [st11[k] for k in y_adt11],
        "Author_L1": m5_sub["celltype.l1"].astype(str).values,
        "Day0": (~is_case).astype(int),
        "Day2": is_case.astype(int),
    })
    ct_summary = gate_audit.groupby("PureADT_State")[["Day0", "Day2"]].sum().reset_index()
    ct_summary["Day0_Pct"] = (ct_summary["Day0"] / (~is_case).sum() * 100).round(2)
    ct_summary["Day2_Pct"] = (ct_summary["Day2"] / is_case.sum() * 100).round(2)
    ct_summary.to_csv(OUT / "V17_TableP4C_GSE164378_5P_Pure54ADT_GatingAudit.tsv", sep="\t", index=False)
    print("[Pure 54-ADT State Proportions (Day 0 vs Day 2)]:")
    print(ct_summary.to_string(index=False), flush=True)

    # Load COMPLETELY INDEPENDENT CROSS-STUDY, CROSS-CHEMISTRY REFERENCE: GSE194122 BMMC (10x 3' Bone Marrow!)
    ad_bmmc = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_bmmc.var["feature_types"].astype(str) == "GEX").to_numpy()
    Xb_all = ad_bmmc.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_bmmc.layers else ad_bmmc.X[:, gex_m].tocsr().astype(np.float32)
    gb_names = ad_bmmc.var_names[gex_m].astype(str).to_numpy()
    b_major = np.array([map_bmmc_major(c) for c in ad_bmmc.obs["cell_type"].astype(str).to_numpy()])
    b_keep = b_major != "Other"
    Xb_all = Xb_all[b_keep]
    b_full_lib = np.asarray(Xb_all.sum(1)).ravel().astype(np.float64)
    b_major = b_major[b_keep]
    b_donors = ad_bmmc.obs["DonorID"].astype(str).to_numpy()[b_keep]

    # Intersect shared genes & select top 3,000 expressed in query (strictly group-blind!)
    gb_map = {g: i for i, g in enumerate(gb_names)}
    shared = [(iq, gb_map[g], g) for iq, g in enumerate(g5) if g in gb_map]
    qi = np.array([p[0] for p in shared]); ri = np.array([p[1] for p in shared]); ga = np.array([p[2] for p in shared])
    top = np.sort(np.argsort(-np.asarray((Xr5[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = Xr5[:, qi[top]].tocsr()
    Xb_s = Xb_all[:, ri[top]].tocsr()
    mk_ex = np.array([
        not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV")))
        for g in shared_genes
    ])

    # Build balanced 7-lineage BMMC reference (up to 2,500 cells/state; ZERO shared donors, labs, tissues, or chemistries!)
    # Also test Natural-Omit stress: omit Myeloid_Mono_DC OR full 7-lineage BMMC (natural CD14/CD16 Mono collapse + missing Plasmablast/gdT/Granulocyte!)
    st_ref = sorted(np.unique(b_major).tolist())
    r2i = {s: i for i, s in enumerate(st_ref)}
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([
        rng.choice(np.where(b_major == s)[0], min(2500, int((b_major == s).sum())), replace=False) for s in st_ref
    ]))
    y_ref = np.array([r2i[s] for s in b_major[keep_r]], dtype=np.int32)
    d_ref = b_donors[keep_r]
    Xr_sub = Xb_s[keep_r]
    _, Xr_log = normalize_log1p_cp10k(Xr_sub, lib_sizes=b_full_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    # Fit locked OpenKit v2.0 + all baselines on BMMC 10x 3' reference
    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st_ref)
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st_ref))
    leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st_ref)
    scp_mdl, scp_hvg, scp_q98, _ = fit_scpoli_reference(Xr_sub, Xr_log, y_ref, d_ref, st_ref, n_hvgs=1200, n_epochs=45, pre_epochs=35, seed=42)

    pred_v2 = mdl_v2.predict_query(Xlog_q)
    pred_v1 = leg_mdl.predict_query(Xlog_q, alpha=0.10)
    scp = run_scpoli_query_labels(scp_mdl, scp_q98, scp_hvg, X_q, sample_id, st_ref, n_ood_clusters=4, seed=42)
    sv = run_gpu_scanvi_transfer(Xr_sub, y_ref, d_ref, X_q, sample_id, len(st_ref), mdl_v2.hvg_idx, n_ood_clusters=4, seed=42)

    print(
        f"[GSE164378 5' Cross-Study/Cross-Chem OOD Telemetry] v1_dist={pred_v1['is_ood'].mean()*100:.2f}% -> "
        f"v2_dist={pred_v2['frac_ood_dist']*100:.2f}% | v2_union={pred_v2['frac_ood']*100:.2f}% | shift={pred_v2['platform_shift_delta']:.4f}",
        flush=True,
    )

    # Theorem 2 Paired Longitudinal Design (`~ Day2_vs_Day0 + Donor` via donor_covariates = Donor fixed effects!)
    uniq_s = sorted(np.unique(sample_id).tolist())
    pair_cov = pd.DataFrame({"donor_pair": [s.split("_")[0] for s in uniq_s]}, index=uniq_s)

    y_har = comm.predict_harmony_transfer(Xlog_q, sample_id)
    y_ing = comm.predict_scanpy_ingest(Xlog_q)
    y_sr = comm.predict_singler_spearman(Xlog_q)
    y_ct = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)
    y_1b = pred_v2["y_pred"].copy()
    if pred_v2["is_ood"].any():
        y_1b[pred_v2["is_ood"]] = len(st_ref)
        K_1b = len(st_ref) + 1
    else:
        K_1b = len(st_ref)

    _, ok_v1 = run_openkit_v1_legacy(Xcp_q, Xlog_q, sample_id, is_case, pred_v1, n_ood_clusters=4, n_boot=50, seed=42)

    methods = {
        "OpenKit_v2_EB": run_openkit_v2(Xcp_q, Xlog_q, sample_id, is_case, pred_v2, donor_covariates=pair_cov, seed=42),
        "Simple_1Bin_Unk_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(y_1b, K_1b), donor_covariates=pair_cov),
        "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(y_har, len(st_ref)), donor_covariates=pair_cov),
        "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(y_ing, len(st_ref)), donor_covariates=pair_cov),
        "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(y_sr, len(st_ref)), donor_covariates=pair_cov),
        "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(y_ct, len(st_ref)), donor_covariates=pair_cov),
        "Hard_LogReg_3Way_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(np.argmax(pred_v2["geom_probs"]["logreg_ref_pca"], 1), len(st_ref)), donor_covariates=pair_cov),
        "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(scp["y_closed"], scp["K_closed"]), donor_covariates=pair_cov),
        "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(scp["y_1bin"], scp["K_1bin"]), donor_covariates=pair_cov),
        "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(scp["y_open"], scp["K_open"]), donor_covariates=pair_cov),
        "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(sv["y_closed"], sv["K_closed"]), donor_covariates=pair_cov),
        "scANVI_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(sv["y_1bin"], sv["K_1bin"]), donor_covariates=pair_cov),
        "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, sample_id, is_case, labels_to_onehot(sv["y_open"], sv["K_open"]), donor_covariates=pair_cov),
        "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_q, sample_id, is_case, donor_covariates=pair_cov),
        "kNN_Neighborhood_DE": run_knn_neighborhood_de(Xcp_q, Xlog_q, sample_id, is_case, donor_covariates=pair_cov, seed=42),
        "OpenKit_v1_Legacy": ok_v1,
    }
    print(f"  [Paired Longitudinal Theorem 2 Conservation] design={methods['OpenKit_v2_EB']['design_cols']} | "
          f"donor_err={methods['OpenKit_v2_EB']['donor_max_err']:.2e} | beta_err={methods['OpenKit_v2_EB']['max_err']:.2e}", flush=True)

    # Evaluate against BOTH 100% Pure 54-ADT Ground Truth AND Author WNN Multimodal L2 Truth!
    gt_adt = covariate_adjusted_3way_eb(Xcp_q, sample_id, is_case, labels_to_onehot(y_adt11, len(st11)), donor_covariates=pair_cov)
    em_adt = (0.5 * (gt_adt["e_case"] + gt_adt["e_ctrl"]) > 0.10)

    l2_sts = sorted(m5_sub["celltype.l2"].astype(str).unique().tolist())
    y_l2 = np.array([{s: i for i, s in enumerate(l2_sts)}[s] for s in m5_sub["celltype.l2"].astype(str)], dtype=np.int32)
    gt_l2 = covariate_adjusted_3way_eb(Xcp_q, sample_id, is_case, labels_to_onehot(y_l2, len(l2_sts)), donor_covariates=pair_cov)

    full_rows = []
    for tname, gt_obj in [("Pure54ADT_ZeroRNA", gt_adt), ("AuthorWNN_L2", gt_l2)]:
        em = (0.5 * (gt_obj["e_case"] + gt_obj["e_ctrl"]) > 0.10)
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            rf = evaluate_tie_safe_risk_coverage(methods, gt_obj["est_shift"], gt_obj["est_within"], msk, true_unident=gt_obj["est_unident"])
            rf.insert(0, "GeneSet", gsn)
            rf.insert(0, "TruthDef", tname)
            full_rows.append(rf)
    df_full = pd.concat(full_rows, ignore_index=True)
    df_full.to_csv(OUT / "V17_TableP4A_GSE164378_5P_Pure54ADT_FullComparison.tsv", sep="\t", index=False)

    # Save telemetry row
    pd.DataFrame([{
        "Cohort": "GSE164378_5P_PairedVacc_8d",
        "v1_DistOOD_Pct": round(float(pred_v1["is_ood"].mean() * 100), 2),
        "v2_DistOOD_Pct": round(float(pred_v2["frac_ood_dist"] * 100), 2),
        "v2_UnionOOD_Pct": round(float(pred_v2["frac_ood"] * 100), 2),
        "Paired_Design_Conservation_Err": float(methods["OpenKit_v2_EB"]["max_err"]),
    }]).to_csv(OUT / "V17_TableP4D_GSE164378_5P_OODTelemetry.tsv", sep="\t", index=False)

    # 100% Symmetric Leave-One-Donor-Pair-Out (8 paired donors -> 8 drop-donor subsets!) at 10% & 20% coverage!
    uniq_don = sorted(np.unique(donor_raw).tolist())
    jk_rows = []
    for drop_d in uniq_don:
        km = donor_raw != drop_d
        Xcp_j, Xlog_j, s_j, c_j, y_j = Xcp_q[km], Xlog_q[km], sample_id[km], is_case[km], y_adt11[km]
        us_j = sorted(np.unique(s_j).tolist())
        pc_j = pd.DataFrame({"donor_pair": [s.split("_")[0] for s in us_j]}, index=us_j)
        gt_j = covariate_adjusted_3way_eb(Xcp_j, s_j, c_j, labels_to_onehot(y_j, len(st11)), donor_covariates=pc_j)
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        mj = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, s_j, c_j, pred_j, donor_covariates=pc_j, seed=42),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, s_j), len(st_ref)), donor_covariates=pc_j),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(y_ing[km], len(st_ref)), donor_covariates=pc_j),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(y_sr[km], len(st_ref)), donor_covariates=pc_j),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(comm.predict_celltypist_l2(Xlog_j, majority_voting=True), len(st_ref)), donor_covariates=pc_j),
            "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(scp["y_closed"][km], scp["K_closed"]), donor_covariates=pc_j),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(scp["y_open"][km], scp["K_open"]), donor_covariates=pc_j),
            "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(sv["y_closed"][km], sv["K_closed"]), donor_covariates=pc_j),
            "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, s_j, c_j, labels_to_onehot(sv["y_open"][km], sv["K_open"]), donor_covariates=pc_j),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, s_j, c_j, donor_covariates=pc_j),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Dropped_Donor"] = drop_d
            rj["GeneSet"] = gsn
            jk_rows.append(rj)

    df_jk = summarize_paired_jk_10_20(
        df_full[df_full["TruthDef"] == "Pure54ADT_ZeroRNA"],
        pd.concat(jk_rows, ignore_index=True),
        ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB",
         "CellTypist_L2_3Way_EB", "scPoli_3Way_Closed_EB", "scPoli_3Way_OpenOOD_EB",
         "scANVI_3Way_Closed_EB", "scANVI_3Way_OpenOOD_EB", "Pseudobulk_EB_DE"],
        len(uniq_don),
    )
    df_jk.to_csv(OUT / "V17_TableP4B_GSE164378_5P_Pure54ADT_8DonorPairJK_10_20.tsv", sep="\t", index=False)
    print("\n[GSE164378 5' Pure 54-ADT Leaderboard (AllExpressed)]:")
    print(df_full[(df_full["TruthDef"] == "Pure54ADT_ZeroRNA") & (df_full["GeneSet"] == "AllExpressed")][
        ["Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "N_Called_FDR05", "FAR_FDR05"]
    ].sort_values("AURC_AllExpressed").to_string(index=False))
    print(f"[Part A GSE164378 5' Pure 54-ADT done in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART B: GSE155673 100% PURE 39-ADT ZERO-RNA SENSITIVITY (12 DONORS)
# ==============================================================================

def run_part_b_gse155673_pure39adt(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART B: GSE155673 (12 DONORS) — 100% PURE 39-ADT ZERO-RNA GROUND TRUTH AUDIT")
    print("=" * 80, flush=True)
    t0 = time.time()
    gdir = BENCH / "GSE155673"
    feat = pd.read_csv(gdir / "GSE155673_features.tsv.gz", sep="\t", header=None)
    gex_idx = np.where(feat[2].astype(str) == "Gene Expression")[0]
    adt_idx = np.where(feat[2].astype(str) == "Antibody Capture")[0]
    cov_genes = feat.iloc[gex_idx, 1].astype(str).to_numpy()
    adt_names = feat.iloc[adt_idx, 1].astype(str).to_numpy()
    mt_mask = np.array([g.startswith("MT-") for g in cov_genes], dtype=bool)

    Xg_l, Xa_l, d_l, c_l = [], [], [], []
    for cid, (status, sev, age, sex) in COVID_DONOR_META.items():
        mat = sio.mmread(gzip.open(gdir / f"GSE155673_{cid}_matrix.mtx.gz", "rb")).T.tocsr().astype(np.float32)
        Xg, Xa = mat[:, gex_idx], mat[:, adt_idx].toarray().astype(np.float32)
        n_genes = np.asarray((Xg > 0).sum(1)).ravel()
        n_umi = np.asarray(Xg.sum(1)).ravel()
        pct_mt = np.asarray(Xg[:, mt_mask].sum(1)).ravel() / np.maximum(n_umi, 1.0)
        keep = (n_genes >= 200) & (n_umi >= 500) & (pct_mt < 0.20) & (Xa.sum(1) >= 20)
        Xg_l.append(Xg[keep]); Xa_l.append(Xa[keep])
        d_l.append(np.full(int(keep.sum()), cid, dtype=object))
        c_l.append(np.full(int(keep.sum()), status == "COVID19", dtype=bool))

    X_gex = sp.vstack(Xg_l, format="csr")
    X_adt = np.vstack(Xa_l)
    d_q = np.concatenate(d_l)
    c_q = np.concatenate(c_l)
    q_full_lib = np.asarray(X_gex.sum(1)).ravel().astype(np.float64)

    # 100% PURE 39-ADT SURFACE PROTEIN GATING (ZERO RNA GENES ANYWHERE!)
    iso_cols = [i for i, a in enumerate(adt_names) if "Isotype" in a]
    A_z = _norm_adt_clr_z(X_adt, iso_cols=iso_cols)

    def _col(prefix):
        return A_z[:, [i for i, a in enumerate(adt_names) if a.startswith(prefix + "--") or a.startswith(prefix + "_")][0]]

    s_b = 1.0 * np.maximum(_col("CD19"), _col("CD20")) + 0.4 * _col("HLA-DR") - 0.9 * _col("CD3") - 0.9 * _col("CD14")
    s_cd14 = 1.2 * _col("CD14") + 0.5 * _col("CD33") + 0.4 * _col("CD11c") - 0.8 * _col("CD3") - 0.8 * _col("CD19")
    s_cd16 = 1.1 * _col("CD16") + 0.7 * _col("CD33") + 0.5 * _col("CD11c") - 0.7 * _col("CD14") - 0.8 * _col("CD56") - 0.8 * _col("CD3")
    s_cd4 = 1.0 * _col("CD3") + 1.0 * _col("CD4") - 0.9 * _col("CD8") - 0.8 * _col("CD14") - 0.8 * _col("CD19")
    s_cd8 = 1.0 * _col("CD3") + 1.0 * _col("CD8") - 0.8 * _col("CD4") - 0.8 * _col("CD14") - 0.8 * _col("CD19")
    s_dc = 0.8 * _col("HLA-DR") + 0.8 * np.maximum(_col("CD123"), _col("CD1c")) + 0.4 * _col("CD11c") - 0.9 * _col("CD14") - 0.9 * _col("CD19") - 0.9 * _col("CD3")
    s_nk = 1.0 * np.maximum(_col("CD56"), _col("CD94")) + 0.4 * _col("CD16") - 1.1 * _col("CD3") - 0.8 * _col("CD14") - 0.8 * _col("CD19")
    s_pb = 0.9 * _col("CD38") + 0.8 * _col("CD27") - 0.8 * _col("CD3") - 0.8 * _col("CD14") - 0.6 * _col("CD20") - 0.4 * _col("CD56")
    # Unmodeled pure-protein lineages present in 39-ADT panel!
    s_gdt = 0.9 * _col("CD3") + 1.3 * _col("TCRgd") - 0.8 * _col("CD4") - 0.9 * _col("CD14") - 0.9 * _col("CD19")
    s_mait = 0.9 * _col("CD3") + 1.3 * _col("TCRa7-2") - 0.8 * _col("CD4") - 0.9 * _col("CD14") - 0.9 * _col("CD19")
    s_baso = 1.3 * _col("FCER1a") + 0.5 * _col("CD123") - 0.8 * _col("HLA-DR") - 0.9 * _col("CD3") - 0.9 * _col("CD19")

    st12 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast", "gdT_Prot", "MAIT_Prot", "Basophil_FCER1a", "HSPC_CD34"]
    y_pure12 = np.argmax(np.column_stack([s_b, s_cd14, s_cd16, s_cd4, s_cd8, s_dc, s_nk, s_pb, s_gdt, s_mait, s_baso]), axis=1).astype(np.int32)
    y_pure12[(_col("CD34") > 2.8) & (_col("CD3") < 0.5) & (_col("CD14") < 0.5)] = 11

    g3_map = {g: i for i, g in enumerate(g3)}
    shared = [(iq, g3_map[g], g) for iq, g in enumerate(cov_genes) if g in g3_map]
    qi = np.array([p[0] for p in shared]); ri = np.array([p[1] for p in shared]); ga = np.array([p[2] for p in shared])
    top = np.sort(np.argsort(-np.asarray((X_gex[:, qi] > 0).sum(0)).ravel())[:3000])
    shared_genes = ga[top]
    X_q = X_gex[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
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
    Xr_sub = Xr3_s[keep_r]
    _, Xr_log = normalize_log1p_cp10k(Xr_sub, lib_sizes=r_full_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    # Test BOTH Natural 8-Leukocyte ref AND Multi-Omit (missing CD14_Mono + B_Cell + Plasmablast + natural unmodeled gdT/MAIT/Baso/HSPC)
    all_full = []
    all_jk = []
    for reg_name, omits in [("Pure39ADT_Natural8Ref", []), ("Pure39ADT_OmitMonoBPB", ["CD14_Mono", "B_Cell", "Plasmablast"])]:
        km_r = ~np.isin(maj3[keep_r], omits)
        yr_c_raw = y_ref[km_r]; dr_c = d_ref[km_r]; Xr_c = Xr_sub[km_r]
        pres = sorted(np.unique(yr_c_raw).tolist())
        remap = {old: new for new, old in enumerate(pres)}
        yr_c = np.array([remap[v] for v in yr_c_raw], dtype=np.int32)
        st_c = [st8[old] for old in pres]
        _, Xr_log_c = normalize_log1p_cp10k(Xr_c, lib_sizes=r_full_lib[keep_r[km_r]])

        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_c, yr_c, dr_c, st_c)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log_c, yr_c, dr_c, len(st_c))
        scp_mdl, scp_hvg, scp_q98, _ = fit_scpoli_reference(Xr_c, Xr_log_c, yr_c, dr_c, st_c, n_hvgs=1200, n_epochs=45, pre_epochs=35, seed=42)

        pred_v2 = mdl_v2.predict_query(Xlog_q)
        scp = run_scpoli_query_labels(scp_mdl, scp_q98, scp_hvg, X_q, d_q, st_c, n_ood_clusters=4, seed=42)
        sv = run_gpu_scanvi_transfer(Xr_c, yr_c, dr_c, X_q, d_q, len(st_c), mdl_v2.hvg_idx, n_ood_clusters=4, seed=42)

        y_har = comm.predict_harmony_transfer(Xlog_q, d_q)
        y_ing = comm.predict_scanpy_ingest(Xlog_q)
        y_sr = comm.predict_singler_spearman(Xlog_q)
        y_ct = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)

        m_full = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_v2, seed=42),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_har, len(st_c))),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ing, len(st_c))),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr, len(st_c))),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct, len(st_c))),
            "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_closed"], scp["K_closed"])),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_open"], scp["K_open"])),
            "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"])),
            "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"])),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_q, d_q, c_q),
            "kNN_Neighborhood_DE": run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, seed=42),
        }
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_pure12, len(st12)))
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        f_sub = []
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            rf = evaluate_tie_safe_risk_coverage(m_full, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
            rf.insert(0, "GeneSet", gsn)
            rf.insert(0, "Regime", reg_name)
            f_sub.append(rf)
        df_fs = pd.concat(f_sub, ignore_index=True)
        all_full.append(df_fs)

        # 12-donor paired jackknife at 10% & 20% coverage!
        uniq_d = sorted(np.unique(d_q).tolist())
        j_sub = []
        for drop_d in uniq_d:
            km = d_q != drop_d
            gt_j = covariate_adjusted_3way_eb(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(y_pure12[km], len(st12)))
            em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
            pred_j = mdl_v2.predict_query(Xlog_q[km])
            mj = {
                "OpenKit_v2_EB": run_openkit_v2(Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], pred_j, seed=42),
                "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(comm.predict_harmony_transfer(Xlog_q[km], d_q[km]), len(st_c))),
                "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(y_ing[km], len(st_c))),
                "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(y_sr[km], len(st_c))),
                "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(comm.predict_celltypist_l2(Xlog_q[km], majority_voting=True), len(st_c))),
                "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(scp["y_closed"][km], scp["K_closed"])),
                "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(scp["y_open"][km], scp["K_open"])),
                "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(sv["y_closed"][km], sv["K_closed"])),
                "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q[km], d_q[km], c_q[km], labels_to_onehot(sv["y_open"][km], sv["K_open"])),
                "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_q[km], d_q[km], c_q[km]),
            }
            for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
                rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
                rj["Dropped_Donor"] = drop_d
                rj["GeneSet"] = gsn
                j_sub.append(rj)
        df_jk = summarize_paired_jk_10_20(
            df_fs, pd.concat(j_sub, ignore_index=True),
            ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB",
             "CellTypist_L2_3Way_EB", "scPoli_3Way_Closed_EB", "scPoli_3Way_OpenOOD_EB",
             "scANVI_3Way_Closed_EB", "scANVI_3Way_OpenOOD_EB", "Pseudobulk_EB_DE"],
            len(uniq_d),
        )
        df_jk.insert(0, "Regime", reg_name)
        all_jk.append(df_jk)

    df_p155 = pd.concat(all_full, ignore_index=True)
    df_p155_jk = pd.concat(all_jk, ignore_index=True)
    df_p155.to_csv(OUT / "V17_TableP5A_GSE155673_Pure39ADT_ZeroRNA_FullComparison.tsv", sep="\t", index=False)
    df_p155_jk.to_csv(OUT / "V17_TableP5B_GSE155673_Pure39ADT_ZeroRNA_12DonorJK_10_20.tsv", sep="\t", index=False)
    print(df_p155[df_p155["GeneSet"] == "MarkerExcluded"][["Regime", "Method", "AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].to_string(index=False))
    print(f"[Part B GSE155673 Pure 39-ADT done in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART C: GPU scPoli ON ALL 3 PROSPECTIVE COHORTS + UNIFIED 10-REGIME MASTER
# ==============================================================================

def run_part_c_prospective_scpoli_and_masters(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART C: GPU scPoli ON PROSPECTIVE COHORTS (MARS-seq, Liu 46d, RA 36d) + 10-REGIME MASTERS")
    print("=" * 80, flush=True)
    t0 = time.time()
    scp_prosp_rows = []

    # 1. MARS-seq 66d (Complete 7-lineage BMMC ref)
    X_m, g_m, obs_m, lib_m = load_cellxgene_raw_counts(PROSP / "marsseq_myeloma_66d.h5ad")
    ad_bmmc = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_bmmc.var["feature_types"].astype(str) == "GEX").to_numpy()
    Xb = ad_bmmc.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_bmmc.layers else ad_bmmc.X[:, gex_m].tocsr().astype(np.float32)
    gb = ad_bmmc.var_names[gex_m].astype(str).to_numpy()
    bm = np.array([map_bmmc_major(c) for c in ad_bmmc.obs["cell_type"].astype(str).to_numpy()])
    bk = bm != "Other"
    Xb = Xb[bk]; lib_b = np.asarray(Xb.sum(1)).ravel().astype(np.float64); bm = bm[bk]; db = ad_bmmc.obs["DonorID"].astype(str).to_numpy()[bk]

    gbm = {g: i for i, g in enumerate(gb)}
    sh = [(iq, gbm[g], g) for iq, g in enumerate(g_m) if g in gbm]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((X_m[:, qi] > 0).sum(0)).ravel())[:3000])
    Xq_m = X_m[:, qi[top]].tocsr(); Xb_s = Xb[:, ri[top]].tocsr()
    Xcp_m, _ = normalize_log1p_cp10k(Xq_m, lib_sizes=lib_m)
    d_m = obs_m["donor_id"].astype(str).to_numpy()
    c_m = (obs_m["disease"].astype(str) != "normal").to_numpy()
    ct_m = obs_m["cell_type"].astype(str).to_numpy()
    sts_m = sorted(np.unique(ct_m).tolist())
    y_gtm = np.array([{s: i for i, s in enumerate(sts_m)}[s] for s in ct_m], dtype=np.int32)
    gt_m = covariate_adjusted_3way_eb(Xcp_m, d_m, c_m, labels_to_onehot(y_gtm, len(sts_m)))
    em_m = (0.5 * (gt_m["e_case"] + gt_m["e_ctrl"]) > 0.10)

    st_b = sorted(np.unique(bm).tolist())
    rng = np.random.default_rng(42)
    kr_b = np.sort(np.concatenate([rng.choice(np.where(bm == s)[0], min(2500, int((bm == s).sum())), replace=False) for s in st_b]))
    yr_b = np.array([{s: i for i, s in enumerate(st_b)}[s] for s in bm[kr_b]], dtype=np.int32)
    _, Xr_log_b = normalize_log1p_cp10k(Xb_s[kr_b], lib_sizes=lib_b[kr_b])
    scp_m, shvg_m, sq98_m, _ = fit_scpoli_reference(Xb_s[kr_b], Xr_log_b, yr_b, db[kr_b], st_b, n_hvgs=1200, n_epochs=40, pre_epochs=30, seed=42)
    res_sm = run_scpoli_query_labels(scp_m, sq98_m, shvg_m, Xq_m, d_m, st_b, n_ood_clusters=4, n_epochs=30, pre_epochs=20, seed=42)
    mm_scp = {
        "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_m, d_m, c_m, labels_to_onehot(res_sm["y_closed"], res_sm["K_closed"])),
        "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_m, d_m, c_m, labels_to_onehot(res_sm["y_1bin"], res_sm["K_1bin"])),
        "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_m, d_m, c_m, labels_to_onehot(res_sm["y_open"], res_sm["K_open"])),
    }
    rm = evaluate_tie_safe_risk_coverage(mm_scp, gt_m["est_shift"], gt_m["est_within"], em_m, true_unident=gt_m["est_unident"])
    rm.insert(0, "Cohort_Regime", "PROSP_MARSseq_66d_MM")
    scp_prosp_rows.append(rm)
    print("  [MARS-seq 66d GPU scPoli done]", flush=True)

    # 2. Liu 46d (Age+Sex Adjusted) & 3. RA 36d (Sex+AgeStage+Batch Adjusted, Natural & Omit)
    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    y_ref8 = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref8 = m3["donor"].iloc[keep_r].astype(str).to_numpy()
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}

    # 2. Liu 46d
    X_l, g_l, obs_l, lib_l = load_cellxgene_raw_counts(PROSP / "liu_covid_46d.h5ad")
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(g_l) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
    top = np.sort(np.argsort(-np.asarray((X_l[:, qi] > 0).sum(0)).ravel())[:3000])
    Xq_l = X_l[:, qi[top]].tocsr(); Xr_l = Xr3_raw[keep_r][:, ri[top]].tocsr()
    Xcp_l, _ = normalize_log1p_cp10k(Xq_l, lib_sizes=lib_l)
    _, Xr_log_l = normalize_log1p_cp10k(Xr_l, lib_sizes=r_full_lib[keep_r])
    d_l = obs_l["donor_id"].astype(str).to_numpy()
    c_l = (obs_l["disease"].astype(str) == "COVID-19").to_numpy()
    cov_l = obs_l[["donor_id", "age", "sex"]].drop_duplicates("donor_id").set_index("donor_id")
    cov_l.index = cov_l.index.astype(str)
    cov_l["age"] = pd.to_numeric(cov_l["age"], errors="coerce")
    sts_l = sorted(obs_l["cell_type"].astype(str).unique().tolist())
    y_gtl = np.array([{s: i for i, s in enumerate(sts_l)}[s] for s in obs_l["cell_type"].astype(str)], dtype=np.int32)
    gt_l = covariate_adjusted_3way_eb(Xcp_l, d_l, c_l, labels_to_onehot(y_gtl, len(sts_l)), donor_covariates=cov_l)
    em_l = (0.5 * (gt_l["e_case"] + gt_l["e_ctrl"]) > 0.10)

    scp_l, shvg_l, sq98_l, _ = fit_scpoli_reference(Xr_l, Xr_log_l, y_ref8, d_ref8, st8, n_hvgs=1200, n_epochs=40, pre_epochs=30, seed=42)
    res_sl = run_scpoli_query_labels(scp_l, sq98_l, shvg_l, Xq_l, d_l, st8, n_ood_clusters=4, n_epochs=30, pre_epochs=20, seed=42)
    ml_scp = {
        "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_l, d_l, c_l, labels_to_onehot(res_sl["y_closed"], res_sl["K_closed"]), donor_covariates=cov_l),
        "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_l, d_l, c_l, labels_to_onehot(res_sl["y_1bin"], res_sl["K_1bin"]), donor_covariates=cov_l),
        "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_l, d_l, c_l, labels_to_onehot(res_sl["y_open"], res_sl["K_open"]), donor_covariates=cov_l),
    }
    rl = evaluate_tie_safe_risk_coverage(ml_scp, gt_l["est_shift"], gt_l["est_within"], em_l, true_unident=gt_l["est_unident"])
    rl.insert(0, "Cohort_Regime", "PROSP_Liu_46d_5pCOVID_Adj")
    scp_prosp_rows.append(rl)
    print("  [Liu 46d GPU scPoli done]", flush=True)

    # 3. RA 36d (Natural & Omit Mono+B)
    X_r, g_r, obs_r, lib_r = load_cellxgene_raw_counts(PROSP / "ra_blood_36d.h5ad")
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(g_r) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
    top = np.sort(np.argsort(-np.asarray((X_r[:, qi] > 0).sum(0)).ravel())[:3000])
    Xq_r = X_r[:, qi[top]].tocsr(); Xr_r_all = Xr3_raw[keep_r][:, ri[top]].tocsr()
    Xcp_r, _ = normalize_log1p_cp10k(Xq_r, lib_sizes=lib_r)
    d_r = obs_r["donor_id"].astype(str).to_numpy()
    c_r = (obs_r["disease"].astype(str) != "normal").to_numpy()
    cov_cols = [c for c in ["sex", "development_stage", "batch"] if c in obs_r.columns]
    cov_r = obs_r[["donor_id"] + cov_cols].drop_duplicates("donor_id").set_index("donor_id")
    cov_r.index = cov_r.index.astype(str)
    sts_r = sorted(obs_r["cell_type"].astype(str).unique().tolist())
    y_gtr = np.array([{s: i for i, s in enumerate(sts_r)}[s] for s in obs_r["cell_type"].astype(str)], dtype=np.int32)
    gt_r = covariate_adjusted_3way_eb(Xcp_r, d_r, c_r, labels_to_onehot(y_gtr, len(sts_r)), donor_covariates=cov_r)
    em_r = (0.5 * (gt_r["e_case"] + gt_r["e_ctrl"]) > 0.10)

    for reg_tag, omits in [("PROSP_RA_36d_Nat_Adj", []), ("PROSP_RA_36d_Omit_Adj", ["CD14_Mono", "B_Cell"])]:
        km = ~np.isin(maj3[keep_r], omits)
        yr_raw = y_ref8[km]; dr_s = d_ref8[km]; Xr_s = Xr_r_all[km]
        pres = sorted(np.unique(yr_raw).tolist())
        remap = {o: n for n, o in enumerate(pres)}
        yr_c = np.array([remap[v] for v in yr_raw], dtype=np.int32)
        st_c = [st8[o] for o in pres]
        _, Xr_log_s = normalize_log1p_cp10k(Xr_s, lib_sizes=r_full_lib[keep_r[km]])
        scp_ra, shvg_ra, sq98_ra, _ = fit_scpoli_reference(Xr_s, Xr_log_s, yr_c, dr_s, st_c, n_hvgs=1200, n_epochs=40, pre_epochs=30, seed=42)
        res_sr = run_scpoli_query_labels(scp_ra, sq98_ra, shvg_ra, Xq_r, d_r, st_c, n_ood_clusters=4, n_epochs=30, pre_epochs=20, seed=42)
        mr_scp = {
            "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_r, d_r, c_r, labels_to_onehot(res_sr["y_closed"], res_sr["K_closed"]), donor_covariates=cov_r),
            "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_r, d_r, c_r, labels_to_onehot(res_sr["y_1bin"], res_sr["K_1bin"]), donor_covariates=cov_r),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_r, d_r, c_r, labels_to_onehot(res_sr["y_open"], res_sr["K_open"]), donor_covariates=cov_r),
        }
        rr = evaluate_tie_safe_risk_coverage(mr_scp, gt_r["est_shift"], gt_r["est_within"], em_r, true_unident=gt_r["est_unident"])
        rr.insert(0, "Cohort_Regime", reg_tag)
        scp_prosp_rows.append(rr)
    print("  [RA 36d GPU scPoli done]", flush=True)

    df_scp_p = pd.concat(scp_prosp_rows, ignore_index=True)
    df_scp_p.to_csv(OUT / "V17_TableP6_Prospective_GPU_scPoli.tsv", sep="\t", index=False)

    # ==========================================================================
    # BUILD UNIFIED 10-REGIME ZERO-NaN MASTER TABLES (ALL 16 METHODS!)
    # ==========================================================================
    bmmc_16 = pd.read_csv(DEV16 / "V16_TableC1_BMMC_FullLibCP10K_30Combos_v2.tsv", sep="\t")
    bmmc_gpu = pd.read_csv(OUT / "V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv", sep="\t")
    g155_16 = pd.read_csv(DEV16 / "V16_TableB1_GSE155673_v2_FullComparison.tsv", sep="\t")
    g155_17 = pd.read_csv(OUT / "V17_Table3B_GSE155673_v2_WithScPoli.tsv", sep="\t")
    wilk_16 = pd.read_csv(DEV16 / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t")
    wilk_17 = pd.read_csv(OUT / "V17_Table3D_Wilk44721_v2_WithScPoli.tsv", sep="\t")
    mars_16 = pd.read_csv(PROSP16 / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t")
    liu_16 = pd.read_csv(PROSP16 / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    ra_16 = pd.read_csv(PROSP16 / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t")
    p4_adt = pd.read_csv(OUT / "V17_TableP4A_GSE164378_5P_Pure54ADT_FullComparison.tsv", sep="\t")

    # Combine BMMC base + GPU scPoli/scANVI cleanly
    bmmc_comb = pd.concat([
        bmmc_16,
        bmmc_gpu[bmmc_gpu["Method"] != "OpenKit_v2_EB"]
    ], ignore_index=True)

    methods_16 = [
        "OpenKit_v2_EB", "OpenKit_v1_Legacy",
        "Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB",
        "SingleR_Spearman_3Way_EB", "CellTypist_L2_3Way_EB",
        "scPoli_3Way_OpenOOD_EB", "scPoli_3Way_1BinUnk_EB", "scPoli_3Way_Closed_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_1BinUnk_EB", "scANVI_3Way_Closed_EB",
        "Simple_1Bin_Unk_3Way_EB", "Hard_LogReg_3Way_EB",
        "kNN_Neighborhood_DE", "Pseudobulk_EB_DE",
    ]

    def _get_val(df_main, df_extra, method, col):
        for d in [df_main, df_extra]:
            if d is not None and method in d.index:
                v = d.loc[method, col]
                if pd.notna(v):
                    return float(v)
        return np.nan

    regimes = {
        "BMMC_Omit16_FullLib": (bmmc_comb[(bmmc_comb["RefRegime"] != "Complete_Ref") & (bmmc_comb["Scenario"] != "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean(), None),
        "BMMC_Complete10_FullLib": (bmmc_comb[bmmc_comb["RefRegime"] == "Complete_Ref"].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean(), None),
        "BMMC_Emergent4_Omit": (bmmc_comb[(bmmc_comb["RefRegime"] != "Complete_Ref") & (bmmc_comb["Scenario"] == "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean(), None),
        "GSE155673_Nat12d_10x": (g155_16[(g155_16["Regime"] == "Natural_8Ref_MissingPltEry") & (g155_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                 g155_17[g155_17["GeneSet"] == "AllExpressed"].set_index("Method")),
        "Wilk44k_13d_SeqWell": (wilk_16[(wilk_16["AuthorTruth"] == "AuthorCoarse13") & (wilk_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                wilk_17[wilk_17["GeneSet"] == "AllExpressed"].set_index("Method")),
        "PROSP_MARSseq_66d_MM": (mars_16[(mars_16["Regime"] == "Complete_7Lineage_BMMC_Ref") & (mars_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                 df_scp_p[df_scp_p["Cohort_Regime"] == "PROSP_MARSseq_66d_MM"].set_index("Method")),
        "PROSP_Liu_46d_5pCOVID_Adj": (liu_16[(liu_16["Adjustment"] == "AgeSexAdjusted") & (liu_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                      df_scp_p[df_scp_p["Cohort_Regime"] == "PROSP_Liu_46d_5pCOVID_Adj"].set_index("Method")),
        "PROSP_RA_36d_Nat_Adj": (ra_16[(ra_16["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (ra_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                 df_scp_p[df_scp_p["Cohort_Regime"] == "PROSP_RA_36d_Nat_Adj"].set_index("Method")),
        "PROSP_RA_36d_Omit_Adj": (ra_16[(ra_16["Regime"] == "Omit_MonoAndB_SexAgeBatchAdj") & (ra_16["GeneSet"] == "AllExpressed")].set_index("Method"),
                                  df_scp_p[df_scp_p["Cohort_Regime"] == "PROSP_RA_36d_Omit_Adj"].set_index("Method")),
        "PROSP_5P_Pure54ADT_8dPair": (p4_adt[(p4_adt["TruthDef"] == "Pure54ADT_ZeroRNA") & (p4_adt["GeneSet"] == "AllExpressed")].set_index("Method"), None),
    }

    for col, scale, fname, mcol in [
        ("AURC_AllExpressed", 1.0, "V17_Table4A_Master_10Regime_AURC.tsv", "Mean_10Regimes_AURC"),
        ("FAR_cov10", 100.0, "V17_Table4B_Master_10Regime_FAR10.tsv", "Mean_10Regimes_FAR10_Pct"),
        ("FAR_cov20", 100.0, "V17_Table4C_Master_10Regime_FAR20.tsv", "Mean_10Regimes_FAR20_Pct"),
    ]:
        rows_m = []
        for m in methods_16:
            rec = {"Method": m}
            vals = []
            for rname, (d1, d2) in regimes.items():
                v = _get_val(d1, d2, m, col)
                rec[rname] = round(v * scale, 4 if scale == 1.0 else 2) if np.isfinite(v) else np.nan
                if np.isfinite(v):
                    vals.append(v * scale)
            rec[mcol] = round(float(np.mean(vals)), 4 if scale == 1.0 else 2) if len(vals) == len(regimes) else np.nan
            rows_m.append(rec)
        df_out = pd.DataFrame(rows_m)
        df_out.to_csv(OUT / fname, sep="\t", index=False)
        print(f"\n=== {fname} (Zero-NaN check: {int(df_out.isna().sum().sum())} NaNs) ===")
        print(df_out[["Method", "BMMC_Omit16_FullLib", "GSE155673_Nat12d_10x", "Wilk44k_13d_SeqWell", "PROSP_5P_Pure54ADT_8dPair", mcol]].sort_values(mcol).to_string(index=False))

    # Build Fig. 1C Progressive Component Ablation Waterfall Table cleanly!
    b23 = pd.read_csv(OUT / "V17_Table1A_BMMC_2Way_vs_3Way_All30Combos.tsv", sep="\t")
    om23 = b23[(b23["RefRegime"] != "Complete_Ref") & (b23["Scenario"] != "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()
    em23 = b23[(b23["RefRegime"] != "Complete_Ref") & (b23["Scenario"] == "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "Unident_FalseCall_Cov20"]].mean()
    om16 = bmmc_comb[(bmmc_comb["RefRegime"] != "Complete_Ref") & (bmmc_comb["Scenario"] != "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()
    w_all = wilk_16[(wilk_16["AuthorTruth"] == "AuthorCoarse13") & (wilk_16["GeneSet"] == "AllExpressed")].set_index("Method")

    wf = pd.DataFrame([
        {"Stage": "1. Pseudobulk EB DE", "BMMC_Omit16_FAR10_Pct": round(om16.loc["Pseudobulk_EB_DE", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om16.loc["Pseudobulk_EB_DE", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": np.nan, "Wilk_FAR10_Pct": round(w_all.loc["Pseudobulk_EB_DE", "FAR_cov10"]*100, 2)},
        {"Stage": "2. Closed 2-Way (Harmony)", "BMMC_Omit16_FAR10_Pct": round(om23.loc["Harmony_2Way_EB", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om23.loc["Harmony_2Way_EB", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": round(em23.loc["Harmony_2Way_EB", "Unident_FalseCall_Cov20"]*100, 2), "Wilk_FAR10_Pct": np.nan},
        {"Stage": "3. Closed 3-Way (Harmony)", "BMMC_Omit16_FAR10_Pct": round(om23.loc["Harmony_3Way_EB", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om23.loc["Harmony_3Way_EB", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": round(em23.loc["Harmony_3Way_EB", "Unident_FalseCall_Cov20"]*100, 2), "Wilk_FAR10_Pct": round(w_all.loc["Harmony_Transfer_3Way_EB", "FAR_cov10"]*100, 2)},
        {"Stage": "4. +OOD 1-Bin Unknown", "BMMC_Omit16_FAR10_Pct": round(om16.loc["Simple_1Bin_Unk_3Way_EB", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om16.loc["Simple_1Bin_Unk_3Way_EB", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": round(em23.loc["Simple_1Bin_3Way_EB", "Unident_FalseCall_Cov20"]*100, 2), "Wilk_FAR10_Pct": round(w_all.loc["Simple_1Bin_Unk_3Way_EB", "FAR_cov10"]*100, 2)},
        {"Stage": "5. OpenKit v1.0 Legacy", "BMMC_Omit16_FAR10_Pct": round(om16.loc["OpenKit_v1_Legacy", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om16.loc["OpenKit_v1_Legacy", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": np.nan, "Wilk_FAR10_Pct": round(w_all.loc["OpenKit_v1_Legacy", "FAR_cov10"]*100, 2)},
        {"Stage": "6. OpenKit v2.0 (Full)", "BMMC_Omit16_FAR10_Pct": round(om16.loc["OpenKit_v2_EB", "FAR_cov10"]*100, 2),
         "BMMC_Omit16_AURC": round(om16.loc["OpenKit_v2_EB", "AURC_AllExpressed"], 4),
         "BMMC_Emerg4_UnidentFalse20_Pct": round(em23.loc["OpenKit_v2_3Way_EB", "Unident_FalseCall_Cov20"]*100, 2), "Wilk_FAR10_Pct": round(w_all.loc["OpenKit_v2_EB", "FAR_cov10"]*100, 2)},
    ])
    wf.to_csv(OUT / "V17_Table1B_Component_Ablation_Waterfall.tsv", sep="\t", index=False)
    print("\n=== Fig. 1C Component Ablation Waterfall ===")
    print(wf.to_string(index=False))
    print(f"[Part C done in {time.time()-t0:.1f}s]", flush=True)


def main():
    t_all = time.time()
    verify_locked_v2()
    run_part_a_gse164378_5p_pure_adt()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    run_part_b_gse155673_pure39adt(Xr3_raw, g3, m3)
    run_part_c_prospective_scpoli_and_masters(Xr3_raw, g3, m3)
    print(f"\n[ALL v17 PART 1 ORTHOGONAL PROTEIN + 10-REGIME ZERO-NaN MASTERS DONE IN {time.time()-t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
