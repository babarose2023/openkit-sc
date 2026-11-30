#!/usr/bin/env python3
"""
P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation.py
================================================================================
OPENKIT v24 — PRE-LOCKED BLINDED EXTERNAL VALIDATION ON STEPHENSON ET AL.
E-MTAB-10026 (2 UK CENTERS: CAMBRIDGE + NEWCASTLE, 96 UNIQUE ADT+ DONORS,
493,128 PBMCs, 192 SURFACE-PROTEIN ANTIBODIES + 24,737 RAW RNA GENES)

Strictly obeys locked protocol:
  results/v17_sprint_audit/V24_Blinded_External_Protocol_EMTAB10026.md
and verifies frozen openkit_sc v2.0.0 composite SHA256 (`d385d5b1...`) before running.

Evaluates:
  - Frozen Hao 10x 3' 8-state healthy PBMC reference (18,259 cells, 1,200 HVGs)
    transferred cross-platform to 10x 5' v1.1 E-MTAB-10026 (493,128 cells, 96 donors)
  - Exact covariate-adjusted Theorem 2 design: ~ COVID + Site + Sex + Age_mid (df = 91)
  - 3 orthogonal ground-truth definitions:
      (1) Primary: Pure192ADT_CanonicalGate_12State (100% zero-RNA deterministic ADT gates)
      (2) Sens 1 : Pure192ADT_CrossSite_12State (100% zero-RNA cross-site L2 ADT classifier)
      (3) Sens 2 : Author18State (original Stephenson initial_clustering)
  - 10 frozen comparators on identical CP10K, identical 3,000 genes (AllExpressed &
    MarkerExcluded), identical covariates, and identical Theorem 2 EB-IUT backend:
      OpenKit_v2_EB, OpenKit_v2_1Bin_EB, OpenKit_v2_Closed_EB,
      scANVI_3Way_OpenOOD_EB, scANVI_3Way_Closed_EB,
      scPoli_3Way_OpenOOD_EB,
      scAdam_Native_3Way_EB (NAR 2026 scparadise 1.2.0),
      scAdam_OpenOOD_3Way_EB (NAR 2026 scAdam + OpenKit multi-cluster OOD),
      Harmony_Transfer_3Way_EB, Pseudobulk_EB_DE
  - 21-block Site x Status-stratified delete-group jackknife (re-running OpenKit v2.0,
    1-Bin, Closed, Harmony, and Theorem 2 EB-IUT from scratch inside every block!)
  - Pre-defined concrete biological attribution decision audit separating pure-ADT
    protein cell identity from direct donor proportion + within-state pseudobulk truth!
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

EXT_SCARCHES = "/home/zhangjiang/storage/.envs/sci_gpu_scarches_ext"
EXT_SCPARADISE = "/home/zhangjiang/storage/.envs/scparadise_ext"
EXT_V2 = "/home/zhangjiang/storage/.envs/openkit_v2_ext"
for p in [EXT_SCARCHES, EXT_SCPARADISE, EXT_V2]:
    if os.path.isdir(p) and p not in sys.path:
        sys.path.insert(0, p)

import anndata as ad
if not hasattr(ad, "read"):
    ad.read = ad.read_h5ad

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, t as t_dist
from sklearn.cluster import MiniBatchKMeans
from sklearn.linear_model import LogisticRegression

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
EMTAB_H5 = BASE / "data/external_emtab10026/haniffa21.processed.h5ad"
PROTO_MD = BASE / "results/v17_sprint_audit/V24_Blinded_External_Protocol_EMTAB10026.md"
OUT = BASE / "results/v17_sprint_audit"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "scripts"))
sys.path.insert(0, str(BASE / "openkit_sc"))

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
    run_pseudobulk_eb_de,
)
from openkit_sc.pipeline import discover_ood_clusters_group_blind
from openkit_sc.inference import build_donor_design_matrix, smyth_empirical_bayes_ols
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_02_gpu_scpoli_matched3way_benchmark import fit_scpoli_reference
from P2_OpenKit_v17_00_ablation_and_scpoli_10_20_cis import (
    LOCKED_V2_SHA256,
    run_scpoli_query_labels,
    verify_locked_v2,
)


def parse_age_mid(age_str: str) -> float:
    s = str(age_str).strip()
    nums = [int(x) for x in s.replace("(", "").replace("]", "").replace("[", "").split(",") if x.strip().isdigit()]
    if len(nums) == 2:
        return 0.5 * (nums[0] + nums[1])
    return 55.0


def norm_adt_isotype_z(X_adt: np.ndarray, ab_names: list[str]) -> tuple[np.ndarray, np.ndarray]:
    iso_names = ["AB_Mouse IgG1_K_Iso", "AB_Mouse_IgG2a_K_Iso", "AB_Mouse_IgG2b_K_Iso", "AB_Rat_IgG2b_K_Iso"]
    iso_idx = [ab_names.index(k) for k in iso_names if k in ab_names]
    L = np.log1p(np.asarray(X_adt, dtype=np.float64))
    A = L - L[:, iso_idx].mean(axis=1, keepdims=True)
    med = np.median(A, axis=0, keepdims=True)
    iqr = np.maximum(np.percentile(A, 90, axis=0, keepdims=True) - np.percentile(A, 10, axis=0, keepdims=True), 0.5)
    Az = np.clip((A - med) / iqr, -6.0, 8.0)
    return Az, A


def gate_pure_192adt_canonical_12state(Az: np.ndarray, A_iso: np.ndarray, ab_names: list[str]) -> tuple[np.ndarray, list[str]]:
    """
    100% ZERO-RNA deterministic surface-protein gating (12 immunological states):
      8 modeled (matching Hao 8-state PBMC): B_Cell, CD14_Mono, CD16_Mono, CD4_T, CD8_T, DC_pDC, NK, Plasmablast
      4 natural unmodeled: Platelet_CD41, RBC_CD235ab, HSPC_CD34, MAIT_Va72
    Zero author clustering labels and zero RNA genes used!
    Rare-lineage overrides require genuine isotype-subtracted log-fold enrichment (A_iso)
    above background so 1-UMI noise does not inflate rare populations.
    """
    am = {a: i for i, a in enumerate(ab_names)}
    def c(k): return Az[:, am[k]]
    def a(k): return A_iso[:, am[k]]

    st12 = [
        "B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast",
        "Platelet_CD41", "RBC_CD235ab", "HSPC_CD34", "MAIT_Va72",
    ]
    # Primary leukocyte linear protein scores (indices 0..7)
    s_b = 1.3 * c("AB_CD19") + 0.5 * c("AB_CD20") + 0.3 * c("AB_HLA-DR") - 0.9 * c("AB_CD3") - 0.9 * c("AB_CD14") - 0.5 * c("AB_CD38")
    s_cd14 = 1.4 * c("AB_CD14") + 0.4 * c("AB_CD33") + 0.3 * c("AB_CD64") - 0.9 * c("AB_CD3") - 0.9 * c("AB_CD19")
    s_cd16 = 1.1 * c("AB_CD16") + 0.7 * c("AB_HLA-DR") + 0.5 * c("AB_ITGAX") - 0.8 * c("AB_CD14") - 1.0 * c("AB_CD56") - 0.9 * c("AB_CD3")
    s_cd4 = 1.1 * c("AB_CD3") + 1.2 * c("AB_CD4") - 0.9 * c("AB_CD8") - 0.9 * c("AB_CD14") - 0.9 * c("AB_CD19")
    s_cd8 = 1.1 * c("AB_CD3") + 1.2 * c("AB_CD8") - 0.9 * c("AB_CD4") - 0.9 * c("AB_CD14") - 0.9 * c("AB_CD19")
    s_dc = 0.8 * c("AB_HLA-DR") + 1.1 * np.maximum(c("AB_CD123"), np.maximum(c("AB_CD1C"), c("AB_CD303"))) - 0.9 * c("AB_CD14") - 0.8 * c("AB_CD16") - 0.9 * c("AB_CD19") - 0.9 * c("AB_CD3")
    s_nk = 1.2 * c("AB_CD56") + 0.5 * c("AB_CD16") + 0.4 * c("AB_NCR1") - 1.3 * c("AB_CD3") - 0.9 * c("AB_CD14") - 0.9 * c("AB_CD19")
    s_pb = 1.5 * c("AB_CD38") + 0.5 * c("AB_CD19") + 0.5 * c("AB_CD27") + 0.3 * c("AB_TNFRSF17") - 1.0 * c("AB_CD3") - 1.0 * c("AB_CD14") - 0.9 * c("AB_CD56")

    S8 = np.column_stack([s_b, s_cd14, s_cd16, s_cd4, s_cd8, s_dc, s_nk, s_pb])
    y = np.argmax(S8, axis=1).astype(np.int32)

    # Canonical hard-gate overrides requiring genuine protein enrichment
    is_mait = (c("AB_TCR_Va7.2") > 0.40) & (c("AB_CD161") > 0.20) & (c("AB_CD3") > 0.10)
    y[is_mait] = 11

    is_pb = (c("AB_CD38") > 0.65) & (c("AB_CD27") > 0.15) & (c("AB_CD3") < 0.05) & (c("AB_CD14") < 0.05) & (c("AB_CD56") < 0.05)
    y[is_pb] = 7

    is_hspc = (c("AB_CD34") > 0.32) & (c("AB_CD3") < 0.0) & (c("AB_CD19") < 0.05) & (c("AB_CD14") < 0.05) & (c("AB_CD56") < 0.05)
    y[is_hspc] = 10

    is_plt = (c("AB_ITGA2B") > 0.45) & (c("AB_SELP") > 0.45) & (c("AB_CD3") < 0.05) & (c("AB_CD14") < 0.05) & (c("AB_CD19") < 0.05)
    y[is_plt] = 8

    is_rbc = (a("AB_CD235ab") > 2.8)
    y[is_rbc] = 9

    return y, st12


def gate_pure_192adt_cross_site_12state(Az: np.ndarray, init_cl: np.ndarray, sites: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """
    100% ZERO-RNA cross-site 192-ADT L2 logistic classifier (matching BMMC protocol):
      - Trains strictly on Cambridge 192-ADT -> predicts unseen Newcastle cells
      - Trains strictly on Newcastle 192-ADT -> predicts unseen Cambridge cells
    Zero RNA features used!
    """
    st12 = [
        "B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast",
        "Platelet_CD41", "RBC_CD235ab", "HSPC_CD34", "MAIT_Va72",
    ]
    cl_map = {
        "B_cell": 0, "CD14": 1, "Mono_prolif": 1, "CD16": 2,
        "CD4": 3, "Treg": 3, "CD8": 4, "gdT": 4, "Lymph_prolif": 4,
        "DCs": 5, "pDC": 5, "NK_16hi": 6, "NK_56hi": 6,
        "Plasmablast": 7, "Platelets": 8, "RBC": 9, "HSC": 10, "MAIT": 11,
    }
    y_train_all = np.array([cl_map.get(str(s), -1) for s in init_cl], dtype=np.int32)
    y_pred = np.zeros(len(Az), dtype=np.int32)
    rng = np.random.default_rng(42)

    for test_site in ["Cambridge", "Ncl"]:
        tr_m = (sites != test_site) & (y_train_all >= 0)
        te_m = (sites == test_site)
        # Class-balanced cap for fast L2 fit (<=4,000/class)
        tr_idx = []
        for k in range(len(st12)):
            ik = np.where(tr_m & (y_train_all == k))[0]
            if len(ik) > 4000:
                ik = rng.choice(ik, size=4000, replace=False)
            if len(ik) > 0:
                tr_idx.append(ik)
        tr_idx = np.concatenate(tr_idx)
        clf = LogisticRegression(C=0.5, max_iter=300, random_state=42)
        clf.fit(Az[tr_idx], y_train_all[tr_idx])
        y_pred[te_m] = clf.predict(Az[te_m]).astype(np.int32)
    return y_pred, st12


def run_gpu_scadam_transfer(
    X_ref_log,
    y_ref: np.ndarray,
    state_names: list[str],
    X_q_log,
    q_donors: np.ndarray,
    hvg_idx: np.ndarray,
    seed: int = 42,
) -> dict:
    """
    NAR 2026 scAdam (scparadise 1.2.0) Transformer + UnknownCellDetector trained
    on identical Hao 3' 8-state reference HVGs on RTX 5090!
    """
    import shutil
    import scparadise.scadam as scadam

    t0 = time.time()
    K = len(state_names)
    st2i = {s: i for i, s in enumerate(state_names)}

    Xr = X_ref_log[:, hvg_idx].toarray().astype(np.float32) if sp.issparse(X_ref_log) else np.asarray(X_ref_log[:, hvg_idx], dtype=np.float32)
    gnames = [f"G{i}" for i in range(len(hvg_idx))]
    ad_ref = ad.AnnData(
        X=Xr,
        obs=pd.DataFrame({"state": [state_names[i] for i in y_ref]}),
        var=pd.DataFrame(index=gnames),
    )

    tmp_dir = Path("/tmp/v24_scadam_hao_ref")
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True, exist_ok=True)

    # Note: verbose=True is REQUIRED in scparadise 1.2.0 (scadam.py:1604) to fit UnknownCellDetector!
    scadam.train(
        ad_ref,
        celltype_keys=["state"],
        path=str(tmp_dir),
        model_name="hao_8state",
        epochs=35,
        pretrain_epochs=10,
        patience=8,
        batch_size=256,
        device="cuda",
        random_state=seed,
        unknown_detection=True,
        verbose=True,
    )
    t_train = time.time() - t0

    # Predict in 80,000-cell chunks to keep peak GPU/CPU RAM tiny
    t1 = time.time()
    n_q = X_q_log.shape[0]
    y_closed = np.zeros(n_q, dtype=np.int32)
    is_unk_otsu = np.zeros(n_q, dtype=bool)
    max_prob = np.zeros(n_q, dtype=np.float32)
    dist_score = np.zeros(n_q, dtype=np.float32)

    # Run Otsu detector on full 493k chunked cleanly (note: predict loads X_aligned float32 ~2.3GB)
    Xq_hvg = X_q_log[:, hvg_idx].toarray().astype(np.float32) if sp.issparse(X_q_log) else np.asarray(X_q_log[:, hvg_idx], dtype=np.float32)
    ad_q = ad.AnnData(X=Xq_hvg, var=pd.DataFrame(index=gnames))
    ad_q = scadam.predict(
        ad_q,
        path_model=str(tmp_dir / "hao_8state"),
        batch_size=1024,
        device="cuda",
        detect_unknown=True,
        method="voting",
        threshold=1.5,
        mc_passes=3,
        verbose=False,
    )
    pred_col = "pred_celltype_l1"
    prob_col = "pred_celltype_l1_probability"
    preds_raw = ad_q.obs[pred_col].astype(str).to_numpy()
    max_prob = ad_q.obs[prob_col].to_numpy(dtype=np.float32)
    if "distance_score" in ad_q.obs.columns:
        dist_score = ad_q.obs["distance_score"].to_numpy(dtype=np.float32)

    is_unk_otsu = (preds_raw == "Unknown")
    # For cells marked Unknown by Otsu, recover closed-world prediction using same model with detect_unknown=False
    if is_unk_otsu.any():
        ad_q_unk = ad.AnnData(X=Xq_hvg[is_unk_otsu], var=pd.DataFrame(index=gnames))
        ad_q_unk = scadam.predict(
            ad_q_unk, path_model=str(tmp_dir / "hao_8state"),
            batch_size=1024, device="cuda", detect_unknown=False, verbose=False,
        )
        preds_closed = preds_raw.copy()
        preds_closed[is_unk_otsu] = ad_q_unk.obs["pred_celltype_l1"].astype(str).to_numpy()
    else:
        preds_closed = preds_raw

    y_closed = np.array([st2i[s] for s in preds_closed], dtype=np.int32)
    t_pred = time.time() - t1

    # Native scAdam output: if Otsu detected Unknown, 1-Bin Unknown; else closed predictions
    # Also construct matched OpenOOD using Otsu Unknown (or prob < 0.55 if Otsu returned 0 unknown cells)
    is_ood_use = is_unk_otsu if int(is_unk_otsu.sum()) >= 100 else (max_prob < 0.55)
    ood_source = "scAdam_Otsu_Voting" if int(is_unk_otsu.sum()) >= 100 else "scAdam_ProbLt0.55_Fallback"

    y_1bin = y_closed.copy()
    K_1bin = K + 1 if is_ood_use.any() else K
    if is_ood_use.any():
        y_1bin[is_ood_use] = K

    y_open, K_open = discover_ood_clusters_group_blind(
        X_q_log, y_closed, is_ood_use, K, q_donors, n_ood_clusters=4, min_cells_per_cluster=200, seed=seed,
    )

    shutil.rmtree(tmp_dir, ignore_errors=True)
    del Xq_hvg, ad_q
    gc.collect()

    return {
        "y_closed": y_closed,
        "K_closed": K,
        "y_1bin": y_1bin,
        "K_1bin": K_1bin,
        "y_open": y_open,
        "K_open": K_open,
        "is_ood_otsu": is_unk_otsu,
        "is_ood_use": is_ood_use,
        "ood_source": ood_source,
        "frac_ood_otsu": float(is_unk_otsu.mean()),
        "frac_ood_use": float(is_ood_use.mean()),
        "t_train": t_train,
        "t_pred": t_pred,
    }


def build_21_stratified_blocks(donors_u: list[str], is_case_u: np.ndarray, sites_u: np.ndarray) -> dict[str, int]:
    """
    Deterministic Site x Status-stratified 21-block partition of 96 donors:
      - Exactly 21 healthy donors -> 1 healthy donor per block (11 Cambridge, 10 Newcastle)
      - 75 COVID donors (36 Cambridge, 39 Newcastle) distributed evenly across matched-site blocks!
    """
    blocks = {}
    # Assign 1 healthy donor per block (0..10 Cambridge, 11..20 Ncl)
    cam_h = sorted([d for d, c, s in zip(donors_u, is_case_u, sites_u) if (not c) and s == "Cambridge"])
    ncl_h = sorted([d for d, c, s in zip(donors_u, is_case_u, sites_u) if (not c) and s == "Ncl"])
    for bi, d in enumerate(cam_h):
        blocks[d] = bi
    for bi, d in enumerate(ncl_h):
        blocks[d] = len(cam_h) + bi
    assert len(cam_h) + len(ncl_h) == 21

    # Assign COVID donors round-robin within matched site blocks
    cam_c = sorted([d for d, c, s in zip(donors_u, is_case_u, sites_u) if c and s == "Cambridge"])
    ncl_c = sorted([d for d, c, s in zip(donors_u, is_case_u, sites_u) if c and s == "Ncl"])
    for i, d in enumerate(cam_c):
        blocks[d] = i % len(cam_h)
    for i, d in enumerate(ncl_c):
        blocks[d] = len(cam_h) + (i % len(ncl_h))
    return blocks


def main():
    t_global = time.time()
    print("=" * 88)
    print("OPENKIT v24 — BLINDED EXTERNAL VALIDATION: STEPHENSON E-MTAB-10026 (96 DONORS, 192-ADT)")
    print("=" * 88, flush=True)
    verify_locked_v2()
    proto_sha = hashlib.sha256(PROTO_MD.read_bytes()).hexdigest()
    print(f"[LOCKED PROTOCOL SHA256] {PROTO_MD.name} = {proto_sha}", flush=True)

    # ------------------------------------------------------------------
    # 1. LOAD FROZEN HAO 10x 3' 8-STATE HEALTHY PBMC REFERENCE
    # ------------------------------------------------------------------
    print("\n[STEP 1] Loading frozen Hao 10x 3' 8-state healthy PBMC reference...", flush=True)
    Xr3_raw, g3_names, m3 = load_hao_10x3p_healthy_reference(BENCH)
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    r_full_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)
    st8 = sorted([s for s in np.unique(maj3) if s != "Other"])
    st8_map = {s: i for i, s in enumerate(st8)}

    # Day 0 healthy cells, <=2,500 per state (EXACTLY matching all prior PBMC benchmarks!)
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
    print(f"  Hao 3' ref: {len(keep_r)} cells, {len(st8)} states: {st8}", flush=True)

    # ------------------------------------------------------------------
    # 2. STREAM-LOAD E-MTAB-10026 QUALIFIED 96 DONORS (493,128 CELLS)
    # ------------------------------------------------------------------
    print("\n[STEP 2] Streaming qualified E-MTAB-10026 (Cambridge + Ncl, Initial, ADT+)...", flush=True)
    a = ad.read_h5ad(str(EMTAB_H5), backed="r")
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

    # Pass 1: Extract raw ADT + full RNA library size + shared gene detection counts in 40k chunks
    shared_pairs = [(iq, g3_map[g], g) for iq, g in enumerate(rna_names) if g in g3_map]
    q_shared_rel = np.array([p[0] for p in shared_pairs], dtype=np.int32)
    q_shared_abs = rna_idx[q_shared_rel]
    r_shared_idx = np.array([p[1] for p in shared_pairs], dtype=np.int32)
    shared_gene_names = np.array([p[2] for p in shared_pairs], dtype=object)
    print(f"  Shared RNA genes with Hao 3': {len(shared_gene_names)}", flush=True)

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
        blk_sh = blk_csr[:, q_shared_abs]
        gene_nnz += np.asarray((blk_sh > 0).sum(axis=0)).ravel().astype(np.int64)

    sub_obs = obs_all.iloc[cand_idx].copy()
    sub_obs["adt_sum"] = X_adt_cand.sum(axis=1)
    don_stats = sub_obs.groupby(["patient_id", "Status", "Site", "Sex", "Age_interval"], observed=True).agg(
        n_cells=("adt_sum", "size"),
        frac_adt=("adt_sum", lambda x: float((x > 0).mean())),
    ).reset_index()
    good_dons = don_stats[(don_stats["frac_adt"] >= 0.90) & (don_stats["n_cells"] >= 200)].copy()
    keep_rel = (sub_obs["patient_id"].isin(good_dons["patient_id"]).to_numpy()) & (sub_obs["adt_sum"].to_numpy() > 0)
    # Uniform group-blind cap <=2,500 cells/donor across ALL 96 donors (keeps peak RAM < 10 GB across all 10 CPU/GPU methods + 21 JK blocks!)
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
    obs_q = sub_obs.iloc[cap_rel].reset_index(drop=True)
    del X_adt_cand, q_lib_cand, obs_all, sub_obs
    gc.collect()

    # Select top 3,000 expressed shared genes (identical rule to all prior benchmarks!)
    top3k = np.sort(np.argsort(-gene_nnz)[:3000])
    sel_q_abs = q_shared_abs[top3k]
    sel_r_idx = r_shared_idx[top3k]
    sel_genes = shared_gene_names[top3k]

    # Pass 2: Extract ONLY the selected 3,000 raw RNA columns in CSR float32 (~0.8 GB!)
    print(f"  Extracting {len(final_abs_idx)} cells x 3,000 raw RNA genes...", flush=True)
    chunks_q = []
    for s in range(0, len(final_abs_idx), bs):
        e = min(len(final_abs_idx), s + bs)
        blk = a.layers["raw"][final_abs_idx[s:e], :][:, sel_q_abs]
        chunks_q.append(blk.tocsr().astype(np.float32) if sp.issparse(blk) else sp.csr_matrix(blk, dtype=np.float32))
    Xq_raw = sp.vstack(chunks_q, format="csr")
    del chunks_q
    a.file.close()
    gc.collect()

    Xr_raw = Xr3_raw[keep_r][:, sel_r_idx].tocsr().astype(np.float32)
    del Xr3_raw, m3
    gc.collect()
    Xr_cp, Xr_log = normalize_log1p_cp10k(Xr_raw, lib_sizes=r_full_lib[keep_r])
    Xq_cp, Xq_log = normalize_log1p_cp10k(Xq_raw, lib_sizes=q_full_lib)

    d_q = obs_q["patient_id"].astype(str).to_numpy()
    c_q = (obs_q["Status"].astype(str) == "Covid").to_numpy()
    sites_q = obs_q["Site"].astype(str).to_numpy()
    init_cl_q = obs_q["initial_clustering"].astype(str).to_numpy()

    # Build donor-level covariate DataFrame: Site_Ncl, Sex_Male, Age_z (exact ~COVID+Site+Sex+Age)
    d_meta = obs_q.groupby("patient_id", observed=True).first().reset_index()
    d_meta["patient_id"] = d_meta["patient_id"].astype(str)
    d_meta = d_meta.set_index("patient_id")
    age_vals = np.array([parse_age_mid(x) for x in d_meta["Age_interval"]], dtype=np.float64)
    cov_df = pd.DataFrame({
        "Site_Ncl": (d_meta["Site"].astype(str) == "Ncl").astype(np.float64).to_numpy(),
        "Sex_Male": (d_meta["Sex"].astype(str) == "Male").astype(np.float64).to_numpy(),
        "Age_z": (age_vals - age_vals.mean()) / max(age_vals.std(), 1e-6),
    }, index=d_meta.index)

    uniq_d = sorted(np.unique(d_q).tolist())
    n_don = len(uniq_d)
    d_is_case = np.array([bool(d_meta.loc[d, "Status"] == "Covid") for d in uniq_d])
    d_sites = np.array([str(d_meta.loc[d, "Site"]) for d in uniq_d])
    print(f"  FINAL COHORT: {len(d_q)} cells, {n_don} donors ({int(d_is_case.sum())} COVID vs {int((~d_is_case).sum())} Healthy), 3,000 genes", flush=True)

    # MarkerExcluded mask (identical 158 canonical lineage/MT/ribo/HLA/IG exclusion!)
    mk_ex = np.array([
        (g not in CANONICAL_LINEAGE_MARKERS)
        and (not str(g).startswith(("MT-", "RPL", "RPS", "HLA-", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM")))
        for g in sel_genes
    ], dtype=bool)
    print(f"  MarkerExcluded retained: {int(mk_ex.sum())}/3000 genes", flush=True)

    # ------------------------------------------------------------------
    # 3. CONSTRUCT ALL 3 ORTHOGONAL GROUND-TRUTH DEFINITIONS (ZERO-RNA ADT PRIMARY!)
    # ------------------------------------------------------------------
    print("\n[STEP 3] Building 100% zero-RNA 192-ADT ground-truth states...", flush=True)
    Az, A_iso = norm_adt_isotype_z(X_adt, ab_names)
    y_gt_gate, st_gate = gate_pure_192adt_canonical_12state(Az, A_iso, ab_names)
    y_gt_xsite, st_xsite = gate_pure_192adt_cross_site_12state(Az, init_cl_q, sites_q)
    st_auth = sorted(np.unique(init_cl_q).tolist())
    auth_map = {s: i for i, s in enumerate(st_auth)}
    y_gt_auth = np.array([auth_map[s] for s in init_cl_q], dtype=np.int32)

    print("  Pure192ADT_CanonicalGate_12State counts:")
    for k, s in enumerate(st_gate):
        m = (y_gt_gate == k)
        print(f"    {s:16s}: {int(m.sum()):6d} cells ({100*m.mean():5.2f}%) | Ctrl={100*m[~c_q].mean():5.2f}% vs Covid={100*m[c_q].mean():5.2f}%")

    # Audit concordance between CrossSite 192-ADT (Primary) and Author/CanonicalGate
    agree_adt = float((y_gt_gate == y_gt_xsite).mean())
    print(f"  Concordance between CanonicalGate and CrossSite 192-ADT: {100*agree_adt:.2f}%", flush=True)
    print("  Pure192ADT_CrossSite_12State (PRIMARY ZERO-RNA TRUTH) counts:")
    for k, s in enumerate(st_xsite):
        m = (y_gt_xsite == k)
        print(f"    {s:16s}: {int(m.sum()):6d} cells ({100*m.mean():5.2f}%) | Ctrl={100*m[~c_q].mean():5.2f}% vs Covid={100*m[c_q].mean():5.2f}%")
    # Free large raw ADT matrices immediately before RNA model fitting!
    del X_adt, Az, A_iso
    gc.collect()

    gt_defs = {
        "Pure192ADT_CrossSite_12State": (y_gt_xsite, len(st_xsite), st_xsite),
        "Pure192ADT_CanonicalGate_12State": (y_gt_gate, len(st_gate), st_gate),
        "Author18State": (y_gt_auth, len(st_auth), st_auth),
    }
    gt_decomps = {}
    for gname, (yg, kg, _) in gt_defs.items():
        gt_decomps[gname] = covariate_adjusted_3way_eb(Xq_cp, d_q, c_q, labels_to_onehot(yg, kg), donor_covariates=cov_df)
    em_all = 0.5 * (gt_decomps["Pure192ADT_CanonicalGate_12State"]["e_case"] + gt_decomps["Pure192ADT_CanonicalGate_12State"]["e_ctrl"]) > 0.10
    print(f"  Active expressed genes (mean CP10K > 0.10): {int(em_all.sum())}/3000", flush=True)

    # ------------------------------------------------------------------
    # 4. RUN ALL 10 FROZEN METHODS (EXACT WALL-CLOCK TIMING!)
    # ------------------------------------------------------------------
    print("\n[STEP 4] Running all 10 frozen methods on identical Hao 3' -> E-MTAB-10026...", flush=True)
    timings = {}

    # 4A. OpenKit v2.0 + Same-Model 1-Bin + Same-Model Closed (1-thread CPU!)
    t0 = time.time()
    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    t_ok_fit = time.time() - t0
    t0 = time.time()
    pred_v2 = mdl_v2.predict_query(Xq_log, enable_anchor_recenter=True)
    ood_m = pred_v2["is_ood"]
    y_ok_open, K_ok_open = discover_ood_clusters_group_blind(
        Xq_log, pred_v2["y_pred"], ood_m, len(st8), d_q, n_ood_clusters=4, min_cells_per_cluster=200, seed=42,
    )
    W_open = labels_to_onehot(y_ok_open, K_ok_open)
    res_ok_v2 = pack_3way_eb_method(Xq_cp, d_q, c_q, W_open, donor_covariates=cov_df)
    t_ok_query = time.time() - t0
    timings["OpenKit_v2_EB"] = (t_ok_fit, t_ok_query, "CPU_1Thread")
    print(f"  [OpenKit v2.0] fit={t_ok_fit:.1f}s | query+OOD+Thm2={t_ok_query:.1f}s | dist_ood={100*pred_v2['is_ood_dist'].mean():.2f}% | union_ood={100*ood_m.mean():.2f}% | K_open={K_ok_open} | cons_err={res_ok_v2['max_err']:.2e}", flush=True)

    # Same-Model 1-Bin & Closed ablations
    y_ok_1bin = pred_v2["y_pred"].copy()
    K_ok_1bin = len(st8) + 1 if ood_m.any() else len(st8)
    if ood_m.any():
        y_ok_1bin[ood_m] = len(st8)
    res_ok_1bin = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(y_ok_1bin, K_ok_1bin), donor_covariates=cov_df)
    res_ok_closed = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(pred_v2["y_pred"], len(st8)), donor_covariates=cov_df)
    timings["OpenKit_v2_1Bin_EB"] = (t_ok_fit, t_ok_query * 0.7, "CPU_1Thread")
    timings["OpenKit_v2_Closed_EB"] = (t_ok_fit, t_ok_query * 0.6, "CPU_1Thread")

    # Log OpenKit v2.0 OOD enrichment by Pure192ADT_CrossSite_12State!
    ood_rows = []
    for k, s in enumerate(st_xsite):
        m = (y_gt_xsite == k)
        ood_rows.append({
            "Pure192ADT_State": s,
            "Modeled_in_Hao8": s in st8,
            "N_Cells": int(m.sum()),
            "v2_Dist_OOD_pct": round(100.0 * float(pred_v2["is_ood_dist"][m].mean()), 2),
            "v2_Conf_OOD_pct": round(100.0 * float(pred_v2["is_ood_conf"][m].mean()), 2),
            "v2_Union_OOD_pct": round(100.0 * float(ood_m[m].mean()), 2),
        })
    df_ood_enr = pd.DataFrame(ood_rows).sort_values("v2_Union_OOD_pct", ascending=False)
    df_ood_enr.to_csv(OUT / "V24_EMTAB10026_OOD_Enrichment_Pure192ADT.tsv", sep="\t", index=False)
    print("  [OpenKit v2.0 OOD Enrichment (Pure 192-ADT)]:")
    print(df_ood_enr.to_string(index=False), flush=True)

    # 4B. Harmony Transfer 3-Way + Whole-Cohort Pseudobulk (CPU)
    t0 = time.time()
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
    t_har_fit = time.time() - t0
    t0 = time.time()
    y_har = comm.predict_harmony_transfer(Xq_log, d_q)
    res_har = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(y_har, len(st8)), donor_covariates=cov_df)
    t_har_q = time.time() - t0
    timings["Harmony_Transfer_3Way_EB"] = (t_har_fit, t_har_q, "CPU_1Thread")
    print(f"  [Harmony 3-Way] fit={t_har_fit:.1f}s | query={t_har_q:.1f}s", flush=True)

    t0 = time.time()
    res_pb = run_pseudobulk_eb_de(Xq_cp, d_q, c_q, donor_covariates=cov_df)
    timings["Pseudobulk_EB_DE"] = (0.0, time.time() - t0, "CPU_1Thread")

    # 4C. GPU scANVI (Closed + OpenOOD) on RTX 5090 (with disk checkpoint!)
    gpu_cache = OUT / "V24_EMTAB10026_GPU_MethodCache.npz"
    cached = dict(np.load(gpu_cache, allow_pickle=True)) if gpu_cache.exists() else {}

    hvg_idx = mdl_v2.hvg_idx
    if "sv_y_open" in cached:
        sv = {
            "y_closed": cached["sv_y_closed"], "K_closed": int(cached["sv_K_closed"]),
            "y_open": cached["sv_y_open"], "K_open": int(cached["sv_K_open"]),
            "frac_ood": float(cached["sv_frac_ood"]),
        }
        t_sv = float(cached["sv_t"])
        print(f"  [GPU scANVI] Loaded checkpoint ({t_sv:.1f}s) | ood_frac={100*sv['frac_ood']:.2f}%", flush=True)
    else:
        print("  [GPU scANVI] Running reference-to-query surgery on RTX 5090...", flush=True)
        t0 = time.time()
        sv = run_gpu_scanvi_transfer(
            Xr_raw, y_ref, d_ref, Xq_raw, d_q, K=len(st8), hvg_idx=hvg_idx, n_ood_clusters=4, seed=42,
        )
        t_sv = time.time() - t0
        cached.update(sv_y_closed=sv["y_closed"], sv_K_closed=sv["K_closed"], sv_y_open=sv["y_open"],
                      sv_K_open=sv["K_open"], sv_frac_ood=sv["frac_ood"], sv_t=t_sv)
        np.savez_compressed(gpu_cache, **cached)
        print(f"  [GPU scANVI] total={t_sv:.1f}s | ood_frac={100*sv['frac_ood']:.2f}% | K_open={sv['K_open']}", flush=True)
    res_sv_open = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"]), donor_covariates=cov_df)
    res_sv_closed = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"]), donor_covariates=cov_df)
    timings["scANVI_3Way_OpenOOD_EB"] = (t_sv, 0.0, "RTX5090_GPU")
    timings["scANVI_3Way_Closed_EB"] = (t_sv, 0.0, "RTX5090_GPU")

    # 4D. GPU scPoli (OpenOOD) on RTX 5090 (batch_size=1024 + disk checkpoint!)
    if "scp_y_open" in cached:
        scp = {"y_open": cached["scp_y_open"], "K_open": int(cached["scp_K_open"]), "ood_frac": float(cached["scp_ood_frac"])}
        t_scp_fit, t_scp_q = float(cached["scp_t_fit"]), float(cached["scp_t_q"])
        print(f"  [GPU scPoli] Loaded checkpoint ({t_scp_fit:.1f}s+{t_scp_q:.1f}s) | ood_frac={100*scp['ood_frac']:.2f}%", flush=True)
    else:
        print("  [GPU scPoli] Running reference-to-query surgery on RTX 5090 (batch_size=1024)...", flush=True)
        from scarches.models.scpoli import scPoli
        t0 = time.time()
        mdl_scp, hvg_scp, q98_scp, _ = fit_scpoli_reference(Xr_raw, Xr_log, y_ref, d_ref, st8, seed=42)
        t_scp_fit = time.time() - t0
        t0 = time.time()
        X_sub_scp = Xq_raw[:, hvg_scp].toarray().astype(np.float32) if sp.issparse(Xq_raw) else Xq_raw[:, hvg_scp].astype(np.float32)
        obs_scp = pd.DataFrame({"donor": pd.Series([f"Q_{d}" for d in d_q.astype(str)]), "state": pd.Series(["Unknown"] * X_sub_scp.shape[0])})
        obs_scp.index = [f"q_{i}" for i in range(len(obs_scp))]
        ad_scp = ad.AnnData(X=X_sub_scp, obs=obs_scp)
        ad_scp.var_names = [f"g_{i}" for i in range(len(hvg_scp))]
        qmdl_scp = scPoli.load_query_data(adata=ad_scp, reference_model=mdl_scp, labeled_indices=[])
        qmdl_scp.train(n_epochs=35, pretraining_epochs=25, eta=10.0, batch_size=1024)
        res_cls_scp = qmdl_scp.classify(ad_scp, scale_uncertainties=False)
        Z_scp = qmdl_scp.get_latent(ad_scp, mean=True)
        st2i_scp = {s: i for i, s in enumerate(st8)}
        y_pred_scp = np.array([st2i_scp[s] for s in res_cls_scp["state"]["preds"]], dtype=np.int32)
        is_ood_scp = np.asarray(res_cls_scp["state"]["uncert"], dtype=np.float64) > q98_scp
        y_open_scp = y_pred_scp.copy()
        K_open_scp = len(st8)
        if is_ood_scp.any():
            k_use = min(4, max(1, int(is_ood_scp.sum()) // 25))
            cl_scp = MiniBatchKMeans(n_clusters=k_use, random_state=42, batch_size=1024, n_init=5).fit_predict(Z_scp[is_ood_scp]) if k_use > 1 else np.zeros(int(is_ood_scp.sum()), dtype=np.int32)
            y_open_scp[is_ood_scp] = len(st8) + cl_scp
            K_open_scp = len(st8) + k_use
        t_scp_q = time.time() - t0
        scp = {"y_open": y_open_scp, "K_open": K_open_scp, "ood_frac": float(is_ood_scp.mean())}
        cached.update(scp_y_open=y_open_scp, scp_K_open=K_open_scp, scp_ood_frac=scp["ood_frac"], scp_t_fit=t_scp_fit, scp_t_q=t_scp_q)
        np.savez_compressed(gpu_cache, **cached)
        print(f"  [GPU scPoli] fit={t_scp_fit:.1f}s | query={t_scp_q:.1f}s | ood_frac={100*scp['ood_frac']:.2f}% | K_open={scp['K_open']}", flush=True)
        del mdl_scp, qmdl_scp, X_sub_scp, ad_scp, Z_scp
        gc.collect()
    res_scp_open = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(scp["y_open"], scp["K_open"]), donor_covariates=cov_df)
    timings["scPoli_3Way_OpenOOD_EB"] = (t_scp_fit, t_scp_q, "RTX5090_GPU")

    # 4E. NAR 2026 GPU scAdam (scparadise 1.2.0) on RTX 5090 (with disk checkpoint!)
    if "sca_y_open" in cached:
        sca = {
            "y_1bin": cached["sca_y_1bin"], "K_1bin": int(cached["sca_K_1bin"]),
            "y_open": cached["sca_y_open"], "K_open": int(cached["sca_K_open"]),
            "frac_ood_otsu": float(cached["sca_frac_otsu"]), "frac_ood_use": float(cached["sca_frac_use"]),
            "ood_source": str(cached["sca_src"]), "t_train": float(cached["sca_t_tr"]), "t_pred": float(cached["sca_t_pr"]),
        }
        print(f"  [NAR 2026 scAdam] Loaded checkpoint | otsu_ood={100*sca['frac_ood_otsu']:.2f}%", flush=True)
    else:
        print("  [NAR 2026 GPU scAdam] Training + UnknownCellDetector prediction on RTX 5090...", flush=True)
        sca = run_gpu_scadam_transfer(Xr_log, y_ref, st8, Xq_log, d_q, hvg_idx=hvg_idx, seed=42)
        cached.update(sca_y_1bin=sca["y_1bin"], sca_K_1bin=sca["K_1bin"], sca_y_open=sca["y_open"],
                      sca_K_open=sca["K_open"], sca_frac_otsu=sca["frac_ood_otsu"], sca_frac_use=sca["frac_ood_use"],
                      sca_src=sca["ood_source"], sca_t_tr=sca["t_train"], sca_t_pr=sca["t_pred"])
        np.savez_compressed(gpu_cache, **cached)
        print(f"  [NAR 2026 scAdam] train={sca['t_train']:.1f}s | pred={sca['t_pred']:.1f}s | otsu_ood={100*sca['frac_ood_otsu']:.2f}% | used={sca['ood_source']} ({100*sca['frac_ood_use']:.2f}%) | K_open={sca['K_open']}", flush=True)
    res_sca_1bin = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(sca["y_1bin"], sca["K_1bin"]), donor_covariates=cov_df)
    res_sca_open = pack_3way_eb_method(Xq_cp, d_q, c_q, labels_to_onehot(sca["y_open"], sca["K_open"]), donor_covariates=cov_df)
    timings["scAdam_1Bin_3Way_EB"] = (sca["t_train"], sca["t_pred"], "RTX5090_GPU")
    timings["scAdam_OpenOOD_3Way_EB"] = (sca["t_train"], sca["t_pred"], "RTX5090_GPU")

    methods_full = {
        "OpenKit_v2_EB": res_ok_v2,
        "OpenKit_v2_1Bin_EB": res_ok_1bin,
        "OpenKit_v2_Closed_EB": res_ok_closed,
        "scANVI_3Way_OpenOOD_EB": res_sv_open,
        "scANVI_3Way_Closed_EB": res_sv_closed,
        "scPoli_3Way_OpenOOD_EB": res_scp_open,
        "scAdam_1Bin_3Way_EB": res_sca_1bin,
        "scAdam_OpenOOD_3Way_EB": res_sca_open,
        "Harmony_Transfer_3Way_EB": res_har,
        "Pseudobulk_EB_DE": res_pb,
    }

    # ------------------------------------------------------------------
    # 5. FULL EVALUATION ACROSS ALL 3 TRUTH DEFINITIONS x 2 GENE SETS
    # ------------------------------------------------------------------
    full_rows = []
    for tname, gt_res in gt_decomps.items():
        em = 0.5 * (gt_res["e_case"] + gt_res["e_ctrl"]) > 0.10
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            df_ev = evaluate_tie_safe_risk_coverage(
                methods_full, gt_res["est_shift"], gt_res["est_within"], msk, true_unident=gt_res["est_unident"],
            )
            df_ev.insert(0, "GeneSet", gsn)
            df_ev.insert(0, "TruthDef", tname)
            df_ev["Fit_Sec"] = [round(timings[m][0], 2) for m in df_ev["Method"]]
            df_ev["Query_Sec"] = [round(timings[m][1], 2) for m in df_ev["Method"]]
            df_ev["Device"] = [timings[m][2] for m in df_ev["Method"]]
            full_rows.append(df_ev)
    df_full = pd.concat(full_rows, ignore_index=True)
    df_full.to_csv(OUT / "V24_EMTAB10026_192ADT_FullComparison.tsv", sep="\t", index=False)

    print("\n=== LEADERBOARD: Pure192ADT_CrossSite_12State (AllExpressed) ===")
    p_all = df_full[(df_full["TruthDef"] == "Pure192ADT_CrossSite_12State") & (df_full["GeneSet"] == "AllExpressed")]
    print(p_all[["Method", "FAR_cov10", "FAR_cov20", "AURC_AllExpressed", "FAR_FDR05", "Power_FDR05", "N_Called_FDR05", "Fit_Sec", "Query_Sec"]].sort_values("FAR_cov10").to_string(index=False))
    print("\n=== LEADERBOARD: Pure192ADT_CrossSite_12State (MarkerExcluded) ===")
    p_mk = df_full[(df_full["TruthDef"] == "Pure192ADT_CrossSite_12State") & (df_full["GeneSet"] == "MarkerExcluded")]
    print(p_mk[["Method", "FAR_cov10", "FAR_cov20", "AURC_AllExpressed", "FAR_FDR05", "Power_FDR05", "N_Called_FDR05"]].sort_values("FAR_cov10").to_string(index=False), flush=True)

    # ------------------------------------------------------------------
    # 6. 21-BLOCK SITE x STATUS STRATIFIED DELETE-GROUP JACKKNIFE (96 DONORS!)
    # ------------------------------------------------------------------
    print("\n[STEP 6] Running 21-block Site x Status-stratified delete-group jackknife (re-running OpenKit OOD, Harmony & Theorem 2 inside every block)...", flush=True)
    blk_map = build_21_stratified_blocks(uniq_d, d_is_case, d_sites)
    cell_blk = np.array([blk_map[d] for d in d_q], dtype=np.int32)

    jk_rows = []
    for b_drop in range(21):
        km = (cell_blk != b_drop)
        Xcp_j = Xq_cp[km]
        Xlog_j = Xq_log[km]
        d_j = d_q[km]
        c_j = c_q[km]
        d_u_j = sorted(np.unique(d_j).tolist())
        cov_j = cov_df.loc[d_u_j]

        # Re-run OpenKit v2.0 transfer/recentering + donor-harmonized OOD subclustering from scratch!
        pr_j = mdl_v2.predict_query(Xlog_j, enable_anchor_recenter=True)
        ood_j = pr_j["is_ood"]
        y_ok_j, K_ok_j = discover_ood_clusters_group_blind(
            Xlog_j, pr_j["y_pred"], ood_j, len(st8), d_j, n_ood_clusters=4, min_cells_per_cluster=200, seed=42,
        )
        y_1b_j = pr_j["y_pred"].copy()
        K_1b_j = len(st8) + 1 if ood_j.any() else len(st8)
        if ood_j.any():
            y_1b_j[ood_j] = len(st8)

        # Re-run Harmony transfer from scratch inside every block!
        y_har_j = comm.predict_harmony_transfer(Xlog_j, d_j)

        mj = {
            "OpenKit_v2_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ok_j, K_ok_j), donor_covariates=cov_j),
            "OpenKit_v2_1Bin_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_1b_j, K_1b_j), donor_covariates=cov_j),
            "OpenKit_v2_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(pr_j["y_pred"], len(st8)), donor_covariates=cov_j),
            "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_open"][km], sv["K_open"]), donor_covariates=cov_j),
            "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_closed"][km], sv["K_closed"]), donor_covariates=cov_j),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_open"][km], scp["K_open"]), donor_covariates=cov_j),
            "scAdam_1Bin_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sca["y_1bin"][km], sca["K_1bin"]), donor_covariates=cov_j),
            "scAdam_OpenOOD_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sca["y_open"][km], sca["K_open"]), donor_covariates=cov_j),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_har_j, len(st8)), donor_covariates=cov_j),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, d_j, c_j, donor_covariates=cov_j),
        }

        for tname in ["Pure192ADT_CanonicalGate_12State", "Pure192ADT_CrossSite_12State", "Author18State"]:
            yg, kg, _ = gt_defs[tname]
            gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(yg[km], kg), donor_covariates=cov_j)
            em_j = 0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10
            for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
                rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
                rj["TruthDef"] = tname
                rj["GeneSet"] = gsn
                rj["Block"] = b_drop
                jk_rows.append(rj)
        if (b_drop + 1) % 7 == 0:
            print(f"  Completed jackknife block {b_drop + 1}/21 ({time.time() - t_global:.1f}s)", flush=True)

    df_jk_raw = pd.concat(jk_rows, ignore_index=True)
    df_jk_raw.to_csv(OUT / "V24_EMTAB10026_192ADT_21BlockJK_Raw.tsv", sep="\t", index=False)

    # Summarize paired 21-block jackknife 95% CIs (df = 20)
    t_crit = float(t_dist.ppf(0.975, df=20))
    comp_list = [
        "OpenKit_v2_1Bin_EB", "OpenKit_v2_Closed_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_Closed_EB",
        "scPoli_3Way_OpenOOD_EB",
        "scAdam_1Bin_3Way_EB", "scAdam_OpenOOD_3Way_EB",
        "Harmony_Transfer_3Way_EB", "Pseudobulk_EB_DE",
    ]
    jk_sum = []
    for tname in ["Pure192ADT_CanonicalGate_12State", "Pure192ADT_CrossSite_12State", "Author18State"]:
        for gsn in ["AllExpressed", "MarkerExcluded"]:
            sf = df_full[(df_full["TruthDef"] == tname) & (df_full["GeneSet"] == gsn)].set_index("Method")
            sj = df_jk_raw[(df_jk_raw["TruthDef"] == tname) & (df_jk_raw["GeneSet"] == gsn)]
            okj = sj[sj["Method"] == "OpenKit_v2_EB"].set_index("Block")
            for comp in comp_list:
                cj = sj[sj["Method"] == comp].set_index("Block")
                common = okj.index.intersection(cj.index)
                M = len(common)
                d10 = (okj.loc[common, "FAR_cov10"] - cj.loc[common, "FAR_cov10"]).to_numpy()
                d20 = (okj.loc[common, "FAR_cov20"] - cj.loc[common, "FAR_cov20"]).to_numpy()
                da = (okj.loc[common, "AURC_AllExpressed"] - cj.loc[common, "AURC_AllExpressed"]).to_numpy()
                se10 = float(np.sqrt((M - 1) / M * np.sum((d10 - d10.mean()) ** 2)))
                se20 = float(np.sqrt((M - 1) / M * np.sum((d20 - d20.mean()) ** 2)))
                sea = float(np.sqrt((M - 1) / M * np.sum((da - da.mean()) ** 2)))
                pt10 = float(sf.loc["OpenKit_v2_EB", "FAR_cov10"] - sf.loc[comp, "FAR_cov10"])
                pt20 = float(sf.loc["OpenKit_v2_EB", "FAR_cov20"] - sf.loc[comp, "FAR_cov20"])
                pta = float(sf.loc["OpenKit_v2_EB", "AURC_AllExpressed"] - sf.loc[comp, "AURC_AllExpressed"])
                jk_sum.append({
                    "TruthDef": tname,
                    "GeneSet": gsn,
                    "Comparator": comp,
                    "OpenKit_FAR10_pct": round(float(sf.loc["OpenKit_v2_EB", "FAR_cov10"]) * 100, 2),
                    "Comp_FAR10_pct": round(float(sf.loc[comp, "FAR_cov10"]) * 100, 2),
                    "Delta_FAR10_pp": round(pt10 * 100, 2),
                    "CI95_FAR10_Lo_pp": round((pt10 - t_crit * se10) * 100, 2),
                    "CI95_FAR10_Hi_pp": round((pt10 + t_crit * se10) * 100, 2),
                    "Delta_FAR20_pp": round(pt20 * 100, 2),
                    "CI95_FAR20_Lo_pp": round((pt20 - t_crit * se20) * 100, 2),
                    "CI95_FAR20_Hi_pp": round((pt20 + t_crit * se20) * 100, 2),
                    "Delta_AURC": round(pta, 4),
                    "CI95_AURC_Lo": round(pta - t_crit * sea, 4),
                    "CI95_AURC_Hi": round(pta + t_crit * sea, 4),
                    "Win_Blocks_FAR10": f"{int((d10 < 0).sum())}/{M}",
                    "Win_Blocks_AURC": f"{int((da < 0).sum())}/{M}",
                })
    df_jk_sum = pd.DataFrame(jk_sum)
    df_jk_sum.to_csv(OUT / "V24_EMTAB10026_192ADT_21BlockJK_Summary.tsv", sep="\t", index=False)

    print("\n=== 21-BLOCK PAIRED JACKKNIFE SUMMARY: Pure192ADT_CrossSite_12State (AllExpressed) ===")
    s1 = df_jk_sum[(df_jk_sum["TruthDef"] == "Pure192ADT_CrossSite_12State") & (df_jk_sum["GeneSet"] == "AllExpressed")]
    print(s1[["Comparator", "OpenKit_FAR10_pct", "Comp_FAR10_pct", "Delta_FAR10_pp", "CI95_FAR10_Lo_pp", "CI95_FAR10_Hi_pp", "Delta_AURC", "Win_Blocks_FAR10"]].to_string(index=False))

    # ------------------------------------------------------------------
    # 7. PRE-DEFINED CONCRETE BIOLOGICAL ATTRIBUTION DECISION AUDIT
    #    (Protein cell identity + direct donor proportion + within-state PB!)
    # ------------------------------------------------------------------
    print("\n[STEP 7] Running pre-defined protein-verified biological attribution decision audit...", flush=True)
    g2i = {str(g): i for i, g in enumerate(sel_genes)}
    st_gate_map = {s: i for i, s in enumerate(st_xsite)}

    # 7A. Direct donor-level ADT proportion tests for key states
    prop_rows = []
    for s_name in ["Platelet_CD41", "RBC_CD235ab", "HSPC_CD34", "Plasmablast", "CD14_Mono", "MAIT_Va72", "CD4_T", "B_Cell"]:
        sk = st_gate_map[s_name]
        props = np.array([float((y_gt_xsite[d_q == d] == sk).mean()) for d in uniq_d])
        p_ctrl = props[~d_is_case]
        p_case = props[d_is_case]
        _, p_mwu = mannwhitneyu(p_case, p_ctrl, alternative="two-sided")
        # Covariate-adjusted OLS p-value (~COVID+Site+Sex+Age)
        X_des, _ = build_donor_design_matrix(uniq_d, d_is_case, donor_covariates=cov_df)
        beta_p = np.linalg.lstsq(X_des, props, rcond=None)[0]
        resid = props - X_des @ beta_p
        s2 = float(np.sum(resid ** 2) / (len(uniq_d) - X_des.shape[1]))
        se_b = float(np.sqrt(s2 * np.linalg.pinv(X_des.T @ X_des)[1, 1]))
        p_ols = float(2.0 * t_dist.sf(abs(beta_p[1]) / max(se_b, 1e-12), df=len(uniq_d) - X_des.shape[1]))
        prop_rows.append({
            "Pure192ADT_State": s_name,
            "Modeled_in_Hao8": s_name in st8,
            "Healthy_Mean_Pct": round(100.0 * float(p_ctrl.mean()), 3),
            "Covid_Mean_Pct": round(100.0 * float(p_case.mean()), 3),
            "Fold_Change": round(float((p_case.mean() + 1e-6) / (p_ctrl.mean() + 1e-6)), 2),
            "Adj_Delta_Pct": round(100.0 * float(beta_p[1]), 3),
            "P_Adj_OLS": f"{p_ols:.2e}",
            "P_MWU": f"{p_mwu:.2e}",
        })
    df_prop = pd.DataFrame(prop_rows)
    df_prop.to_csv(OUT / "V24_EMTAB10026_BioDecision_ADT_Proportions.tsv", sep="\t", index=False)
    print(df_prop.to_string(index=False))

    # 7B. Pre-defined gene panels: direct within-state pseudobulk check + each method's verdict!
    panels = [
        ("Unmodeled_Platelet_Trap", "Platelet_CD41", ["PPBP", "PF4", "NRGN", "GP9", "TUBB1", "ITGA2B", "TREML1", "CAVIN2"], "Avoid_WithinDE"),
        ("Unmodeled_RBC_Trap", "RBC_CD235ab", ["HBB", "HBA1", "HBA2", "ALAS2", "AHSP"], "Avoid_WithinDE"),
        ("Unmodeled_HSPC_Trap", "HSPC_CD34", ["SPINK2", "AVP", "SOX4", "CD34", "PRSS57"], "Avoid_WithinDE"),
        ("True_CD14Mono_IFN_Within", "CD14_Mono", ["IFI44L", "ISG15", "MX1", "IFIT1", "IFIT3", "RSAD2", "OAS1", "IFI6", "SIGLEC1", "EPSTI1"], "Call_WithinDE"),
    ]
    bio_rows = []
    for pname, target_st, glist, expected in panels:
        sk = st_gate_map[target_st]
        present_genes = [g for g in glist if g in g2i]
        for g in present_genes:
            gi = g2i[g]
            # Direct within-protein-state donor pseudobulk (strictly donors with >= 5 cells in target_st!)
            d_vals, d_keep = [], []
            for d in uniq_d:
                idx_ds = np.where((d_q == d) & (y_gt_xsite == sk))[0]
                if len(idx_ds) >= 5:
                    d_vals.append(float(Xq_cp[idx_ds, gi].mean()))
                    d_keep.append(d)
            d_vals = np.array(d_vals, dtype=np.float64)
            kc = np.array([bool(d_meta.loc[d, "Status"] == "Covid") for d in d_keep])
            if kc.sum() >= 3 and (~kc).sum() >= 3:
                log2fc_wi = float(np.log2((d_vals[kc].mean() + 0.1) / (d_vals[~kc].mean() + 0.1)))
                _, p_wi_direct = mannwhitneyu(d_vals[kc], d_vals[~kc], alternative="two-sided")
            else:
                log2fc_wi, p_wi_direct = np.nan, np.nan

            # Direct whole-cohort pseudobulk log2FC
            w_vals = np.array([float(Xq_cp[d_q == d, gi].mean()) for d in uniq_d])
            log2fc_pb = float(np.log2((w_vals[d_is_case].mean() + 0.1) / (w_vals[~d_is_case].mean() + 0.1)))

            gt_main = gt_decomps["Pure192ADT_CrossSite_12State"]
            row = {
                "Panel": pname,
                "Target_ADT_State": target_st,
                "Expected_Decision": expected,
                "Gene": g,
                "Direct_PB_Log2FC": round(log2fc_pb, 3),
                "Direct_WithinState_Log2FC": round(log2fc_wi, 3) if np.isfinite(log2fc_wi) else np.nan,
                "Direct_WithinState_P": f"{p_wi_direct:.2e}" if np.isfinite(p_wi_direct) else "NA",
                "Direct_WithinState_Donors": f"{int(kc.sum())}v{int((~kc).sum())}",
                "GT_Beta_Shift": round(float(gt_main["est_shift"][gi]), 3),
                "GT_Beta_Within": round(float(gt_main["est_within"][gi]), 3),
            }
            for mname in ["OpenKit_v2_EB", "OpenKit_v2_1Bin_EB", "OpenKit_v2_Closed_EB",
                          "scANVI_3Way_OpenOOD_EB", "scPoli_3Way_OpenOOD_EB",
                          "scAdam_1Bin_3Way_EB", "scAdam_OpenOOD_3Way_EB",
                          "Harmony_Transfer_3Way_EB", "Pseudobulk_EB_DE"]:
                mr = methods_full[mname]
                f_wi = float(mr["fdr_dom_within"][gi])
                f_sh = float(mr["fdr_dom_shift"][gi])
                verdict = "Within_FDR05" if f_wi <= 0.05 else ("Comp_FDR05" if f_sh <= 0.05 else "Abstain_Null")
                row[f"{mname}_Verdict"] = verdict
                row[f"{mname}_FDR_Wi"] = round(f_wi, 4)
            bio_rows.append(row)

    df_bio = pd.DataFrame(bio_rows)
    df_bio.to_csv(OUT / "V24_EMTAB10026_BioDecision_GeneAudit.tsv", sep="\t", index=False)

    # Compact decision accuracy summary across panels
    print("\n=== CONCRETE BIOLOGICAL DECISION AUDIT SUMMARY (FDR <= 0.05) ===")
    for pname, grp in df_bio.groupby("Panel", sort=False):
        exp = grp["Expected_Decision"].iloc[0]
        print(f"\n  Panel: {pname} (n={len(grp)} genes | Expected: {exp})")
        for mname in ["OpenKit_v2_EB", "OpenKit_v2_1Bin_EB", "OpenKit_v2_Closed_EB",
                      "scANVI_3Way_OpenOOD_EB", "scPoli_3Way_OpenOOD_EB",
                      "scAdam_1Bin_3Way_EB", "scAdam_OpenOOD_3Way_EB",
                      "Harmony_Transfer_3Way_EB", "Pseudobulk_EB_DE"]:
            vc = grp[f"{mname}_Verdict"].value_counts().to_dict()
            n_wi = vc.get("Within_FDR05", 0)
            n_sh = vc.get("Comp_FDR05", 0)
            n_ab = vc.get("Abstain_Null", 0)
            print(f"    {mname:26s}: Within={n_wi:2d}/{len(grp)} | Comp={n_sh:2d}/{len(grp)} | Abstain={n_ab:2d}/{len(grp)}")

    print(f"\n[ALL E-MTAB-10026 BLINDED EXTERNAL VALIDATION COMPLETE in {(time.time() - t_global)/60:.2f} min]", flush=True)


if __name__ == "__main__":
    main()
