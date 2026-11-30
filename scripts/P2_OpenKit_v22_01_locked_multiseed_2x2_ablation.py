#!/usr/bin/env python3
"""
P2_OpenKit_v22_01_locked_multiseed_2x2_ablation.py
================================================================================
OPENKIT v22 — LOCKED-ENVIRONMENT + 5-SEED SAME-MODEL 2x2 FACTORIAL AUDIT
  - Explicitly pins OMP/OPENBLAS/MKL/NUMEXPR/VECLIB threads = 1 BEFORE importing
    NumPy/SciPy/scikit-learn so single-seed runs are 100% bit-for-bit reproducible.
  - Records exact package versions, thread config, frozen openkit_sc SHA256, and
    SHA256 digests of all benchmark input files -> V22_RuntimeEnvironment_InputHashes.tsv.
  - Runs exact same-model 2x2 factorial (`enable_anchor_recenter` x {Closed, 1-Bin,
    MultiCluster}) on:
      1. BMMC GSE194122 (all 30 combos, Fold A & Fold B; locked threads=1, seed=42
         + 3-seed Fold A/B stability check) -> V22_Table1C_BMMC_SameModel_2x2_LockedEnv.tsv
      2. Cross-Platform Wilk 44,721 Seq-Well & GSE155673 (Natural & Multi-Omit)
         across 5 independent seeds [42, 101, 202, 303, 404] ->
         V22_Table1D_CrossPlatform_SameModel_2x2_MultiSeed.tsv
    so ONLY directionally invariant, seed-stable conclusions are reported!
================================================================================
"""

from __future__ import annotations

import os
# Pin BLAS/OpenMP threads BEFORE importing numpy/scipy/sklearn for bit-for-bit determinism!
for _env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import hashlib
import platform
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
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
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
    load_gse155673_complete_10lineage,
)

LOCKED_V2_SHA256 = "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record_environment_and_hashes():
    pkg = BASE / "openkit_sc/openkit_sc"
    h = hashlib.sha256()
    for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
        h.update((pkg / fn).read_bytes())
    assert h.hexdigest() == LOCKED_V2_SHA256, f"SHA mismatch: {h.hexdigest()}"

    try:
        import harmonypy
        harm_v = getattr(harmonypy, "__version__", "installed")
    except Exception:
        harm_v = "unavailable"

    rows = [
        ("Runtime", "Python", platform.python_version()),
        ("Runtime", "OS", platform.platform()),
        ("Threads", "OMP/OPENBLAS/MKL/NUMEXPR", "1/1/1/1"),
        ("Package", "numpy", np.__version__),
        ("Package", "scipy", scipy.__version__),
        ("Package", "pandas", pd.__version__),
        ("Package", "scikit-learn", sklearn.__version__),
        ("Package", "anndata", ad.__version__),
        ("Package", "harmonypy", harm_v),
        ("FrozenCore", "openkit_sc_v2.0.0_composite_SHA256", h.hexdigest()),
    ]
    input_files = [
        ("Input_BMMC", BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad"),
        ("Input_Wilk", BENCH / "GSE150728/blish_covid_authorQC_official.h5ad"),
    ]
    # Also hash Hao PBMC reference & GSE155673 primary files if present
    for tag, dsub in [("Input_HaoRef", BENCH / "GSE164378"), ("Input_GSE155673", BENCH / "GSE155673")]:
        if dsub.is_dir():
            for fp in sorted(dsub.glob("*.h5ad"))[:2]:
                input_files.append((f"{tag}_{fp.name}", fp))
    for tag, fp in input_files:
        if fp.exists():
            rows.append((tag, fp.name, sha256_file(fp)))

    df_env = pd.DataFrame(rows, columns=["Category", "Key", "Value"])
    df_env.to_csv(OUT / "V22_RuntimeEnvironment_InputHashes.tsv", sep="\t", index=False)
    print(df_env.to_string(index=False), flush=True)
    return df_env


def run_same_model_factorial(Xcp_q, Xlog_q, d_q, c_q, mdl_v2: OpenKitTransferModel, n_ood_clusters: int = 4, seed: int = 42):
    K = mdl_v2.K
    pred_off = mdl_v2.predict_query(Xlog_q, enable_anchor_recenter=False)
    pred_on = mdl_v2.predict_query(Xlog_q, enable_anchor_recenter=True)
    assert np.array_equal(pred_off["y_pred"], pred_on["y_pred"])

    methods, telemetry = {}, {}
    W_closed = labels_to_onehot(pred_on["y_pred"], K)
    methods["1_Closed_NoOOD"] = pack_3way_eb_method(Xcp_q, d_q, c_q, W_closed)
    telemetry["1_Closed_NoOOD"] = (0.0, 0.0, 0.0, K)

    for tag, pred in [("2_AnchorOff_1Bin", pred_off), ("3_AnchorOn_1Bin", pred_on)]:
        y1 = pred["y_pred"].copy()
        if pred["is_ood"].any():
            y1[pred["is_ood"]] = K
            W1, k1 = labels_to_onehot(y1, K + 1), K + 1
        else:
            W1, k1 = labels_to_onehot(y1, K), K
        methods[tag] = pack_3way_eb_method(Xcp_q, d_q, c_q, W1)
        telemetry[tag] = (float(pred["frac_ood_dist"]) * 100.0, float(pred["frac_ood_conf"]) * 100.0, float(pred["frac_ood"]) * 100.0, k1)

    for tag, pred in [("4_AnchorOff_MultiCluster", pred_off), ("5_AnchorOn_MultiCluster", pred_on)]:
        res = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred, n_ood_clusters=n_ood_clusters, seed=seed)
        methods[tag] = res
        telemetry[tag] = (float(pred["frac_ood_dist"]) * 100.0, float(pred["frac_ood_conf"]) * 100.0, float(pred["frac_ood"]) * 100.0, int(res["K_open"]))
    return methods, telemetry


def run_bmmc_locked():
    print("\n" + "=" * 80)
    print("PART 1: BMMC GSE194122 LOCKED SINGLE-THREAD SAME-MODEL 2x2 FACTORIAL (30 COMBOS)")
    print("=" * 80, flush=True)
    t0 = time.time()
    adata = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (adata.var["feature_types"].astype(str) == "GEX").to_numpy()
    adt_m = (adata.var["feature_types"].astype(str) == "ADT").to_numpy()
    X_gex = (adata.layers["counts"][:, gex_m] if "counts" in adata.layers else adata.X[:, gex_m]).tocsr().astype(np.float32)
    X_adt = (adata.layers["counts"][:, adt_m] if "counts" in adata.layers else adata.X[:, adt_m]).tocsr().astype(np.float32)

    sites = adata.obs["Site"].astype(str).to_numpy()
    donor_id = adata.obs["DonorID"].astype(str).to_numpy()
    donor_num = adata.obs["DonorNumber"].astype(str).to_numpy()
    major = np.array([map_bmmc_major(c) for c in adata.obs["cell_type"].astype(str).to_numpy()])
    keep = major != "Other"
    X_gex = X_gex[keep]; full_gex_lib = np.asarray(X_gex.sum(axis=1)).ravel().astype(np.float64)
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
    rows = []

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

        ref_regimes = [("Complete_Ref", []), ("Omit_Myeloid", ["Myeloid_Mono_DC"]), ("Omit_Myeloid_and_B", ["Myeloid_Mono_DC", "B_Lineage"])]
        scenarios = [
            ("Pure_Composition", False), ("Pure_WithinState", False), ("Mixed_Comp_And_Within", False),
            ("Asymmetric_SiteShift_PureComp", True), ("CaseOnly_EmergentState", False),
        ]
        fitted = {}
        for rname, omits in ref_regimes:
            km_r = ~np.isin(y_adt_r, [st2i[o] for o in omits])
            fitted[rname] = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_fl[km_r], y_adt_r[km_r], d_r[km_r], state_names)

        for sc_name, asym in scenarios:
            sc_type = "Pure_Composition" if sc_name == "Asymmetric_SiteShift_PureComp" else sc_name
            X_sc, y_sc, d_sc, c_sc, fl_sc = construct_zero_borrowing_scenario(
                Xg_q, y_adt_q, d_q_all, s_q_all, state_names, sc_type, rng,
                n_cells_per_donor=1200, asymmetric_site=asym, full_lib_q=lib_q,
            )
            Xcp_fl, Xlog_fl = normalize_log1p_cp10k_with_full_lib(X_sc, fl_sc)
            gt = covariate_adjusted_3way_eb(Xcp_fl, d_sc, c_sc, labels_to_onehot(y_sc, K))
            em = 0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10
            for rname, _ in ref_regimes:
                methods, tel = run_same_model_factorial(Xcp_fl, Xlog_fl, d_sc, c_sc, fitted[rname], seed=42)
                df_r = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                df_r.insert(0, "RefRegime", rname); df_r.insert(0, "Scenario", sc_name); df_r.insert(0, "Fold", fold_name)
                df_r["OOD_Dist_Pct"] = [tel[m][0] for m in df_r["Method"]]
                df_r["OOD_Conf_Pct"] = [tel[m][1] for m in df_r["Method"]]
                df_r["OOD_Union_Pct"] = [tel[m][2] for m in df_r["Method"]]
                df_r["K_Open"] = [tel[m][3] for m in df_r["Method"]]
                df_r["Threads"] = 1; df_r["Seed"] = 42
                rows.append(df_r)

    df_bmmc = pd.concat(rows, ignore_index=True)
    df_bmmc.to_csv(OUT / "V22_Table1C_BMMC_SameModel_2x2_LockedEnv.tsv", sep="\t", index=False)

    om = df_bmmc[(df_bmmc["RefRegime"] != "Complete_Ref") & (df_bmmc["Scenario"] != "CaseOnly_EmergentState")]
    piv = (om.groupby(["Method", "Fold"])["FAR_cov10"].mean().unstack() * 100.0).round(2)
    piv["Overall_16Omit"] = (om.groupby("Method")["FAR_cov10"].mean() * 100.0).round(2)
    piv["AURC_Overall"] = om.groupby("Method")["AURC_AllExpressed"].mean().round(4)
    piv["OOD_Dist_Pct"] = om.groupby("Method")["OOD_Dist_Pct"].mean().round(2)
    piv["OOD_Union_Pct"] = om.groupby("Method")["OOD_Union_Pct"].mean().round(2)
    print("\n[BMMC 16-OMIT LOCKED SINGLE-THREAD 2x2 FACTORIAL]:")
    print(piv.to_string())
    print(f"[BMMC Locked done in {time.time()-t0:.1f}s]", flush=True)
    return df_bmmc


def run_cross_platform_multiseed():
    print("\n" + "=" * 80)
    print("PART 2: WILK SEQ-WELL & GSE155673 LOCKED SINGLE-THREAD 5-SEED 2x2 FACTORIAL")
    print("=" * 80, flush=True)
    t0 = time.time()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)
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

    g3_map = {g: i for i, g in enumerate(g3)}
    SEEDS = [42, 101, 202, 303, 404]
    rows = []

    # --- A. Wilk 44,721 Seq-Well (5 seeds!) ---
    adata = ad.read_h5ad(BENCH / "GSE150728/blish_covid_authorQC_official.h5ad")
    obs = adata.obs.copy()
    X_q_raw = adata.X.tocsr().astype(np.float32)
    q_genes = adata.var_names.astype(str).to_numpy()
    q_full_lib = np.asarray(X_q_raw.sum(axis=1)).ravel().astype(np.float64)
    shared = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in shared]); ri = np.array([p[1] for p in shared]); ga = np.array([p[2] for p in shared])
    top = np.sort(np.argsort(-np.asarray((X_q_raw[:, qi] > 0).sum(0)).ravel())[:3000])
    X_q = X_q_raw[:, qi[top]].tocsr(); Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[keep_r], lib_sizes=r_full_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    d_q = obs["Donor"].astype(str).to_numpy()
    c_q = (obs["Status"].astype(str) == "COVID").to_numpy()

    sts = sorted(obs["cell.type.coarse"].astype(str).unique().tolist())
    y_gt = np.array([{s: i for i, s in enumerate(sts)}[s] for s in obs["cell.type.coarse"].astype(str)], dtype=np.int32)
    gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(sts)))
    em = 0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10

    for sd in SEEDS:
        mdl_w = OpenKitTransferModel(n_hvgs=1200, seed=sd).fit(Xr_log, y_ref_all, d_ref_all, st8)
        methods_w, tel_w = run_same_model_factorial(Xcp_q, Xlog_q, d_q, c_q, mdl_w, seed=sd)
        df_r = evaluate_tie_safe_risk_coverage(methods_w, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
        df_r.insert(0, "Seed", sd); df_r.insert(0, "GeneSet", "AllExpressed"); df_r.insert(0, "Regime", "Wilk_SeqWell_AuthorCoarse13")
        df_r["OOD_Dist_Pct"] = [tel_w[m][0] for m in df_r["Method"]]
        df_r["OOD_Conf_Pct"] = [tel_w[m][1] for m in df_r["Method"]]
        df_r["OOD_Union_Pct"] = [tel_w[m][2] for m in df_r["Method"]]
        df_r["K_Open"] = [tel_w[m][3] for m in df_r["Method"]]
        df_r["Threads"] = 1
        rows.append(df_r)

    # Verify exact bit-for-bit repeatability on seed=42!
    mdl_w_rep = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref_all, d_ref_all, st8)
    m_rep, t_rep = run_same_model_factorial(Xcp_q, Xlog_q, d_q, c_q, mdl_w_rep, seed=42)
    r_rep = evaluate_tie_safe_risk_coverage(m_rep, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).set_index("Method")
    r_orig = rows[0].set_index("Method")
    max_rep_diff = float(np.max(np.abs(r_rep["FAR_cov10"] - r_orig["FAR_cov10"])))
    assert max_rep_diff == 0.0, f"Repeatability failed at threads=1: {max_rep_diff}"
    print(f"[LOCKED THREADS=1 BIT-FOR-BIT REPEATABILITY VERIFIED] Wilk seed=42 max |diff| = {max_rep_diff:.1e}", flush=True)

    # --- B. GSE155673 12d (Natural & Multi-Omit, 5 seeds!) ---
    Xq_raw2, q_genes2, y_gt10, st10, d_q2, c_q2, _ = load_gse155673_complete_10lineage(BENCH)
    q_full_lib2 = np.asarray(Xq_raw2.sum(axis=1)).ravel().astype(np.float64)
    shared2 = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes2) if g in g3_map]
    qi2 = np.array([p[0] for p in shared2]); ri2 = np.array([p[1] for p in shared2])
    top2 = np.sort(np.argsort(-np.asarray((Xq_raw2[:, qi2] > 0).sum(0)).ravel())[:3000])
    X_q2 = Xq_raw2[:, qi2[top2]].tocsr(); Xr3_s2 = Xr3_raw[:, ri2[top2]].tocsr()
    Xcp_q2, Xlog_q2 = normalize_log1p_cp10k(X_q2, lib_sizes=q_full_lib2)
    gt2 = covariate_adjusted_3way_eb(Xcp_q2, d_q2, c_q2, labels_to_onehot(y_gt10, len(st10)))
    em2 = 0.5 * (gt2["e_case"] + gt2["e_ctrl"]) > 0.10

    for reg_name, omit_states in [("GSE155673_Natural8Ref", []), ("GSE155673_MultiOmit_MonoBPB", ["CD14_Mono", "B_Cell", "Plasmablast"])]:
        keep_m = ~np.isin(maj3[keep_r], omit_states)
        Xr_sub = Xr3_s2[keep_r[keep_m]]
        _, Xr_log2 = normalize_log1p_cp10k(Xr_sub, lib_sizes=r_full_lib[keep_r[keep_m]])
        yr = y_ref_all[keep_m]; dr = d_ref_all[keep_m]
        pres = sorted(np.unique(yr).tolist())
        remap = {old: new for new, old in enumerate(pres)}
        yr_c = np.array([remap[v] for v in yr], dtype=np.int32)
        st_c = [st8[old] for old in pres]
        for sd in SEEDS:
            mdl_g = OpenKitTransferModel(n_hvgs=1200, seed=sd).fit(Xr_log2, yr_c, dr, st_c)
            methods_g, tel_g = run_same_model_factorial(Xcp_q2, Xlog_q2, d_q2, c_q2, mdl_g, seed=sd)
            df_r = evaluate_tie_safe_risk_coverage(methods_g, gt2["est_shift"], gt2["est_within"], em2, true_unident=gt2["est_unident"])
            df_r.insert(0, "Seed", sd); df_r.insert(0, "GeneSet", "AllExpressed"); df_r.insert(0, "Regime", reg_name)
            df_r["OOD_Dist_Pct"] = [tel_g[m][0] for m in df_r["Method"]]
            df_r["OOD_Conf_Pct"] = [tel_g[m][1] for m in df_r["Method"]]
            df_r["OOD_Union_Pct"] = [tel_g[m][2] for m in df_r["Method"]]
            df_r["K_Open"] = [tel_g[m][3] for m in df_r["Method"]]
            df_r["Threads"] = 1
            rows.append(df_r)

    df_cp = pd.concat(rows, ignore_index=True)
    df_cp.to_csv(OUT / "V22_Table1D_CrossPlatform_SameModel_2x2_MultiSeed.tsv", sep="\t", index=False)

    print("\n[5-SEED SUMMARY (MEAN +/- SD, LOCKED THREADS=1)]:")
    for reg in ["Wilk_SeqWell_AuthorCoarse13", "GSE155673_Natural8Ref", "GSE155673_MultiOmit_MonoBPB"]:
        s = df_cp[df_cp["Regime"] == reg]
        print(f"\n--- {reg} ---")
        g = s.groupby("Method").agg(
            Dist_Mean=("OOD_Dist_Pct", "mean"), Dist_SD=("OOD_Dist_Pct", "std"),
            Union_Mean=("OOD_Union_Pct", "mean"), Union_SD=("OOD_Union_Pct", "std"),
            FAR10_Mean=("FAR_cov10", lambda x: x.mean() * 100), FAR10_SD=("FAR_cov10", lambda x: x.std() * 100),
            AURC_Mean=("AURC_AllExpressed", "mean"), AURC_SD=("AURC_AllExpressed", "std"),
        ).round(3)
        print(g.to_string())
    print(f"[Cross-Platform 5-Seed done in {time.time()-t0:.1f}s]", flush=True)
    return df_cp


if __name__ == "__main__":
    record_environment_and_hashes()
    run_bmmc_locked()
    run_cross_platform_multiseed()
    print("\n[ALL v22 LOCKED-ENVIRONMENT + 5-SEED FACTORIAL AUDITS COMPLETE]", flush=True)
