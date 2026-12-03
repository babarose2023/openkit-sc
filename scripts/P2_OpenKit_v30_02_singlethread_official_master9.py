#!/usr/bin/env python3
"""
P2_OpenKit_v30_02_singlethread_official_master9.py
================================================================================
UNIFIED SINGLE-THREAD (OMP/OPENBLAS/MKL/NUMEXPR = 1/1/1/1) SINGLE-SOURCE-OF-TRUTH
(SSOT) MASTER BENCHMARK WITH OFFICIAL SingleR 0.5.0 & OFFICIAL CellTypist 1.7.1!

Resolves P1-01 (replaces Spearman/LogReg proxies with official BiocPy SingleR 0.5.0
and official CellTypist 1.7.1 majority_voting=True; transparently names Soft-kMeans-Nbhd)
and P1-05 (eliminates ALL multithreaded vs single-thread BLAS discrepancies across
Table 2, Table 3, Figs. 1C-D, 2C-E, 3D, 4A-D, 6A-B, and Figs. S1-S2!).

Checkpoints each cohort TSV under results/v30_official_ssot/ so the run is fast,
transparent, and fully auditable.
================================================================================
"""

from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import ctypes
import gc

def _trim_mem():
    gc.collect()
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception:
        pass
import gzip
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
PROSP = BASE / "data/prospective_v2"
DEV16 = BASE / "results/v16_openkit_v2_dev"
PROSP16 = BASE / "results/v16_openkit_v2_prospective"
V17 = BASE / "results/v17_sprint_audit"
OUT = BASE / "results/v30_official_ssot"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))
sys.path.append("/home/zhangjiang/storage/.envs/openkit_official_bench")
sys.path.append("/home/zhangjiang/storage/.envs/openkit_v2_ext")

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
from scipy.stats import t as t_dist, wilcoxon
from sklearn.linear_model import LogisticRegression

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
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import (
    construct_zero_borrowing_scenario,
    map_bmmc_major,
    normalize_log1p_cp10k_with_full_lib,
)
from P2_OpenKit_v12_02_gpu_scpoli_matched3way_benchmark import (
    COVID_DONOR_META,
    load_gse155673_complete_10lineage,
)
from P2_OpenKit_v16_02_prospective_unseen_cohorts import load_cellxgene_raw_counts
from P2_OpenKit_v17_00_ablation_and_scpoli_10_20_cis import pack_2way_eb_method


def _norm_adt_clr_z(X_adt: np.ndarray, iso_cols: list[int] | None = None) -> np.ndarray:
    L = np.log1p(np.asarray(X_adt, dtype=np.float64))
    A = L - L[:, iso_cols].mean(axis=1, keepdims=True) if iso_cols else L - L.mean(axis=1, keepdims=True)
    med = np.median(A, axis=0, keepdims=True)
    iqr = np.maximum(np.percentile(A, 90, axis=0, keepdims=True) - np.percentile(A, 10, axis=0, keepdims=True), 0.5)
    return np.clip((A - med) / iqr, -6.0, 8.0)


def run_all_cpu_official(
    Xcp_q, Xlog_q, d_q, c_q, mdl_v2: OpenKitTransferModel, comm: CommunityTransferSuite,
    leg_mdl=None, donor_covariates=None, n_ood_clusters=4, seed=42,
):
    """Runs OpenKit + ALL 9 CPU comparators using OFFICIAL SingleR 0.5.0 & OFFICIAL CellTypist 1.7.1."""
    K = mdl_v2.K
    pred_v2 = mdl_v2.predict_query(Xlog_q)
    out = {}

    out["OpenKit_v2_EB"] = run_openkit_v2(
        Xcp_q, Xlog_q, d_q, c_q, pred_v2,
        donor_covariates=donor_covariates, n_ood_clusters=n_ood_clusters, seed=seed,
    )

    y_1bin = pred_v2["y_pred"].copy()
    if pred_v2["is_ood"].any():
        y_1bin[pred_v2["is_ood"]] = K
        W_1bin = labels_to_onehot(y_1bin, K + 1)
    else:
        W_1bin = labels_to_onehot(y_1bin, K)
    out["Simple_1Bin_Unk_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, W_1bin, donor_covariates=donor_covariates)

    y_har = comm.predict_harmony_transfer(Xlog_q, d_q)
    y_ing = comm.predict_scanpy_ingest(Xlog_q)
    y_sr = comm.predict_singler_official(Xlog_q)
    y_ct = comm.predict_celltypist_official(Xlog_q, majority_voting=True)
    y_hlr = np.argmax(pred_v2["geom_probs"]["logreg_ref_pca"], axis=1).astype(np.int32)

    out["Harmony_Transfer_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_har, K), donor_covariates=donor_covariates)
    out["Scanpy_Ingest_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ing, K), donor_covariates=donor_covariates)
    out["SingleR_Official_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr, K), donor_covariates=donor_covariates)
    out["CellTypist_Official_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct, K), donor_covariates=donor_covariates)
    out["Hard_LogReg_3Way_EB"] = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_hlr, K), donor_covariates=donor_covariates)
    out["Soft_kMeans_Nbhd_DE"] = run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, donor_covariates=donor_covariates, seed=seed)
    out["Pseudobulk_EB_DE"] = run_pseudobulk_eb_de(Xcp_q, d_q, c_q, donor_covariates=donor_covariates)

    if leg_mdl is not None:
        pred_v1 = leg_mdl.predict_query(Xlog_q, alpha=0.10)
        _, ok_v1 = run_openkit_v1_legacy(Xcp_q, Xlog_q, d_q, c_q, pred_v1, n_ood_clusters=n_ood_clusters, n_boot=50, seed=seed)
        out["OpenKit_v1_Legacy"] = ok_v1

    preds = {"y_har": y_har, "y_ing": y_ing, "y_sr": y_sr, "y_ct": y_ct, "y_hlr": y_hlr, "y_1bin": y_1bin, "pred_v2": pred_v2}
    return out, preds


def summarize_jk_10_20(full_df: pd.DataFrame, jk_raw: pd.DataFrame, comparators: list[str], n_blocks: int, cohort_tag: str) -> pd.DataFrame:
    t_crit = float(t_dist.ppf(0.975, df=n_blocks - 1))
    rows = []
    for gsn in ["AllExpressed", "MarkerExcluded"]:
        sf = full_df[full_df["GeneSet"] == gsn].set_index("Method")
        sj = jk_raw[jk_raw["GeneSet"] == gsn]
        if "OpenKit_v2_EB" not in sf.index:
            continue
        ok_j = sj[sj["Method"] == "OpenKit_v2_EB"].set_index("Block")
        for comp in comparators:
            if comp not in sf.index:
                continue
            cj = sj[sj["Method"] == comp].set_index("Block")
            da = (ok_j["AURC_AllExpressed"] - cj["AURC_AllExpressed"]).to_numpy()
            d10 = (ok_j["FAR_cov10"] - cj["FAR_cov10"]).to_numpy()
            d20 = (ok_j["FAR_cov20"] - cj["FAR_cov20"]).to_numpy()
            se_a = float(np.sqrt((n_blocks - 1) / n_blocks * np.sum((da - da.mean()) ** 2)))
            se_10 = float(np.sqrt((n_blocks - 1) / n_blocks * np.sum((d10 - d10.mean()) ** 2)))
            se_20 = float(np.sqrt((n_blocks - 1) / n_blocks * np.sum((d20 - d20.mean()) ** 2)))
            pta = float(sf.loc["OpenKit_v2_EB", "AURC_AllExpressed"] - sf.loc[comp, "AURC_AllExpressed"])
            pt10 = float(sf.loc["OpenKit_v2_EB", "FAR_cov10"] - sf.loc[comp, "FAR_cov10"])
            pt20 = float(sf.loc["OpenKit_v2_EB", "FAR_cov20"] - sf.loc[comp, "FAR_cov20"])
            rows.append({
                "Cohort": cohort_tag, "GeneSet": gsn, "Comparator": comp, "N_Blocks": n_blocks,
                "Full_Delta_FAR10_pp": round(pt10 * 100, 2),
                "CI95_FAR10_Lo_pp": round((pt10 - t_crit * se_10) * 100, 2),
                "CI95_FAR10_Hi_pp": round((pt10 + t_crit * se_10) * 100, 2),
                "Full_Delta_FAR20_pp": round(pt20 * 100, 2),
                "CI95_FAR20_Lo_pp": round((pt20 - t_crit * se_20) * 100, 2),
                "CI95_FAR20_Hi_pp": round((pt20 + t_crit * se_20) * 100, 2),
                "Full_Delta_AURC": round(pta, 4),
                "CI95_AURC_Lo": round(pta - t_crit * se_a, 4),
                "CI95_AURC_Hi": round(pta + t_crit * se_a, 4),
                "Win_Subsets_AURC": f"{int((da < 0).sum())}/{n_blocks}",
            })
    return pd.DataFrame(rows)


# ==============================================================================
# 1. BMMC 30-COMBO + 2-WAY VS 3-WAY (FIG 1C, FIG 2C-E, TABLE 3)
# ==============================================================================

def run_bmmc_ssot():
    p_out = OUT / "V30_BMMC_30Combos_SingleThread_Official.tsv"
    p_2w = OUT / "V30_BMMC_2Way_vs_3Way_Emerg4_SingleThread_Official.tsv"
    if p_out.exists() and p_2w.exists():
        print("[SKIP cached] BMMC 30 combos", flush=True)
        return pd.read_csv(p_out, sep="\t")
    print("\n=== 1. BMMC 30-COMBO SINGLE-THREAD SSOT (Official SingleR 0.5.0 & CellTypist 1.7.1) ===", flush=True)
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
    X_gex = X_gex[keep]; full_lib = np.asarray(X_gex.sum(1)).ravel().astype(np.float64)
    X_adt_raw = X_adt[keep].toarray().astype(np.float32)
    major, sites, donor_id, donor_num = major[keep], sites[keep], donor_id[keep], donor_num[keep]
    state_names = sorted(np.unique(major).tolist())
    st2i = {s: i for i, s in enumerate(state_names)}
    y_author = np.array([st2i[s] for s in major], dtype=np.int32)
    K = len(state_names)
    la = np.log1p(X_adt_raw)
    adt_clr = la - la.mean(axis=1, keepdims=True)
    del adata, X_adt, X_adt_raw; gc.collect()

    folds = [
        ("FoldA_TestD6toD9", np.isin(sites, ["site1", "site2"]), np.isin(sites, ["site3", "site4"]) & (donor_num != "donor1")),
        ("FoldB_TestD2toD5", np.isin(sites, ["site3", "site4"]), np.isin(sites, ["site1", "site2"]) & (donor_num != "donor1")),
    ]
    rng = np.random.default_rng(2026)
    rows_30, rows_2w = [], []

    for fold_name, ref_m, q_m in folds:
        nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
        keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
        Xg_r, Xg_q = X_gex[ref_m][:, keep_g].tocsr(), X_gex[q_m][:, keep_g].tocsr()
        lib_r, lib_q = full_lib[ref_m], full_lib[q_m]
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
                methods, preds = run_all_cpu_official(Xcp_fl, Xlog_fl, d_sc, c_sc, mdl_v2, comm, leg_mdl=leg, seed=42)
                df_r = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                df_r.insert(0, "RefRegime", rname); df_r.insert(0, "Scenario", sc_name); df_r.insert(0, "Fold", fold_name)
                rows_30.append(df_r)

                if sc_name == "CaseOnly_EmergentState" and rname != "Complete_Ref":
                    # Matched 2-Way vs 3-Way comparison for Fig. 1C!
                    ok = methods["OpenKit_v2_EB"]
                    W_map = {
                        "OpenKit": labels_to_onehot(ok["y_open"], ok["K_open"]),
                        "Scanpy": labels_to_onehot(preds["y_ing"], K),
                        "CellTypist": labels_to_onehot(preds["y_ct"], K),
                        "Harmony": labels_to_onehot(preds["y_har"], K),
                        "Simple_1Bin": labels_to_onehot(preds["y_1bin"], int(preds["y_1bin"].max()) + 1),
                        "SingleR": labels_to_onehot(preds["y_sr"], K),
                        "Hard_LogReg": labels_to_onehot(preds["y_hlr"], K),
                    }
                    m23 = {}
                    for aname, W_a in W_map.items():
                        m23[f"{aname}_2Way"] = pack_2way_eb_method(Xcp_fl, d_sc, c_sc, W_a)
                        m23[f"{aname}_3Way"] = pack_3way_eb_method(Xcp_fl, d_sc, c_sc, W_a)
                    e23 = evaluate_tie_safe_risk_coverage(m23, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                    e23.insert(0, "RefRegime", rname); e23.insert(0, "Fold", fold_name)
                    rows_2w.append(e23)
            print(f"  [BMMC {fold_name} {sc_name} done]", flush=True)

    df_b = pd.concat(rows_30, ignore_index=True)
    df_b.to_csv(p_out, sep="\t", index=False)
    df_2 = pd.concat(rows_2w, ignore_index=True)
    df_2.to_csv(p_2w, sep="\t", index=False)
    print(f"[BMMC SSOT DONE in {time.time()-t0:.1f}s]", flush=True)
    return df_b


# ==============================================================================
# 2. WILK 13d + GSE155673 12d + PURE 39-ADT
# ==============================================================================

def run_wilk_and_gse155673_ssot(Xr3_raw, g3, m3):
    if all((OUT / f).exists() for f in [
        "V30_Wilk13d_SingleThread_Official.tsv",
        "V30_Wilk13d_JK_SingleThread_Official.tsv",
        "V30_GSE155673_12d_SingleThread_Official.tsv",
        "V30_GSE155673_12d_JK_SingleThread_Official.tsv",
        "V30_GSE155673_Pure39ADT_SingleThread_Official.tsv",
    ]):
        print("[SKIP cached] Wilk 13d + GSE155673 + Pure 39-ADT", flush=True)
        return
    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    y_ref = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref = m3["donor"].iloc[keep_r].astype(str).to_numpy()
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}

    # --- 2A. Wilk Seq-Well 13d ---
    p_w = OUT / "V30_Wilk13d_SingleThread_Official.tsv"
    if not p_w.exists():
        print("\n=== 2A. WILK SEQ-WELL 13d SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        ad_w = ad.read_h5ad(BENCH / "GSE150728/blish_covid_authorQC_official.h5ad")
        X_w_raw = ad_w.layers["counts"].tocsr().astype(np.float32) if "counts" in ad_w.layers else ad_w.X.tocsr().astype(np.float32)
        w_genes = ad_w.var_names.astype(str).to_numpy()
        obs = ad_w.obs.copy()
        w_lib = np.asarray(X_w_raw.sum(1)).ravel().astype(np.float64)
        sh = [(iq, g3_map[g], g) for iq, g in enumerate(w_genes) if g in g3_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
        top = np.sort(np.argsort(-np.asarray((X_w_raw[:, qi] > 0).sum(0)).ravel())[:3000])
        shared_genes = ga[top]
        X_q = X_w_raw[:, qi[top]].tocsr(); Xr_s = Xr3_raw[keep_r][:, ri[top]].tocsr()
        mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in shared_genes])
        d_q = obs["Donor"].astype(str).to_numpy()
        c_q = (obs["Status"].astype(str) == "COVID").to_numpy()
        _, Xr_log = normalize_log1p_cp10k(Xr_s, lib_sizes=r_full_lib[keep_r])
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=w_lib)
        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
        methods, preds = run_all_cpu_official(Xcp_q, Xlog_q, d_q, c_q, mdl_v2, comm, leg_mdl=leg_mdl, seed=42)

        rows_w = []
        gt13_info = None
        for col, tag in [("cell.type.coarse", "AuthorCoarse13"), ("cell.type.fine", "AuthorFine20")]:
            sts = sorted(obs[col].astype(str).unique().tolist())
            y_gt = np.array([{s: i for i, s in enumerate(sts)}[s] for s in obs[col].astype(str)], dtype=np.int32)
            gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(sts)))
            if tag == "AuthorCoarse13":
                gt13_info = (y_gt, len(sts))
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
            for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
                dr = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
                dr.insert(0, "GeneSet", gsn); dr.insert(0, "AuthorTruth", tag)
                rows_w.append(dr)
        df_w = pd.concat(rows_w, ignore_index=True)
        df_w.to_csv(p_w, sep="\t", index=False)

        # Symmetric 13-donor LOO jackknife (OpenKit, Harmony, Official CellTypist re-run per block; cell-wise Scanpy/SingleR)
        y_gt13, K13 = gt13_info
        uniq_d = sorted(np.unique(d_q).tolist())
        jk_rows = []
        for bi, drop_d in enumerate(uniq_d):
            km = d_q != drop_d
            Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt13[km]
            gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, K13))
            em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
            mj = {
                "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, mdl_v2.predict_query(Xlog_j), seed=42),
                "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), len(st8))),
                "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(preds["y_ing"][km], len(st8))),
                "SingleR_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(preds["y_sr"][km], len(st8))),
                "CellTypist_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_celltypist_official(Xlog_j, majority_voting=True), len(st8))),
                "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, d_j, c_j),
            }
            for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
                rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
                rj["Block"] = bi; rj["GeneSet"] = gsn
                jk_rows.append(rj)
        df_jk_w = summarize_jk_10_20(
            df_w[df_w["AuthorTruth"] == "AuthorCoarse13"], pd.concat(jk_rows, ignore_index=True),
            ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Official_3Way_EB", "CellTypist_Official_3Way_EB", "Pseudobulk_EB_DE"],
            len(uniq_d), "Wilk_SeqWell_13d",
        )
        df_jk_w.to_csv(OUT / "V30_Wilk13d_JK_SingleThread_Official.tsv", sep="\t", index=False)
        print(f"[Wilk 13d SSOT + JK DONE in {time.time()-t0:.1f}s]", flush=True)
        del ad_w, X_w_raw; gc.collect()

    # --- 2B. GSE155673 12d (Natural) + Pure 39-ADT ---
    p_155 = OUT / "V30_GSE155673_12d_SingleThread_Official.tsv"
    if not p_155.exists():
        print("\n=== 2B. GSE155673 12d (Author & Pure 39-ADT) SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        Xq_raw, q_genes, y_gt10, st10, d_q, c_q, _ = load_gse155673_complete_10lineage(BENCH)
        q_lib = np.asarray(Xq_raw.sum(1)).ravel().astype(np.float64)
        sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
        top = np.sort(np.argsort(-np.asarray((Xq_raw[:, qi] > 0).sum(0)).ravel())[:3000])
        shared_genes = ga[top]
        X_q = Xq_raw[:, qi[top]].tocsr(); Xr_s = Xr3_raw[keep_r][:, ri[top]].tocsr()
        mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in shared_genes])
        _, Xr_log = normalize_log1p_cp10k(Xr_s, lib_sizes=r_full_lib[keep_r])
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
        methods, preds = run_all_cpu_official(Xcp_q, Xlog_q, d_q, c_q, mdl_v2, comm, leg_mdl=leg_mdl, seed=42)
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt10, len(st10)))
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        rows_155 = []
        for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
            dr = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
            dr.insert(0, "GeneSet", gsn); dr.insert(0, "Regime", "Natural_8Ref_MissingPltEry")
            rows_155.append(dr)
        df_155 = pd.concat(rows_155, ignore_index=True)
        df_155.to_csv(p_155, sep="\t", index=False)

        # Symmetric 12-donor LOO JK
        uniq_d = sorted(np.unique(d_q).tolist())
        jk_rows = []
        for bi, drop_d in enumerate(uniq_d):
            km = d_q != drop_d
            Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt10[km]
            gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, len(st10)))
            em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
            mj = {
                "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, mdl_v2.predict_query(Xlog_j), seed=42),
                "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), len(st8))),
                "SingleR_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(preds["y_sr"][km], len(st8))),
                "CellTypist_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_celltypist_official(Xlog_j, majority_voting=True), len(st8))),
            }
            for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
                rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
                rj["Block"] = bi; rj["GeneSet"] = gsn
                jk_rows.append(rj)
        df_jk_155 = summarize_jk_10_20(
            df_155, pd.concat(jk_rows, ignore_index=True),
            ["Harmony_Transfer_3Way_EB", "SingleR_Official_3Way_EB", "CellTypist_Official_3Way_EB"],
            len(uniq_d), "GSE155673_12d",
        )
        df_jk_155.to_csv(OUT / "V30_GSE155673_12d_JK_SingleThread_Official.tsv", sep="\t", index=False)
        del Xq_raw, X_q, Xcp_q, Xlog_q; gc.collect()

    # Also Pure 39-ADT Omit Mono+B+Plasmablast & Natural8 (Fig. 4B)!
    p_39 = OUT / "V30_GSE155673_Pure39ADT_SingleThread_Official.tsv"
    if not p_39.exists():
        print("\n=== 2B-ii. GSE155673 Pure 39-ADT Zero-RNA SINGLE-THREAD SSOT ===", flush=True)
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
            ng = np.asarray((Xg > 0).sum(1)).ravel(); nu = np.asarray(Xg.sum(1)).ravel()
            pm = np.asarray(Xg[:, mt_mask].sum(1)).ravel() / np.maximum(nu, 1.0)
            kp = (ng >= 200) & (nu >= 500) & (pm < 0.20) & (Xa.sum(1) >= 20)
            Xg_l.append(Xg[kp]); Xa_l.append(Xa[kp])
            d_l.append(np.full(int(kp.sum()), cid, dtype=object))
            c_l.append(np.full(int(kp.sum()), status == "COVID19", dtype=bool))
        Xg_p = sp.vstack(Xg_l, format="csr"); Xa_p = np.vstack(Xa_l)
        dp = np.concatenate(d_l); cp = np.concatenate(c_l)
        plib = np.asarray(Xg_p.sum(1)).ravel().astype(np.float64)
        iso_cols = [i for i, a in enumerate(adt_names) if "Isotype" in a]
        A_z = _norm_adt_clr_z(Xa_p, iso_cols=iso_cols)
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
        s_gdt = 0.9 * _col("CD3") + 1.3 * _col("TCRgd") - 0.8 * _col("CD4") - 0.9 * _col("CD14") - 0.9 * _col("CD19")
        s_mait = 0.9 * _col("CD3") + 1.3 * _col("TCRa7-2") - 0.8 * _col("CD4") - 0.9 * _col("CD14") - 0.9 * _col("CD19")
        s_baso = 1.3 * _col("FCER1a") + 0.5 * _col("CD123") - 0.8 * _col("HLA-DR") - 0.9 * _col("CD3") - 0.9 * _col("CD19")
        y_adt12 = np.argmax(np.column_stack([s_b, s_cd14, s_cd16, s_cd4, s_cd8, s_dc, s_nk, s_pb, s_gdt, s_mait, s_baso]), axis=1).astype(np.int32)
        y_adt12[(_col("CD34") > 2.5) & (_col("CD3") < 0.5) & (_col("CD14") < 0.5)] = 11
        sh_p = [(iq, g3_map[g], g) for iq, g in enumerate(cov_genes) if g in g3_map]
        qi_p = np.array([p[0] for p in sh_p]); ri_p = np.array([p[1] for p in sh_p]); ga_p = np.array([p[2] for p in sh_p])
        top_p = np.sort(np.argsort(-np.asarray((Xg_p[:, qi_p] > 0).sum(0)).ravel())[:3000])
        X_qp = Xg_p[:, qi_p[top_p]].tocsr(); Xr_sp = Xr3_raw[keep_r][:, ri_p[top_p]].tocsr()
        mk_p = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in ga_p[top_p]])
        Xcp_p, Xlog_p = normalize_log1p_cp10k(X_qp, lib_sizes=plib)
        gt_p = covariate_adjusted_3way_eb(Xcp_p, dp, cp, labels_to_onehot(y_adt12, 12))
        em_p = (0.5 * (gt_p["e_case"] + gt_p["e_ctrl"]) > 0.10)
        rows_39 = []
        for reg_p, om_p in [("Pure39ADT_Natural8Ref", []), ("Pure39ADT_OmitMonoBPB", ["CD14_Mono", "B_Cell", "Plasmablast"])]:
            km = ~np.isin(maj3[keep_r], om_p)
            pres = sorted(np.unique(y_ref[km]).tolist())
            rmap = {o: n for n, o in enumerate(pres)}
            yr_c = np.array([rmap[v] for v in y_ref[km]], dtype=np.int32)
            st_c = [st8[o] for o in pres]
            _, Xr_lp = normalize_log1p_cp10k(Xr_sp[km], lib_sizes=r_full_lib[keep_r[km]])
            mdl_p = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_lp, yr_c, d_ref[km], st_c)
            comm_p = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_lp, yr_c, d_ref[km], len(st_c))
            mp, _ = run_all_cpu_official(Xcp_p, Xlog_p, dp, cp, mdl_p, comm_p, leg_mdl=None, seed=42)
            for gsn, msk in [("AllExpressed", em_p), ("MarkerExcluded", em_p & mk_p)]:
                rp = evaluate_tie_safe_risk_coverage(mp, gt_p["est_shift"], gt_p["est_within"], msk, true_unident=gt_p["est_unident"])
                rp.insert(0, "GeneSet", gsn); rp.insert(0, "Regime", reg_p)
                rows_39.append(rp)
        pd.concat(rows_39, ignore_index=True).to_csv(OUT / "V30_GSE155673_Pure39ADT_SingleThread_Official.tsv", sep="\t", index=False)
        print(f"[GSE155673 + Pure39ADT SSOT DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# 3. RETROSPECTIVE 3 COHORTS (MARS-seq 66d, Liu 46d, RA 36d) + VACC 5' 54-ADT
# ==============================================================================

def run_retrospective_and_vacc_ssot(ref_box, g3, m3):
    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    kr_all = np.sort(np.concatenate([rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    Xr3_raw = ref_box.pop()
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)[kr_all]
    Xr3_sub = Xr3_raw[kr_all].tocsr()
    maj3_sub = maj3[kr_all]
    dr3_sub = m3["donor"].iloc[kr_all].astype(str).to_numpy()
    del Xr3_raw
    _trim_mem()
    g3_map = {g: i for i, g in enumerate(g3)}

    def _run_block_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, K_gt, mdl_v2, comm, full_df, mk_ex, cov_df, n_blocks, tag, y_sr_all):
        uniq_d = sorted(np.unique(d_q).tolist())
        c_don = [d for d in uniq_d if bool(c_q[np.where(d_q == d)[0][0]])]
        m_don = [d for d in uniq_d if not bool(c_q[np.where(d_q == d)[0][0]])]
        ordered = []
        ic = im = 0
        while ic < len(c_don) or im < len(m_don):
            if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
            if ic < len(c_don): ordered.append(c_don[ic]); ic += 1
            if im < len(m_don): ordered.append(m_don[im]); im += 1
        blocks = [ordered[i::n_blocks] for i in range(n_blocks)]
        K_ref = mdl_v2.K
        ckpt_p = OUT / f"_ckpt_jk_{tag}.tsv"
        if ckpt_p.exists():
            df_prev = pd.read_csv(ckpt_p, sep="\t")
            jk_rows = [df_prev]
            done_b = set(df_prev["Block"].astype(int).unique().tolist())
        else:
            jk_rows = []
            done_b = set()
        for bi, drop_l in enumerate(blocks):
            if bi in done_b:
                continue
            km = ~np.isin(d_q, drop_l)
            Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt[km]
            gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, K_gt), donor_covariates=cov_df)
            em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
            mj = {
                "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, mdl_v2.predict_query(Xlog_j), donor_covariates=cov_df, seed=42),
                "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), K_ref), donor_covariates=cov_df),
                "SingleR_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_sr_all[km], K_ref), donor_covariates=cov_df),
                "CellTypist_Official_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_celltypist_official(Xlog_j, majority_voting=True), K_ref), donor_covariates=cov_df),
            }
            for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
                rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
                rj["Block"] = bi; rj["GeneSet"] = gsn
                jk_rows.append(rj)
            pd.concat(jk_rows, ignore_index=True).to_csv(ckpt_p, sep="\t", index=False)
            del Xcp_j, Xlog_j, d_j, c_j, y_j, gt_j, mj
            _trim_mem()
            print(f"  [{tag} JK block {bi+1}/{n_blocks} saved]", flush=True)
        return summarize_jk_10_20(
            full_df, pd.concat(jk_rows, ignore_index=True),
            ["Harmony_Transfer_3Way_EB", "SingleR_Official_3Way_EB", "CellTypist_Official_3Way_EB"],
            n_blocks, tag,
        )

    # --- 3A. MARS-seq 66d ---
    p_mm = OUT / "V30_MARSseq66d_SingleThread_Official.tsv"
    p_mm_jk = OUT / "V30_MARSseq66d_JK_SingleThread_Official.tsv"
    if (not p_mm.exists()) or (not p_mm_jk.exists()):
        print("\n=== 3A. MARS-SEQ 66d SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        ad_ref = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
        gex_m = (ad_ref.var["feature_types"].astype(str) == "GEX").to_numpy()
        Xr_all = ad_ref.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_ref.layers else ad_ref.X[:, gex_m].tocsr().astype(np.float32)
        r_genes = ad_ref.var_names[gex_m].astype(str).to_numpy()
        r_lib = np.asarray(Xr_all.sum(1)).ravel().astype(np.float64)
        r_major = np.array([map_bmmc_major(c) for c in ad_ref.obs["cell_type"].astype(str)])
        r_don = ad_ref.obs["DonorID"].astype(str).to_numpy()
        del ad_ref; gc.collect()

        Xq_all, q_genes, q_obs, q_lib = load_cellxgene_raw_counts(PROSP / "marsseq_myeloma_66d.h5ad")
        d_q = q_obs["donor_id"].astype(str).to_numpy()
        c_q = (q_obs["disease"].astype(str) == "plasma cell myeloma").to_numpy()
        ct_q = q_obs["cell_type"].astype(str).to_numpy()
        gt_st = sorted(np.unique(ct_q).tolist())
        y_gt = np.array([{s: i for i, s in enumerate(gt_st)}[s] for s in ct_q], dtype=np.int32)
        rg_map = {g: i for i, g in enumerate(r_genes)}
        sh = [(iq, rg_map[g], g) for iq, g in enumerate(q_genes) if g in rg_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
        top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
        X_q = Xq_all[:, qi[top]].tocsr(); Xr_s = Xr_all[:, ri[top]].tocsr()
        mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM"))) for g in ga[top]])
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_st)))
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

        rng_m = np.random.default_rng(42)
        rows_mm = []
        for reg_name, keep_states in [
            ("Complete_7Lineage_BMMC_Ref", ["B_Lineage", "CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]),
            ("Omit_BLineage_MalignantPlasma_Stress", ["CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]),
        ]:
            s2i = {s: i for i, s in enumerate(keep_states)}
            kr = np.sort(np.concatenate([rng_m.choice(np.where(r_major == s)[0], min(2500, int((r_major == s).sum())), replace=False) for s in keep_states]))
            yr = np.array([s2i[s] for s in r_major[kr]], dtype=np.int32); dr = r_don[kr]
            _, Xr_log = normalize_log1p_cp10k(Xr_s[kr], lib_sizes=r_lib[kr])
            mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, keep_states)
            comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(keep_states))
            leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, keep_states)
            methods, preds = run_all_cpu_official(Xcp_q, Xlog_q, d_q, c_q, mdl_v2, comm, leg_mdl=leg_mdl, seed=42)
            dfa = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
            dfm = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em & mk_ex, true_unident=gt["est_unident"])
            for gsn, dfr in [("AllExpressed", dfa), ("MarkerExcluded", dfm)]:
                dfr.insert(0, "GeneSet", gsn); dfr.insert(0, "Regime", reg_name)
                rows_mm.append(dfr)
            if reg_name == "Complete_7Lineage_BMMC_Ref":
                df_full_mm = pd.concat([dfa, dfm], ignore_index=True)
                jk_mm = _run_block_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_st), mdl_v2, comm, df_full_mm, mk_ex, None, 22, "MARSseq_66d", preds["y_sr"])
                jk_mm.to_csv(OUT / "V30_MARSseq66d_JK_SingleThread_Official.tsv", sep="\t", index=False)
        pd.concat(rows_mm, ignore_index=True).to_csv(p_mm, sep="\t", index=False)
        print(f"[MARS-seq 66d SSOT + JK DONE in {time.time()-t0:.1f}s]", flush=True)
        del Xr_all, Xq_all; gc.collect()

    # --- 3B. Liu 46d ---
    p_liu = OUT / "V30_Liu46d_SingleThread_Official.tsv"
    p_liu_jk = OUT / "V30_Liu46d_JK_SingleThread_Official.tsv"
    if (not p_liu.exists()) or (not p_liu_jk.exists()):
        print("\n=== 3B. LIU 46d SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        Xq_all, q_genes, q_obs, q_lib = load_cellxgene_raw_counts(PROSP / "liu_covid_46d.h5ad")
        d_q = q_obs["donor_id"].astype(str).to_numpy()
        c_q = (q_obs["disease"].astype(str) == "COVID-19").to_numpy()
        ct_q = q_obs["cell_type"].astype(str).to_numpy()
        gt_st = sorted(np.unique(ct_q).tolist())
        y_gt = np.array([{s: i for i, s in enumerate(gt_st)}[s] for s in ct_q], dtype=np.int32)
        cov_df = q_obs[["donor_id", "age", "sex"]].drop_duplicates("donor_id").set_index("donor_id")
        cov_df.index = cov_df.index.astype(str)
        cov_df["age"] = pd.to_numeric(cov_df["age"], errors="coerce")
        sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
        top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
        shared_genes = ga[top]
        X_q = Xq_all[:, qi[top]].tocsr(); Xr_s = Xr3_sub[:, ri[top]].tocsr()
        del Xq_all; _trim_mem()
        mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in shared_genes])
        yr = np.array([st2i[s] for s in maj3_sub], dtype=np.int32)
        dr = dr3_sub
        _, Xr_log = normalize_log1p_cp10k(Xr_s, lib_sizes=r_full_lib)
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
        del X_q, Xr_s; _trim_mem()
        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st8))
        if p_liu.exists() and (OUT / "V30_Liu46d_BioDiscovery_3000Genes_SingleThread.tsv").exists():
            print("  [Liu 46d full + Bio3000 cached; computing SingleR preds & finishing remaining JK blocks]", flush=True)
            df_liu = pd.read_csv(p_liu, sep="\t")
            y_sr_liu = comm.predict_singler_official(Xlog_q)
        else:
            leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
            methods, preds = run_all_cpu_official(Xcp_q, Xlog_q, d_q, c_q, mdl_v2, comm, leg_mdl=leg_mdl, donor_covariates=cov_df, seed=42)
            gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_st)), donor_covariates=cov_df)
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
            dfa = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
            dfm = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em & mk_ex, true_unident=gt["est_unident"])
            dfa.insert(0, "GeneSet", "AllExpressed"); dfa.insert(0, "Adjustment", "AgeSexAdjusted")
            dfm.insert(0, "GeneSet", "MarkerExcluded"); dfm.insert(0, "Adjustment", "AgeSexAdjusted")
            df_liu = pd.concat([dfa, dfm], ignore_index=True)
            df_liu.to_csv(p_liu, sep="\t", index=False)

            # Biological 3000-gene table (single-thread SSOT for Fig. 4D!)
            ok = methods["OpenKit_v2_EB"]; pb = methods["Pseudobulk_EB_DE"]
            pd.DataFrame({
                "gene": shared_genes,
                "true_beta_shift": gt["est_shift"], "true_beta_within": gt["est_within"],
                "ok_beta_total": ok["est_total"], "ok_beta_shift": ok["est_shift"],
                "ok_beta_within": ok["est_within"], "ok_beta_unident": ok["est_unident"],
                "ok_fdr_dom_within": ok["fdr_dom_within"], "ok_fdr_dom_shift": ok["fdr_dom_shift"],
                "pb_beta_total": pb["est_total"], "pb_fdr_within_naive": pb["fdr_dom_within"],
            }).to_csv(OUT / "V30_Liu46d_BioDiscovery_3000Genes_SingleThread.tsv", sep="\t", index=False)
            y_sr_liu = preds["y_sr"]
            del methods, preds, leg_mdl, gt; _trim_mem()

        jk_liu = _run_block_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_st), mdl_v2, comm, df_liu, mk_ex, cov_df, 23, "Liu_46d", y_sr_liu)
        jk_liu.to_csv(OUT / "V30_Liu46d_JK_SingleThread_Official.tsv", sep="\t", index=False)
        print(f"[Liu 46d SSOT + JK DONE in {time.time()-t0:.1f}s]", flush=True)
        del Xcp_q, Xlog_q, y_sr_liu, mdl_v2, comm; _trim_mem()

    # --- 3C. RA 36d (Natural & Omit Mono+B) ---
    p_ra = OUT / "V30_RA36d_SingleThread_Official.tsv"
    p_ra_jk = OUT / "V30_RA36d_JK_SingleThread_Official.tsv"
    if (not p_ra.exists()) or (not p_ra_jk.exists()):
        print("\n=== 3C. RA 36d SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        Xq_all, q_genes, q_obs, q_lib = load_cellxgene_raw_counts(PROSP / "ra_blood_36d.h5ad")
        d_q = q_obs["donor_id"].astype(str).to_numpy()
        c_q = (q_obs["disease"].astype(str) == "rheumatoid arthritis").to_numpy()
        ct_q = q_obs["cell_type"].astype(str).to_numpy()
        gt_st = sorted(np.unique(ct_q).tolist())
        y_gt = np.array([{s: i for i, s in enumerate(gt_st)}[s] for s in ct_q], dtype=np.int32)
        cov_df = q_obs[["donor_id", "sex", "development_stage", "batch"]].drop_duplicates("donor_id").set_index("donor_id")
        cov_df.index = cov_df.index.astype(str)
        sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
        top = np.sort(np.argsort(-np.asarray((Xq_all[:, qi] > 0).sum(0)).ravel())[:3000])
        X_q = Xq_all[:, qi[top]].tocsr(); Xr_s_all = Xr3_sub[:, ri[top]].tocsr()
        del Xq_all; _trim_mem()
        mk_ex = np.array([not (g in CANONICAL_LINEAGE_MARKERS or g.startswith(("MT-", "RPS", "RPL", "HLA-", "IGKV", "IGHV", "IGLV"))) for g in ga[top]])
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
        del X_q; _trim_mem()
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, len(gt_st)), donor_covariates=cov_df)
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

        rows_ra = []
        for reg_name, omit_states in [("Natural_8LeukocyteRef_SexAgeBatchAdj", []), ("Omit_MonoAndB_SexAgeBatchAdj", ["CD14_Mono", "B_Cell"])]:
            km_r = ~np.isin(maj3_sub, omit_states)
            st_use = [s for s in st8 if s not in omit_states]
            s2i_u = {s: i for i, s in enumerate(st_use)}
            yr = np.array([s2i_u[s] for s in maj3_sub[km_r]], dtype=np.int32)
            dr = dr3_sub[km_r]
            _, Xr_log = normalize_log1p_cp10k(Xr_s_all[km_r], lib_sizes=r_full_lib[km_r])
            mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_use)
            comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st_use))
            leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_use)
            methods, preds = run_all_cpu_official(Xcp_q, Xlog_q, d_q, c_q, mdl_v2, comm, leg_mdl=leg_mdl, donor_covariates=cov_df, seed=42)
            dfa = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
            dfm = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em & mk_ex, true_unident=gt["est_unident"])
            for gsn, dfr in [("AllExpressed", dfa), ("MarkerExcluded", dfm)]:
                dfr.insert(0, "GeneSet", gsn); dfr.insert(0, "Regime", reg_name)
                rows_ra.append(dfr)
            y_sr_ra = preds["y_sr"]
            del methods, preds, leg_mdl; _trim_mem()
            if reg_name == "Natural_8LeukocyteRef_SexAgeBatchAdj":
                df_full_ra = pd.concat([dfa, dfm], ignore_index=True)
                jk_ra = _run_block_jk(Xcp_q, Xlog_q, d_q, c_q, y_gt, len(gt_st), mdl_v2, comm, df_full_ra, mk_ex, cov_df, 18, "RA_36d_Nat", y_sr_ra)
                jk_ra.to_csv(OUT / "V30_RA36d_JK_SingleThread_Official.tsv", sep="\t", index=False)
            del y_sr_ra, mdl_v2, comm; _trim_mem()
        pd.concat(rows_ra, ignore_index=True).to_csv(p_ra, sep="\t", index=False)
        print(f"[RA 36d SSOT + JK DONE in {time.time()-t0:.1f}s]", flush=True)
        del Xcp_q, Xlog_q, Xr_s_all; _trim_mem()

    # --- 3D. Vacc 5' 54-ADT ---
    p_v = OUT / "V30_Vacc5P_54ADT_SingleThread_Official.tsv"
    if not p_v.exists():
        print("\n=== 3D. VACC 5' 54-ADT SINGLE-THREAD SSOT ===", flush=True)
        t0 = time.time()
        gdir = BENCH / "GSE164378"; ext = gdir / "extracted"
        m5 = pd.read_csv(gdir / "GSE164378_sc.meta.data_5P.csv.gz")
        keep_t = m5["time"].isin([0, 2]).to_numpy()
        m5_sub = m5.loc[keep_t].reset_index(drop=True)
        Xr5 = sio.mmread(gzip.open(ext / "GSM5008740_RNA_5P-matrix.mtx.gz", "rb")).T.tocsr().astype(np.float32)[keep_t]
        g5 = pd.read_csv(ext / "GSM5008740_RNA_5P-features.tsv.gz", sep="\t", header=None)[0].astype(str).to_numpy()
        Xa5 = sio.mmread(gzip.open(ext / "GSM5008741_ADT_5P-matrix.mtx.gz", "rb")).T.toarray().astype(np.float32)[keep_t]
        a5_names = pd.read_csv(ext / "GSM5008741_ADT_5P-features.tsv.gz", sep="\t", header=None)[0].astype(str).to_numpy()
        q_lib = np.asarray(Xr5.sum(1)).ravel().astype(np.float64)
        iso_cols = [i for i, a in enumerate(a5_names) if a in ("IgG1", "IgG2a")]
        Az = _norm_adt_clr_z(Xa5, iso_cols=iso_cols)
        amap = {a: i for i, a in enumerate(a5_names)}
        def _c(name): return Az[:, amap[name]]
        s_b = 1.2 * _c("CD19") + 0.4 * _c("MHCII(HLA-DR)") + 0.3 * _c("CD24") - 0.9 * _c("CD3-1") - 0.9 * _c("CD14")
        s_cd14 = 1.3 * _c("CD14") + 0.5 * _c("CD11b") + 0.4 * _c("CD11c") - 0.9 * _c("CD3-1") - 0.9 * _c("CD19")
        s_cd16 = 1.2 * _c("CD16") + 0.6 * _c("CD11c") + 0.4 * _c("MHCII(HLA-DR)") - 0.8 * _c("CD14") - 0.9 * _c("CD56") - 0.9 * _c("CD3-1")
        s_dc = 0.9 * _c("MHCII(HLA-DR)") + 0.9 * np.maximum(_c("CD123"), _c("CD11c")) - 0.9 * _c("CD14") - 0.9 * _c("CD16") - 0.9 * _c("CD19") - 0.9 * _c("CD3-1")
        s_nk = 1.2 * _c("CD56") + 0.4 * _c("CD16") + 0.3 * _c("CD7") - 1.2 * _c("CD3-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
        s_cd4 = 1.1 * _c("CD3-1") + 1.1 * _c("CD4-1") - 0.9 * _c("CD8") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
        s_cd8 = 1.1 * _c("CD3-1") + 1.1 * _c("CD8") - 0.9 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
        s_gdt = 1.0 * _c("CD3-1") + 1.2 * _c("TCRgandCD183") - 0.7 * _c("CD4-1") - 0.9 * _c("CD14") - 0.9 * _c("CD19")
        y_adt11 = np.argmax(np.column_stack([s_b, s_cd14, s_cd16, s_cd4, s_cd8, s_dc, s_nk, s_gdt]), axis=1).astype(np.int32)
        y_adt11[(_c("CD66b") > 2.6) & (_c("CD3-1") < 0.5) & (_c("CD19") < 0.5)] = 8
        y_adt11[(_c("CD34") > 2.8) & (_c("CD3-1") < 0.5) & (_c("CD14") < 0.5)] = 9
        y_adt11[(_c("CD138") > 2.8) & (_c("CD27") > 1.0) & (_c("CD3-1") < 0.5)] = 10

        donor_raw = m5_sub["donor"].astype(str).to_numpy()
        time_arr = m5_sub["time"].to_numpy()
        sample_id = np.array([f"{d}_D{t}" for d, t in zip(donor_raw, time_arr)], dtype=object)
        is_case = (time_arr == 2)
        uniq_s = sorted(np.unique(sample_id).tolist())
        pair_cov = pd.DataFrame({"donor_pair": [s.split("_")[0] for s in uniq_s]}, index=uniq_s)

        ad_b = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
        gex_m = (ad_b.var["feature_types"].astype(str) == "GEX").to_numpy()
        Xb_all = ad_b.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_b.layers else ad_b.X[:, gex_m].tocsr().astype(np.float32)
        gb_names = ad_b.var_names[gex_m].astype(str).to_numpy()
        b_major = np.array([map_bmmc_major(c) for c in ad_b.obs["cell_type"].astype(str).to_numpy()])
        bk = b_major != "Other"
        Xb_all = Xb_all[bk]; b_lib = np.asarray(Xb_all.sum(1)).ravel().astype(np.float64)
        b_major = b_major[bk]; b_don = ad_b.obs["DonorID"].astype(str).to_numpy()[bk]
        del ad_b; gc.collect()

        gb_map = {g: i for i, g in enumerate(gb_names)}
        sh = [(iq, gb_map[g], g) for iq, g in enumerate(g5) if g in gb_map]
        qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
        top = np.sort(np.argsort(-np.asarray((Xr5[:, qi] > 0).sum(0)).ravel())[:3000])
        X_q = Xr5[:, qi[top]].tocsr(); Xb_s = Xb_all[:, ri[top]].tocsr()
        st_ref = sorted(np.unique(b_major).tolist())
        r2i = {s: i for i, s in enumerate(st_ref)}
        rng_v = np.random.default_rng(42)
        kr_v = np.sort(np.concatenate([rng_v.choice(np.where(b_major == s)[0], min(2500, int((b_major == s).sum())), replace=False) for s in st_ref]))
        yr = np.array([r2i[s] for s in b_major[kr_v]], dtype=np.int32); dr = b_don[kr_v]
        _, Xr_log = normalize_log1p_cp10k(Xb_s[kr_v], lib_sizes=b_lib[kr_v])
        Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
        mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_ref)
        comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st_ref))
        leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st_ref)
        methods, _ = run_all_cpu_official(Xcp_q, Xlog_q, sample_id, is_case, mdl_v2, comm, leg_mdl=leg_mdl, donor_covariates=pair_cov, seed=42)
        gt = covariate_adjusted_3way_eb(Xcp_q, sample_id, is_case, labels_to_onehot(y_adt11, 11), donor_covariates=pair_cov)
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        df_v = evaluate_tie_safe_risk_coverage(methods, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
        df_v.insert(0, "GeneSet", "AllExpressed"); df_v.insert(0, "TruthDef", "Pure54ADT_ZeroRNA")
        df_v.to_csv(p_v, sep="\t", index=False)
        print(f"[Vacc 5' 54-ADT SSOT DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# 4. ASSEMBLE UNIFIED 16x10 MASTER TABLES + PAIRED WILCOXON SIGNIFICANCE
# ==============================================================================

def build_unified_master_tables():
    print("\n" + "=" * 84)
    print("4. BUILDING UNIFIED SINGLE-THREAD SSOT 16x10 MASTER TABLES & WILCOXON TESTS")
    print("=" * 84, flush=True)

    bmmc_cpu = pd.read_csv(OUT / "V30_BMMC_30Combos_SingleThread_Official.tsv", sep="\t")
    bmmc_gpu = pd.read_csv(V17 / "V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv", sep="\t")
    g155_cpu = pd.read_csv(OUT / "V30_GSE155673_12d_SingleThread_Official.tsv", sep="\t")
    g155_16 = pd.read_csv(DEV16 / "V16_TableB1_GSE155673_v2_FullComparison.tsv", sep="\t")
    g155_17 = pd.read_csv(V17 / "V17_Table3B_GSE155673_v2_WithScPoli.tsv", sep="\t")
    wilk_cpu = pd.read_csv(OUT / "V30_Wilk13d_SingleThread_Official.tsv", sep="\t")
    wilk_16 = pd.read_csv(DEV16 / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t")
    wilk_17 = pd.read_csv(V17 / "V17_Table3D_Wilk44721_v2_WithScPoli.tsv", sep="\t")
    mars_cpu = pd.read_csv(OUT / "V30_MARSseq66d_SingleThread_Official.tsv", sep="\t")
    mars_16 = pd.read_csv(PROSP16 / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t")
    liu_cpu = pd.read_csv(OUT / "V30_Liu46d_SingleThread_Official.tsv", sep="\t")
    liu_16 = pd.read_csv(PROSP16 / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    ra_cpu = pd.read_csv(OUT / "V30_RA36d_SingleThread_Official.tsv", sep="\t")
    ra_16 = pd.read_csv(PROSP16 / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t")
    scp_prosp = pd.read_csv(V17 / "V17_TableP6_Prospective_GPU_scPoli.tsv", sep="\t")
    vacc_cpu = pd.read_csv(OUT / "V30_Vacc5P_54ADT_SingleThread_Official.tsv", sep="\t")
    vacc_17 = pd.read_csv(V17 / "V17_TableP4A_GSE164378_5P_Pure54ADT_FullComparison.tsv", sep="\t")

    gpu_methods = {
        "scPoli_3Way_OpenOOD_EB", "scPoli_3Way_1BinUnk_EB", "scPoli_3Way_Closed_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_1BinUnk_EB", "scANVI_3Way_Closed_EB",
    }
    bmmc_comb = pd.concat([bmmc_cpu, bmmc_gpu[bmmc_gpu["Method"].isin(gpu_methods)]], ignore_index=True)

    methods_16 = [
        "OpenKit_v2_EB", "OpenKit_v1_Legacy",
        "Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB",
        "SingleR_Official_3Way_EB", "CellTypist_Official_3Way_EB",
        "scPoli_3Way_OpenOOD_EB", "scPoli_3Way_1BinUnk_EB", "scPoli_3Way_Closed_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_1BinUnk_EB", "scANVI_3Way_Closed_EB",
        "Simple_1Bin_Unk_3Way_EB", "Hard_LogReg_3Way_EB",
        "Soft_kMeans_Nbhd_DE", "Pseudobulk_EB_DE",
    ]

    def _get(dfs, m, col):
        for d in dfs:
            if d is not None and m in d.index:
                v = d.loc[m, col]
                if pd.notna(v):
                    return float(v)
        return np.nan

    regimes = {
        "BMMC_Omit16_FullLib": [bmmc_comb[(bmmc_comb["RefRegime"] != "Complete_Ref") & (bmmc_comb["Scenario"] != "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()],
        "BMMC_Complete10_FullLib": [bmmc_comb[bmmc_comb["RefRegime"] == "Complete_Ref"].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()],
        "BMMC_Emergent4_Omit": [bmmc_comb[(bmmc_comb["RefRegime"] != "Complete_Ref") & (bmmc_comb["Scenario"] == "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()],
        "GSE155673_Nat12d_10x": [
            g155_cpu[(g155_cpu["Regime"] == "Natural_8Ref_MissingPltEry") & (g155_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            g155_16[(g155_16["Regime"] == "Natural_8Ref_MissingPltEry") & (g155_16["GeneSet"] == "AllExpressed") & (g155_16["Method"].isin(gpu_methods))].set_index("Method"),
            g155_17[(g155_17["GeneSet"] == "AllExpressed") & (g155_17["Method"].isin(gpu_methods))].set_index("Method"),
        ],
        "Wilk44k_13d_SeqWell": [
            wilk_cpu[(wilk_cpu["AuthorTruth"] == "AuthorCoarse13") & (wilk_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            wilk_16[(wilk_16["AuthorTruth"] == "AuthorCoarse13") & (wilk_16["GeneSet"] == "AllExpressed") & (wilk_16["Method"].isin(gpu_methods))].set_index("Method"),
            wilk_17[(wilk_17["GeneSet"] == "AllExpressed") & (wilk_17["Method"].isin(gpu_methods))].set_index("Method"),
        ],
        "PROSP_MARSseq_66d_MM": [
            mars_cpu[(mars_cpu["Regime"] == "Complete_7Lineage_BMMC_Ref") & (mars_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            mars_16[(mars_16["Regime"] == "Complete_7Lineage_BMMC_Ref") & (mars_16["GeneSet"] == "AllExpressed") & (mars_16["Method"].isin(gpu_methods))].set_index("Method"),
            scp_prosp[scp_prosp["Cohort_Regime"] == "PROSP_MARSseq_66d_MM"].set_index("Method"),
        ],
        "PROSP_Liu_46d_5pCOVID_Adj": [
            liu_cpu[(liu_cpu["Adjustment"] == "AgeSexAdjusted") & (liu_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            liu_16[(liu_16["Adjustment"] == "AgeSexAdjusted") & (liu_16["GeneSet"] == "AllExpressed") & (liu_16["Method"].isin(gpu_methods))].set_index("Method"),
            scp_prosp[scp_prosp["Cohort_Regime"] == "PROSP_Liu_46d_5pCOVID_Adj"].set_index("Method"),
        ],
        "PROSP_RA_36d_Nat_Adj": [
            ra_cpu[(ra_cpu["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (ra_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            ra_16[(ra_16["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (ra_16["GeneSet"] == "AllExpressed") & (ra_16["Method"].isin(gpu_methods))].set_index("Method"),
            scp_prosp[scp_prosp["Cohort_Regime"] == "PROSP_RA_36d_Nat_Adj"].set_index("Method"),
        ],
        "PROSP_RA_36d_Omit_Adj": [
            ra_cpu[(ra_cpu["Regime"] == "Omit_MonoAndB_SexAgeBatchAdj") & (ra_cpu["GeneSet"] == "AllExpressed")].set_index("Method"),
            ra_16[(ra_16["Regime"] == "Omit_MonoAndB_SexAgeBatchAdj") & (ra_16["GeneSet"] == "AllExpressed") & (ra_16["Method"].isin(gpu_methods))].set_index("Method"),
            scp_prosp[scp_prosp["Cohort_Regime"] == "PROSP_RA_36d_Omit_Adj"].set_index("Method"),
        ],
        "PROSP_5P_Pure54ADT_8dPair": [
            vacc_cpu.set_index("Method"),
            vacc_17[(vacc_17["TruthDef"] == "Pure54ADT_ZeroRNA") & (vacc_17["GeneSet"] == "AllExpressed") & (vacc_17["Method"].isin(gpu_methods))].set_index("Method"),
        ],
    }

    r9_keys = list(regimes.keys())[:9]
    out_dfs = {}
    for col, scale, fname, mcol in [
        ("AURC_AllExpressed", 1.0, "V30_Master_10Regime_AURC.tsv", "Mean_9Regimes_AURC"),
        ("FAR_cov10", 100.0, "V30_Master_10Regime_FAR10.tsv", "Mean_9Regimes_FAR10_Pct"),
        ("FAR_cov20", 100.0, "V30_Master_10Regime_FAR20.tsv", "Mean_9Regimes_FAR20_Pct"),
    ]:
        rows_m = []
        for m in methods_16:
            rec = {"Method": m}
            v9 = []
            for rname, dfs in regimes.items():
                val = _get(dfs, m, col)
                rec[rname] = round(val * scale, 4 if scale == 1.0 else 2) if np.isfinite(val) else np.nan
                if rname in r9_keys and np.isfinite(val):
                    v9.append(val * scale)
            rec[mcol] = round(float(np.mean(v9)), 4 if scale == 1.0 else 2) if len(v9) == 9 else np.nan
            rows_m.append(rec)
        df_out = pd.DataFrame(rows_m)
        df_out.to_csv(OUT / fname, sep="\t", index=False)
        out_dfs[col] = df_out
        print(f"\n=== {fname} (NaNs={int(df_out.isna().sum().sum())}) ===")
        print(df_out[["Method", "BMMC_Omit16_FullLib", "BMMC_Complete10_FullLib", "Wilk44k_13d_SeqWell", "GSE155673_Nat12d_10x", "PROSP_Liu_46d_5pCOVID_Adj", "PROSP_RA_36d_Nat_Adj", mcol]].sort_values(mcol).to_string(index=False))

    # Formal 9-regime & 6-independent-cohort paired Wilcoxon tests
    w_rows = []
    for comp in methods_16:
        if comp == "OpenKit_v2_EB":
            continue
        rec = {"Comparator": comp}
        for tag, col in [("FAR10", "FAR_cov10"), ("FAR20", "FAR_cov20"), ("AURC", "AURC_AllExpressed")]:
            df_m = out_dfs[col].set_index("Method")
            ok_v = df_m.loc["OpenKit_v2_EB", r9_keys].to_numpy(dtype=float)
            cp_v = df_m.loc[comp, r9_keys].to_numpy(dtype=float)
            diff = ok_v - cp_v
            nz = diff != 0
            p9 = float(wilcoxon(ok_v[nz], cp_v[nz], alternative="two-sided").pvalue) if nz.sum() > 0 else 1.0
            rec[f"p9_{tag}"] = round(p9, 4)
            rec[f"wins9_{tag}"] = f"{int((diff < 0).sum())}/9"
            # Collapse to 6 independent cohorts (BMMC mean, GSE155673, Wilk, MARSseq, Liu, RA mean)
            ok6 = np.array([ok_v[:3].mean(), ok_v[3], ok_v[4], ok_v[5], ok_v[6], ok_v[7:9].mean()])
            cp6 = np.array([cp_v[:3].mean(), cp_v[3], cp_v[4], cp_v[5], cp_v[6], cp_v[7:9].mean()])
            d6 = ok6 - cp6
            nz6 = d6 != 0
            p6 = float(wilcoxon(ok6[nz6], cp6[nz6], alternative="two-sided").pvalue) if nz6.sum() > 0 else 1.0
            rec[f"p6_{tag}"] = round(p6, 4)
            rec[f"wins6_{tag}"] = f"{int((d6 < 0).sum())}/6"
        w_rows.append(rec)
    df_w = pd.DataFrame(w_rows)
    df_w.to_csv(OUT / "V30_Master_PairedWilcoxon_9Regime_6Cohort.tsv", sep="\t", index=False)
    print("\n=== PAIRED WILCOXON (OpenKit vs All 15 Comparators, Single-Thread SSOT) ===")
    print(df_w.to_string(index=False))


def main():
    t_all = time.time()
    run_bmmc_ssot()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    run_wilk_and_gse155673_ssot(Xr3_raw, g3, m3)
    ref_box = [Xr3_raw]
    del Xr3_raw
    run_retrospective_and_vacc_ssot(ref_box, g3, m3)
    del ref_box; _trim_mem()
    build_unified_master_tables()
    print(f"\n[ALL V30 SCRIPT 2 SINGLE-THREAD OFFICIAL MASTER9 DONE IN {time.time()-t_all:.1f}s]")


if __name__ == "__main__":
    main()
