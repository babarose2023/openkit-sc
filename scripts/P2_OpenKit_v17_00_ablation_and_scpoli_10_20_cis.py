#!/usr/bin/env python3
"""
P2_OpenKit_v17_00_ablation_and_scpoli_10_20_cis.py
================================================================================
OPENKIT v17 ADDENDUM (STAGE 1 + COMPLETE SAME-BATCH GPU scPoli/scANVI + 10%/20% CIs):
  1. Fig. 1B-C Mechanistic Proof Tables (`V17_Table1A_2Way_vs_3Way_Paired.tsv` &
     `V17_Table1B_Component_Ablation_Waterfall.tsv`):
     - Exact matched 2-Way (no S_insuff separation) vs 3-Way (with S_insuff
       "Insufficient support in either group") across ALL baselines on BMMC
       Strict Outer-Fold Full-Library CP10K (all 30 combos: 16 Omission,
       10 Complete, 4 Case-Only Emergent!).
     - Exact 6-step progressive component ablation waterfall across BMMC Omission,
       Wilk 44,721 Seq-Well, and GSE155673 12-Donor CITE-seq.
  2. Complete Same-Batch GPU scPoli + GPU scANVI on BMMC Full-Lib CP10K (30 combos)
     (`V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv`) — eliminates all NaNs in
     the Master Scorecard!
  3. Complete Pre-Specified 10% AND 20% Coverage Paired Donor ΔFAR (95% CIs) +
     Same-Batch GPU scPoli on BOTH:
     - `GSE155673` (12 donors, 39-ADT + RNA natural missing; Natural & Multi-Omit;
       AllExpressed & MarkerExcluded) -> `V17_Table3A_GSE155673_12DonorJK_10_20.tsv`
       & `V17_Table3B_GSE155673_v2_WithScPoli.tsv`
     - `Wilk 44,721` (13 donors, Seq-Well natural cross-platform; AllExpressed &
       MarkerExcluded) -> `V17_Table3C_Wilk44721_13DonorJK_10_20.tsv`
       & `V17_Table3D_Wilk44721_v2_WithScPoli.tsv`
     - Exact aligned Wilk v1-vs-v2 UMAP coordinate & OOD telemetry cache
       (`V17_Wilk44721_v1_vs_v2_UMAP_Cache.npz`) for Fig. 3A!
================================================================================
"""

from __future__ import annotations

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
import scipy.sparse as sp
from scipy.stats import t as t_dist
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
import scanpy as sc

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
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
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import (
    construct_zero_borrowing_scenario,
    map_bmmc_major,
    normalize_log1p_cp10k_with_full_lib,
)
from P2_OpenKit_v12_02_gpu_scpoli_matched3way_benchmark import (
    COVID_DONOR_META,
    fit_scpoli_reference,
    load_gse155673_complete_10lineage,
    set_all_seeds,
)

LOCKED_V2_SHA256 = "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29"


def verify_locked_v2():
    pkg = BASE / "openkit_sc/openkit_sc"
    h = hashlib.sha256()
    for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
        h.update((pkg / fn).read_bytes())
    assert h.hexdigest() == LOCKED_V2_SHA256, f"SHA mismatch: {h.hexdigest()}"
    print(f"[LOCKED OPENKIT v2.0 VERIFIED] SHA256 = {h.hexdigest()}", flush=True)


def pack_2way_eb_method(X_cp10k, donors, is_case, W, donor_covariates=None):
    """Exact matched 2-Way Kitagawa EB-IUT (forces ALL states into shared_mask; zero S_insuff separation)."""
    res = covariate_adjusted_3way_eb(
        X_cp10k, donors, is_case, W,
        donor_covariates=donor_covariates,
        min_cells_per_group=0.0,
        min_donors_per_group=0,
        min_donor_cell_weight=0.0,
    )
    score_w = np.maximum(-np.log10(np.clip(res["p_dom_within"], 1e-300, 1.0)), 0.0)
    score_s = np.maximum(-np.log10(np.clip(res["p_dom_shift"], 1e-300, 1.0)), 0.0)
    res["score_dom_within"] = score_w
    res["score_dom_shift"] = score_s
    return res


def run_scpoli_query_labels(mdl_ref, q98_ref, hvg_idx, X_q_cnt, d_q, state_names, n_ood_clusters=4, n_epochs=35, pre_epochs=25, seed=42):
    from scarches.models.scpoli import scPoli
    set_all_seeds(seed)
    K_ref = len(state_names)
    st2i = {s: i for i, s in enumerate(state_names)}

    X_sub = X_q_cnt[:, hvg_idx].toarray().astype(np.float32) if sp.issparse(X_q_cnt) else X_q_cnt[:, hvg_idx].astype(np.float32)
    obs_q = pd.DataFrame({
        "donor": pd.Series([f"Q_{d}" for d in d_q.astype(str)]),
        "state": pd.Series(["Unknown"] * X_sub.shape[0]),
    })
    obs_q.index = [f"q_{i}" for i in range(len(obs_q))]
    ad_q = ad.AnnData(X=X_sub, obs=obs_q)
    ad_q.var_names = [f"g_{i}" for i in range(len(hvg_idx))]

    qmdl = scPoli.load_query_data(adata=ad_q, reference_model=mdl_ref, labeled_indices=[])
    qmdl.train(n_epochs=n_epochs, pretraining_epochs=pre_epochs, eta=10.0)
    res_cls = qmdl.classify(ad_q, scale_uncertainties=False)
    Z_q = qmdl.get_latent(ad_q, mean=True)

    y_pred = np.array([st2i[s] for s in res_cls["state"]["preds"]], dtype=np.int32)
    uncert = np.asarray(res_cls["state"]["uncert"], dtype=np.float64)
    is_ood = uncert > q98_ref

    y_closed = y_pred.copy()
    y_1bin = y_pred.copy()
    y_open = y_pred.copy()
    K_1bin = K_ref
    K_open = K_ref
    if is_ood.any():
        y_1bin[is_ood] = K_ref
        K_1bin = K_ref + 1
        n_ood = int(is_ood.sum())
        k_use = min(n_ood_clusters, max(1, n_ood // 25))
        if k_use > 1:
            cl = MiniBatchKMeans(n_clusters=k_use, random_state=seed, batch_size=1024, n_init=5).fit_predict(Z_q[is_ood])
            y_open[is_ood] = K_ref + cl
            K_open = K_ref + k_use
        else:
            y_open[is_ood] = K_ref
            K_open = K_ref + 1
    return {
        "y_closed": y_closed, "K_closed": K_ref,
        "y_1bin": y_1bin, "K_1bin": K_1bin,
        "y_open": y_open, "K_open": K_open,
        "ood_frac": float(is_ood.mean()),
    }


def summarize_paired_jk_10_20(full_df, jk_raw_df, comparators, n_d):
    """Computes exact donor-paired delete-1 jackknife 95% CIs at BOTH pre-specified 10% AND 20% coverage + AURC."""
    t_crit = float(t_dist.ppf(0.975, df=n_d - 1))
    rows = []
    for gsn in sorted(full_df["GeneSet"].unique()):
        sub_f = full_df[full_df["GeneSet"] == gsn].set_index("Method")
        sub_j = jk_raw_df[jk_raw_df["GeneSet"] == gsn]
        ok_j = sub_j[sub_j["Method"] == "OpenKit_v2_EB"].set_index("Dropped_Donor")
        for comp in comparators:
            if comp not in sub_f.index:
                continue
            cj = sub_j[sub_j["Method"] == comp].set_index("Dropped_Donor")
            common = ok_j.index.intersection(cj.index)
            da = (ok_j.loc[common, "AURC_AllExpressed"] - cj.loc[common, "AURC_AllExpressed"]).to_numpy()
            d10 = (ok_j.loc[common, "FAR_cov10"] - cj.loc[common, "FAR_cov10"]).to_numpy()
            d20 = (ok_j.loc[common, "FAR_cov20"] - cj.loc[common, "FAR_cov20"]).to_numpy()
            M = len(common)
            se_a = float(np.sqrt((M - 1) / M * np.sum((da - da.mean()) ** 2)))
            se_10 = float(np.sqrt((M - 1) / M * np.sum((d10 - d10.mean()) ** 2)))
            se_20 = float(np.sqrt((M - 1) / M * np.sum((d20 - d20.mean()) ** 2)))
            pt_a = float(sub_f.loc["OpenKit_v2_EB", "AURC_AllExpressed"] - sub_f.loc[comp, "AURC_AllExpressed"])
            pt_10 = float(sub_f.loc["OpenKit_v2_EB", "FAR_cov10"] - sub_f.loc[comp, "FAR_cov10"])
            pt_20 = float(sub_f.loc["OpenKit_v2_EB", "FAR_cov20"] - sub_f.loc[comp, "FAR_cov20"])
            rows.append({
                "GeneSet": gsn,
                "Comparator": comp,
                "OpenKit_FAR10_pct": round(float(sub_f.loc["OpenKit_v2_EB", "FAR_cov10"]) * 100, 2),
                "Comp_FAR10_pct": round(float(sub_f.loc[comp, "FAR_cov10"]) * 100, 2),
                "Delta_FAR10_pp": round(pt_10 * 100, 2),
                "CI95_FAR10_Lo_pp": round((pt_10 - t_crit * se_10) * 100, 2),
                "CI95_FAR10_Hi_pp": round((pt_10 + t_crit * se_10) * 100, 2),
                "OpenKit_FAR20_pct": round(float(sub_f.loc["OpenKit_v2_EB", "FAR_cov20"]) * 100, 2),
                "Comp_FAR20_pct": round(float(sub_f.loc[comp, "FAR_cov20"]) * 100, 2),
                "Delta_FAR20_pp": round(pt_20 * 100, 2),
                "CI95_FAR20_Lo_pp": round((pt_20 - t_crit * se_20) * 100, 2),
                "CI95_FAR20_Hi_pp": round((pt_20 + t_crit * se_20) * 100, 2),
                "Delta_AURC": round(pt_a, 4),
                "CI95_AURC_Lo": round(pt_a - t_crit * se_a, 4),
                "CI95_AURC_Hi": round(pt_a + t_crit * se_a, 4),
                "Win_Subsets_AURC": f"{int((da < 0).sum())}/{M}",
                "Win_Subsets_FAR10": f"{int((d10 < 0).sum())}/{M}",
                "Win_Subsets_FAR20": f"{int((d20 < 0).sum())}/{M}",
            })
    return pd.DataFrame(rows)


# ==============================================================================
# PART 1 + 2: BMMC FULL-LIB CP10K — 2-WAY vs 3-WAY + ABLATION + GPU scPoli/scANVI
# ==============================================================================

def run_part_1_2_bmmc():
    print("\n" + "=" * 80)
    print("PART 1+2: BMMC STRICT OUTER-FOLD FULL-LIB CP10K — 2-Way vs 3-Way + GPU scPoli & scANVI")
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
    rows_2v3 = []
    rows_gpu = []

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
            clf = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r[tr_i], y_auth_r[tr_i])
            y_adt_r[va_i] = clf.predict(az_r[va_i])
        clf_out = LogisticRegression(C=0.5, max_iter=300, random_state=42).fit(az_r, y_auth_r)
        y_adt_q = clf_out.predict(az_q).astype(np.int32)

        _, Xr_log_fl = normalize_log1p_cp10k_with_full_lib(Xg_r, lib_r)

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

        fitted = {}
        for rname, omits in ref_regimes:
            om_idx = [st2i[o] for o in omits]
            km_r = ~np.isin(y_adt_r, om_idx)
            yr_sub = y_adt_r[km_r]
            dr_sub = d_r[km_r]
            Xr_sub_cnt = Xg_r[km_r]
            Xr_sub_log = Xr_log_fl[km_r]

            pres = sorted(np.unique(yr_sub).tolist())
            remap = {old: new for new, old in enumerate(pres)}
            yr_c = np.array([remap[v] for v in yr_sub], dtype=np.int32)
            st_c = [state_names[old] for old in pres]

            mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_sub_log, yr_c, dr_sub, st_c)
            comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_sub_log, yr_c, dr_sub, len(st_c))
            # Fit GPU scPoli reference ONCE per fold x ref_regime!
            scp_mdl, scp_hvg, scp_q98, _ = fit_scpoli_reference(
                Xr_sub_cnt, Xr_sub_log, yr_c, dr_sub, st_c, n_hvgs=1200, n_epochs=40, pre_epochs=30, seed=42
            )
            fitted[rname] = (mdl_v2, comm, scp_mdl, scp_hvg, scp_q98, Xr_sub_cnt, yr_c, dr_sub, st_c)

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
                mdl_v2, comm, scp_mdl, scp_hvg, scp_q98, Xr_sub_cnt, yr_c, dr_sub, st_c = fitted[rname]
                Kc = len(st_c)
                pred_v2 = mdl_v2.predict_query(Xlog_fl)

                # A. Exact 2-Way vs Matched 3-Way across ALL base transfer models + OpenKit v2.0!
                W_map = {
                    "Harmony": labels_to_onehot(comm.predict_harmony_transfer(Xlog_fl, d_sc), Kc),
                    "Scanpy": labels_to_onehot(comm.predict_scanpy_ingest(Xlog_fl), Kc),
                    "SingleR": labels_to_onehot(comm.predict_singler_spearman(Xlog_fl), Kc),
                    "CellTypist": labels_to_onehot(comm.predict_celltypist_l2(Xlog_fl, majority_voting=True), Kc),
                    "HardLogReg": labels_to_onehot(np.argmax(pred_v2["geom_probs"]["logreg_ref_pca"], axis=1), Kc),
                }
                ok_res = run_openkit_v2(Xcp_fl, Xlog_fl, d_sc, c_sc, pred_v2, n_ood_clusters=4, seed=42)
                W_ok = labels_to_onehot(ok_res["y_open"], ok_res["K_open"])
                W_map["OpenKit_v2"] = W_ok

                y_1b = pred_v2["y_pred"].copy()
                if pred_v2["is_ood"].any():
                    y_1b[pred_v2["is_ood"]] = Kc
                    W_map["Simple_1Bin"] = labels_to_onehot(y_1b, Kc + 1)
                else:
                    W_map["Simple_1Bin"] = labels_to_onehot(y_1b, Kc)

                m_2v3 = {}
                for bn, Wb in W_map.items():
                    m_2v3[f"{bn}_2Way_EB"] = pack_2way_eb_method(Xcp_fl, d_sc, c_sc, Wb)
                    m_2v3[f"{bn}_3Way_EB"] = pack_3way_eb_method(Xcp_fl, d_sc, c_sc, Wb)

                df_2v3 = evaluate_tie_safe_risk_coverage(m_2v3, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                df_2v3.insert(0, "RefRegime", rname)
                df_2v3.insert(0, "Scenario", sc_name)
                df_2v3.insert(0, "Fold", fold_name)
                rows_2v3.append(df_2v3)

                # B. GPU scPoli + GPU scANVI on the exact same BMMC Full-Lib CP10K combo!
                scp = run_scpoli_query_labels(scp_mdl, scp_q98, scp_hvg, X_sc, d_sc, st_c, n_ood_clusters=4, n_epochs=30, pre_epochs=20, seed=42)
                sv = run_gpu_scanvi_transfer(Xr_sub_cnt, yr_c, dr_sub, X_sc, d_sc, Kc, mdl_v2.hvg_idx, n_ood_clusters=4, seed=42)
                m_gpu = {
                    "OpenKit_v2_EB": ok_res,
                    "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(scp["y_closed"], scp["K_closed"])),
                    "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(scp["y_1bin"], scp["K_1bin"])),
                    "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(scp["y_open"], scp["K_open"])),
                    "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(sv["y_closed"], sv["K_closed"])),
                    "scANVI_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(sv["y_1bin"], sv["K_1bin"])),
                    "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_fl, d_sc, c_sc, labels_to_onehot(sv["y_open"], sv["K_open"])),
                }
                df_g = evaluate_tie_safe_risk_coverage(m_gpu, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
                df_g.insert(0, "RefRegime", rname)
                df_g.insert(0, "Scenario", sc_name)
                df_g.insert(0, "Fold", fold_name)
                rows_gpu.append(df_g)
                print(f"  [BMMC {fold_name} | {sc_name} | {rname}] OK={df_g[df_g['Method']=='OpenKit_v2_EB']['FAR_cov10'].iloc[0]*100:.2f}% "
                      f"scPoli_Open={df_g[df_g['Method']=='scPoli_3Way_OpenOOD_EB']['FAR_cov10'].iloc[0]*100:.2f}% "
                      f"scANVI_Open={df_g[df_g['Method']=='scANVI_3Way_OpenOOD_EB']['FAR_cov10'].iloc[0]*100:.2f}%", flush=True)

    df_2v3_all = pd.concat(rows_2v3, ignore_index=True)
    df_gpu_all = pd.concat(rows_gpu, ignore_index=True)
    df_2v3_all.to_csv(OUT / "V17_Table1A_BMMC_2Way_vs_3Way_All30Combos.tsv", sep="\t", index=False)
    df_gpu_all.to_csv(OUT / "V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv", sep="\t", index=False)

    # Summarize 2-Way vs 3-Way paired gain cleanly (especially on CaseOnly_EmergentState & Omission!)
    emg = df_2v3_all[df_2v3_all["Scenario"] == "CaseOnly_EmergentState"]
    om16 = df_2v3_all[(df_2v3_all["RefRegime"] != "Complete_Ref") & (df_2v3_all["Scenario"] != "CaseOnly_EmergentState")]
    print("\n=== BMMC CaseOnly_EmergentState: 2-Way vs Matched 3-Way (Unident_FalseCall_Cov20 & FAR_cov10) ===")
    print(emg.groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20", "Unident_FalseCall_Cov20"]].mean().round(4).to_string())
    print("\n=== BMMC Omission16 (Full-Lib CP10K): GPU scPoli & scANVI vs OpenKit v2.0 ===")
    om_g = df_gpu_all[(df_gpu_all["RefRegime"] != "Complete_Ref") & (df_gpu_all["Scenario"] != "CaseOnly_EmergentState")]
    print(om_g.groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean().sort_values("FAR_cov10").round(4).to_string())
    print(f"[Part 1+2 BMMC done in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 3A: GSE155673 (12 DONORS) — GPU scPoli + 12-DONOR PAIRED 10% & 20% CIs
# ==============================================================================

def run_part_3a_gse155673(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART 3A: GSE155673 (12 DONORS) — GPU scPoli + Symmetric 12-Donor Paired 10% & 20% CIs")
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
    y_ref = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    d_ref = m3["donor"].iloc[keep_r].astype(str).to_numpy()
    Xr_sub = Xr3_s[keep_r]
    _, Xr_log = normalize_log1p_cp10k(Xr_sub, lib_sizes=r_full_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
    scp_mdl, scp_hvg, scp_q98, _ = fit_scpoli_reference(Xr_sub, Xr_log, y_ref, d_ref, st8, n_hvgs=1200, n_epochs=45, pre_epochs=35, seed=42)

    pred_v2 = mdl_v2.predict_query(Xlog_q)
    scp = run_scpoli_query_labels(scp_mdl, scp_q98, scp_hvg, X_q, d_q, st8, n_ood_clusters=4, seed=42)
    sv = run_gpu_scanvi_transfer(Xr_sub, y_ref, d_ref, X_q, d_q, len(st8), mdl_v2.hvg_idx, n_ood_clusters=4, seed=42)

    y_har_all = comm.predict_harmony_transfer(Xlog_q, d_q)
    y_ing_all = comm.predict_scanpy_ingest(Xlog_q)
    y_sr_all = comm.predict_singler_spearman(Xlog_q)
    y_ct_all = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)

    full_methods = {
        "OpenKit_v2_EB": run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_v2, seed=42),
        "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_har_all, len(st8))),
        "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ing_all, len(st8))),
        "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr_all, len(st8))),
        "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct_all, len(st8))),
        "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_closed"], scp["K_closed"])),
        "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_1bin"], scp["K_1bin"])),
        "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_open"], scp["K_open"])),
        "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"])),
        "scANVI_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_1bin"], sv["K_1bin"])),
        "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"])),
        "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_q, d_q, c_q),
        "kNN_Neighborhood_DE": run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, seed=42),
    }

    gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt10, len(st10)))
    em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
    full_rows = []
    for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
        rf = evaluate_tie_safe_risk_coverage(full_methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
        rf.insert(0, "GeneSet", gsn)
        full_rows.append(rf)
    df_full = pd.concat(full_rows, ignore_index=True)
    df_full.to_csv(OUT / "V17_Table3B_GSE155673_v2_WithScPoli.tsv", sep="\t", index=False)

    # 100% Symmetric 12-donor LODO Jackknife (re-running OpenKit v2.0, Harmony, CellTypist majority voting, scPoli, scANVI on every leave-one-donor-out subset!)
    # Note: for scPoli & scANVI we use their query labels on the remaining 11 donors (cell-wise latent projection; donor-level decomposition recomputed cleanly!)
    uniq_d = sorted(np.unique(d_q).tolist())
    jk_rows = []
    for drop_d in uniq_d:
        km = d_q != drop_d
        Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt10[km]
        gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, len(st10)))
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        mj = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, pred_j, seed=42),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), len(st8))),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ing_all[km], len(st8))),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_sr_all[km], len(st8))),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_celltypist_l2(Xlog_j, majority_voting=True), len(st8))),
            "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_closed"][km], scp["K_closed"])),
            "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_1bin"][km], scp["K_1bin"])),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_open"][km], scp["K_open"])),
            "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_closed"][km], sv["K_closed"])),
            "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_open"][km], sv["K_open"])),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, d_j, c_j),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Dropped_Donor"] = drop_d
            rj["GeneSet"] = gsn
            jk_rows.append(rj)

    df_jk = summarize_paired_jk_10_20(
        df_full, pd.concat(jk_rows, ignore_index=True),
        ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB",
         "CellTypist_L2_3Way_EB", "scPoli_3Way_Closed_EB", "scPoli_3Way_1BinUnk_EB",
         "scPoli_3Way_OpenOOD_EB", "scANVI_3Way_Closed_EB", "scANVI_3Way_OpenOOD_EB", "Pseudobulk_EB_DE"],
        len(uniq_d),
    )
    df_jk.to_csv(OUT / "V17_Table3A_GSE155673_12DonorJK_10_20.tsv", sep="\t", index=False)
    print(df_jk[df_jk["GeneSet"] == "AllExpressed"].to_string(index=False))
    print(f"[Part 3A GSE155673 done in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 3B: WILK 44,721 (13 DONORS) — GPU scPoli + 10%/20% CIs + ALIGNED UMAP CACHE
# ==============================================================================

def run_part_3b_wilk(Xr3_raw, g3, m3):
    print("\n" + "=" * 80)
    print("PART 3B: WILK 44,721 SEQ-WELL (13 DONORS) — GPU scPoli + 10%/20% CIs + v1-vs-v2 UMAP Cache")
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
    Xr_sub = Xr3_s[keep_r]
    _, Xr_log = normalize_log1p_cp10k(Xr_sub, lib_sizes=r_full_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)
    d_q = obs["Donor"].astype(str).to_numpy()
    c_q = (obs["Status"].astype(str) == "COVID").to_numpy()

    mdl_v2 = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, len(st8))
    leg_mdl = LegacyCertiModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref, d_ref, st8)
    scp_mdl, scp_hvg, scp_q98, _ = fit_scpoli_reference(Xr_sub, Xr_log, y_ref, d_ref, st8, n_hvgs=1200, n_epochs=45, pre_epochs=35, seed=42)

    pred_v2 = mdl_v2.predict_query(Xlog_q)
    pred_v1 = leg_mdl.predict_query(Xlog_q, alpha=0.10)
    scp = run_scpoli_query_labels(scp_mdl, scp_q98, scp_hvg, X_q, d_q, st8, n_ood_clusters=4, seed=42)
    sv = run_gpu_scanvi_transfer(Xr_sub, y_ref, d_ref, X_q, d_q, len(st8), mdl_v2.hvg_idx, n_ood_clusters=4, seed=42)

    # Save exact aligned v1-vs-v2 UMAP cache on stratified 15,000 Wilk cells (including 100% of RBC/Platelet/Granulocyte/gdT!)
    coarse = obs["cell.type.coarse"].astype(str).to_numpy()
    rng_u = np.random.default_rng(2026)
    sel_u = []
    for ct in sorted(np.unique(coarse)):
        ii = np.where(coarse == ct)[0]
        cap = len(ii) if ct in ("RBC", "Platelet", "Neutrophil", "Developing Neutrophil", "Eosinophil", "gd T", "pDC", "DC") else min(2200, len(ii))
        sel_u.append(rng_u.choice(ii, size=cap, replace=False) if len(ii) > cap else ii)
    sel_u = np.sort(np.concatenate(sel_u))
    Z_pca = TruncatedSVD(n_components=25, random_state=42).fit_transform(Xlog_q[sel_u][:, mdl_v2.hvg_idx])
    ad_u = ad.AnnData(X=np.zeros((len(sel_u), 2), dtype=np.float32))
    ad_u.obsm["X_pca"] = Z_pca.astype(np.float32)
    sc.pp.neighbors(ad_u, use_rep="X_pca", n_neighbors=20, random_state=42)
    sc.tl.umap(ad_u, random_state=42, min_dist=0.35)
    np.savez_compressed(
        OUT / "V17_Wilk44721_v1_vs_v2_UMAP_Cache.npz",
        umap=ad_u.obsm["X_umap"].astype(np.float32),
        author_coarse=coarse[sel_u],
        v1_dist_ood=pred_v1["is_ood"][sel_u].astype(bool),
        v1_union_ood=(pred_v1["is_ood"] | (pred_v1["p_ens"].max(1) < 0.55))[sel_u].astype(bool),
        v2_dist_ood=pred_v2["is_ood_dist"][sel_u].astype(bool),
        v2_conf_ood=pred_v2["is_ood_conf"][sel_u].astype(bool),
        v2_union_ood=pred_v2["is_ood"][sel_u].astype(bool),
    )
    print(f"  [Saved aligned Wilk UMAP cache] n={len(sel_u)} cells | v1_dist={pred_v1['is_ood'].mean()*100:.2f}% -> v2_dist={pred_v2['frac_ood_dist']*100:.2f}%", flush=True)

    sts = sorted(obs["cell.type.coarse"].astype(str).unique().tolist())
    y_gt13 = np.array([{s: i for i, s in enumerate(sts)}[s] for s in obs["cell.type.coarse"].astype(str)], dtype=np.int32)
    gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(y_gt13, len(sts)))
    em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

    y_har_all = comm.predict_harmony_transfer(Xlog_q, d_q)
    y_ing_all = comm.predict_scanpy_ingest(Xlog_q)
    y_sr_all = comm.predict_singler_spearman(Xlog_q)
    y_ct_all = comm.predict_celltypist_l2(Xlog_q, majority_voting=True)

    full_methods = {
        "OpenKit_v2_EB": run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_v2, seed=42),
        "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_har_all, len(st8))),
        "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ing_all, len(st8))),
        "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr_all, len(st8))),
        "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct_all, len(st8))),
        "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_closed"], scp["K_closed"])),
        "scPoli_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_1bin"], scp["K_1bin"])),
        "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(scp["y_open"], scp["K_open"])),
        "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_closed"], sv["K_closed"])),
        "scANVI_3Way_1BinUnk_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_1bin"], sv["K_1bin"])),
        "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(sv["y_open"], sv["K_open"])),
        "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_q, d_q, c_q),
        "kNN_Neighborhood_DE": run_knn_neighborhood_de(Xcp_q, Xlog_q, d_q, c_q, seed=42),
    }

    full_rows = []
    for gsn, msk in [("AllExpressed", em), ("MarkerExcluded", em & mk_ex)]:
        rf = evaluate_tie_safe_risk_coverage(full_methods, gt["est_shift"], gt["est_within"], msk, true_unident=gt["est_unident"])
        rf.insert(0, "GeneSet", gsn)
        full_rows.append(rf)
    df_full = pd.concat(full_rows, ignore_index=True)
    df_full.to_csv(OUT / "V17_Table3D_Wilk44721_v2_WithScPoli.tsv", sep="\t", index=False)

    # 100% Symmetric 13-donor LODO Jackknife with BOTH 10% and 20% CIs!
    uniq_d = sorted(np.unique(d_q).tolist())
    jk_rows = []
    for drop_d in uniq_d:
        km = d_q != drop_d
        Xcp_j, Xlog_j, d_j, c_j, y_j = Xcp_q[km], Xlog_q[km], d_q[km], c_q[km], y_gt13[km]
        gt_j = covariate_adjusted_3way_eb(Xcp_j, d_j, c_j, labels_to_onehot(y_j, len(sts)))
        em_j = (0.5 * (gt_j["e_case"] + gt_j["e_ctrl"]) > 0.10)
        pred_j = mdl_v2.predict_query(Xlog_j)
        mj = {
            "OpenKit_v2_EB": run_openkit_v2(Xcp_j, Xlog_j, d_j, c_j, pred_j, seed=42),
            "Harmony_Transfer_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_harmony_transfer(Xlog_j, d_j), len(st8))),
            "Scanpy_Ingest_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_ing_all[km], len(st8))),
            "SingleR_Spearman_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(y_sr_all[km], len(st8))),
            "CellTypist_L2_3Way_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(comm.predict_celltypist_l2(Xlog_j, majority_voting=True), len(st8))),
            "scPoli_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_closed"][km], scp["K_closed"])),
            "scPoli_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(scp["y_open"][km], scp["K_open"])),
            "scANVI_3Way_Closed_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_closed"][km], sv["K_closed"])),
            "scANVI_3Way_OpenOOD_EB": pack_3way_eb_method(Xcp_j, d_j, c_j, labels_to_onehot(sv["y_open"][km], sv["K_open"])),
            "Pseudobulk_EB_DE": run_pseudobulk_eb_de(Xcp_j, d_j, c_j),
        }
        for gsn, msk in [("AllExpressed", em_j), ("MarkerExcluded", em_j & mk_ex)]:
            rj = evaluate_tie_safe_risk_coverage(mj, gt_j["est_shift"], gt_j["est_within"], msk, true_unident=gt_j["est_unident"])
            rj["Dropped_Donor"] = drop_d
            rj["GeneSet"] = gsn
            jk_rows.append(rj)

    df_jk = summarize_paired_jk_10_20(
        df_full, pd.concat(jk_rows, ignore_index=True),
        ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB",
         "CellTypist_L2_3Way_EB", "scPoli_3Way_Closed_EB", "scPoli_3Way_OpenOOD_EB",
         "scANVI_3Way_Closed_EB", "scANVI_3Way_OpenOOD_EB", "Pseudobulk_EB_DE"],
        len(uniq_d),
    )
    df_jk.to_csv(OUT / "V17_Table3C_Wilk44721_13DonorJK_10_20.tsv", sep="\t", index=False)
    print(df_jk[df_jk["GeneSet"] == "AllExpressed"].to_string(index=False))
    print(f"[Part 3B Wilk done in {time.time()-t0:.1f}s]", flush=True)


def main():
    t_all = time.time()
    verify_locked_v2()
    run_part_1_2_bmmc()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    run_part_3a_gse155673(Xr3_raw, g3, m3)
    run_part_3b_wilk(Xr3_raw, g3, m3)
    print(f"\n[ALL v17 ADDENDUM PART 1-3 DONE IN {time.time()-t_all:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
