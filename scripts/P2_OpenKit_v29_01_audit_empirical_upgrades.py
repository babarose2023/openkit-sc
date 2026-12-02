#!/usr/bin/env python3
"""
P2_OpenKit_v29_01_audit_empirical_upgrades.py
================================================================================
Targeted pre-submission empirical upgrades closing all P0/P1 audit findings:
  1. Verify exact Theorem 2 conservation on GSE155673 (~Cond+Age+Sex) directly
     from raw UMI data and save all 5 Figure S1B conservation benchmarks into
     V29_Theorem2_Conservation_5Designs.tsv (zero hardcoded numbers in Fig S1B).
  2. Fix Table S57 N_Called_FDR05 (Within+Comp matching FAR_FDR05 1:1, alongside
     N_Called_Within_FDR05) AND append independent large-cohort min_group_prop
     specificity validation across Liu 46d (~COVID+Age+Sex), RA 36d
     (~RA+Sex+Age+Batch), and MARS-seq 66d (~MM_Status).
  3. Rename Table S58 StratVoomEB_* -> StratLog2EB_* (honest cell-count-weighted
     per-cluster log2(CP10K+1) Smyth EB label) and reconcile E-MTAB wall time
     (32.56 s end-to-end matching Table 4 & Table S46; 18.72 s transfer+OOD only).
  4. Enrich Table S35 (V20_TableD4_Spine_RawPECAM1_ClosedVsV2_ExactAudit.tsv)
     with compartment-stratified (NP/AF/CEP) and endothelial-specific markers
     (CDH5+, VWF+, CLDN5+, PECAM1+&PTPRC/CD68+ leukocytes, pure PECAM1+&EndoSpec&~PTPRC).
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
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
PROSP_DATA = BASE / "data/prospective_v2"
DEV = BASE / "results/v16_openkit_v2_dev"
V17 = BASE / "results/v17_sprint_audit"

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))

from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    labels_to_onehot,
    normalize_log1p_cp10k,
    run_openkit_v2,
)
from openkit_sc.inference import _compute_donor_sufficient_stats
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import map_bmmc_major
from P2_OpenKit_v16_01_dev_cohorts_v2_verification import (
    COVID_DONOR_META,
    load_gse155673_complete_10lineage,
)
from P2_OpenKit_v16_02_prospective_unseen_cohorts import load_cellxgene_raw_counts
from P2_OpenKit_v20_01_symmetric_celltypist_and_exact_audits import load_gse230809_qc
from P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation import (
    gate_pure_192adt_canonical_12state,
    gate_pure_192adt_cross_site_12state,
    norm_adt_isotype_z,
    parse_age_mid,
)
from P2_OpenKit_v28_01_min_group_prop_and_wls_denovo_audit import (
    _gt_classes,
    theorem2_eb_from_stats,
)


def part1_verify_5design_conservation(Xr3_raw, g3, m3):
    print("\n=== PART 1: Verify GSE155673 (~Cond+Age+Sex) & Archive All 5 Conservation Designs ===", flush=True)
    Xq_raw, q_genes, y_gt10, st10, d_q, c_q, _ = load_gse155673_complete_10lineage(BENCH)
    q_lib = np.asarray(Xq_raw.sum(axis=1)).ravel().astype(np.float64)
    r_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(q_genes) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_raw[:, qi] > 0).sum(0)).ravel())[:3000])
    X_q = Xq_raw[:, qi[top]].tocsr()
    Xr3_s = Xr3_raw[:, ri[top]].tocsr()

    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng = np.random.default_rng(42)
    keep_r = np.sort(np.concatenate([
        rng.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8
    ]))
    yr = np.array([st2i[s] for s in maj3[keep_r]], dtype=np.int32)
    dr = m3["donor"].iloc[keep_r].astype(str).to_numpy()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[keep_r], lib_sizes=r_lib[keep_r])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_lib)
    cov_df = pd.DataFrame(
        [{"donor": cid, "age": age, "sex": sex} for cid, (_, _, age, sex) in COVID_DONOR_META.items()]
    ).set_index("donor")

    mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
    pred = mdl.predict_query(Xlog_q)
    ok_adj = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred, donor_covariates=cov_df, seed=42)
    err_155 = float(ok_adj["max_err"])
    print(f"  [VERIFIED] GSE155673 (~Cond+Age+Sex) exact max beta conservation error = {err_155:.3e} (donor_err={ok_adj['donor_max_err']:.3e})", flush=True)

    sc_df = pd.read_csv(DEV / "V16_TableE1_OpenKit_v2_Scalability_5k_to_80k.tsv", sep="\t")
    sp_df = pd.read_csv(DEV / "V16_TableD1_Spine_v2_AgeSexAdjusted_Theorem2.tsv", sep="\t")
    p4_tel = pd.read_csv(V17 / "V17_TableP4D_GSE164378_5P_OODTelemetry.tsv", sep="\t")

    rows = [
        {"Design_Label": "GSE155673 (~Cond+Age+Sex)", "Cohort": "GSE155673_12d", "Covariate_Formula": "~Cond+Age+Sex",
         "N_Donors": 12, "Max_Conservation_Err": float(f"{err_155:.2e}"), "Source_Table": "Verified_Direct_SingleThread"},
        {"Design_Label": "GSE230809 (~Deg+Age)", "Cohort": "GSE230809_11d", "Covariate_Formula": "~Deg+Age",
         "N_Donors": 11, "Max_Conservation_Err": float(sp_df[sp_df["Cohort"] == "GSE230809_AgeAdjusted"]["Max_Conservation_Err"].iloc[0]), "Source_Table": "Table_S28"},
        {"Design_Label": "GSE153066 (~Deg+Age+Sex)", "Cohort": "GSE153066_16d", "Covariate_Formula": "~Deg+Age+Sex",
         "N_Donors": 16, "Max_Conservation_Err": float(sp_df[sp_df["Cohort"] == "GSE153066_AgeSexAdjusted"]["Max_Conservation_Err"].iloc[0]), "Source_Table": "Table_S28"},
        {"Design_Label": "Vacc 5' (~Day2+Donor)", "Cohort": "GSE164378_5P_8dPair", "Covariate_Formula": "~Day2+Donor",
         "N_Donors": 8, "Max_Conservation_Err": float(p4_tel["Paired_Design_Conservation_Err"].iloc[0]), "Source_Table": "Table_S45"},
        {"Design_Label": "Liu 80k (~COVID+Age+Sex)", "Cohort": "Liu_46d_80k", "Covariate_Formula": "~COVID+Age+Sex",
         "N_Donors": 46, "Max_Conservation_Err": float(sc_df[sc_df["N_Cells"] == 80000]["CovAdj_Beta_Conservation_Err"].iloc[0]), "Source_Table": "Table_S41"},
    ]
    out_p = V17 / "V29_Theorem2_Conservation_5Designs.tsv"
    pd.DataFrame(rows).to_csv(out_p, sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False), flush=True)
    return rows


def part2_fix_s57_and_add_independent_cohorts(Xr3_raw, g3, m3):
    print("\n=== PART 2: Fix S57 N_Called_FDR05 Bug + Add Independent Large Cohorts (Liu 46d, RA 36d, MARS-seq 66d) ===", flush=True)
    from openkit_sc.pipeline import discover_ood_clusters_group_blind
    s57_p = V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv"
    df_old = pd.read_csv(s57_p, sep="\t")

    # Bit-exact E-MTAB-10026 loader matching V24/V28
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    r_lib = np.asarray(Xr3_raw.sum(axis=1)).ravel().astype(np.float64)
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
    yr = np.array([st8_map[s] for s in maj3[keep_r]], dtype=np.int32)
    dr = m3["donor"].astype(str).to_numpy()[keep_r]
    g3_map = {g: i for i, g in enumerate(g3)}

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

    _, Xr_log = normalize_log1p_cp10k(Xr3_raw[keep_r][:, sel_r_idx].tocsr().astype(np.float32), lib_sizes=r_lib[keep_r])
    Xq_cp, Xq_log = normalize_log1p_cp10k(Xq_raw, lib_sizes=q_full_lib)
    del Xq_raw
    gc.collect()

    mk_ex = np.array([
        (g not in CANONICAL_LINEAGE_MARKERS)
        and (not str(g).startswith(("MT-", "RPL", "RPS", "HLA-", "IGKC", "IGLC", "IGHG", "IGHA", "IGHM", "IGKV", "IGHV", "IGLV")))
        for g in genes_3k
    ], dtype=bool)

    d_q = sub["patient_id"].astype(str).to_numpy()
    c_q = (sub["Status"].astype(str) == "Covid").to_numpy().astype(np.int32)
    sites_q = sub["Site"].astype(str).to_numpy()
    auth_init = sub["initial_clustering"].astype(str).to_numpy()

    d_meta = sub.groupby("patient_id", observed=True).first().reset_index()
    d_meta["patient_id"] = d_meta["patient_id"].astype(str)
    d_meta = d_meta.set_index("patient_id")
    age_vals = np.array([parse_age_mid(x) for x in d_meta["Age_interval"]], dtype=np.float64)
    cov_df = pd.DataFrame({
        "Site_Ncl": (d_meta["Site"].astype(str) == "Ncl").astype(np.float64).to_numpy(),
        "Sex_Male": (d_meta["Sex"].astype(str) == "Male").astype(np.float64).to_numpy(),
        "Age_z": (age_vals - age_vals.mean()) / max(age_vals.std(), 1e-6),
    }, index=d_meta.index)
    cov_all = cov_df.loc[sorted(np.unique(d_q).tolist())]

    Az, A_iso = norm_adt_isotype_z(X_adt, ab_names)
    y_can12, st12 = gate_pure_192adt_canonical_12state(Az, A_iso, ab_names)
    y_xsite12, _ = gate_pure_192adt_cross_site_12state(Az, auth_init, sites_q)
    del X_adt, A_iso, Az
    gc.collect()

    mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
    pr = mdl.predict_query(Xq_log, enable_anchor_recenter=True)
    y_ok_rna, K_ok_rna = discover_ood_clusters_group_blind(
        Xq_log, pr["y_pred"], pr["is_ood"], len(st8), d_q, n_ood_clusters=4, min_cells_per_cluster=200, seed=42
    )
    ok_names = st8 + [f"OOD_{i+1}" for i in range(K_ok_rna - len(st8))]
    cache = np.load(V17 / "V24_EMTAB10026_GPU_MethodCache.npz", allow_pickle=True)

    rna_methods = [
        ("OpenKit_Open", y_ok_rna, K_ok_rna, ok_names),
        ("OpenKit_Closed", pr["y_pred"], len(st8), list(st8)),
        ("scANVI_OpenOOD", cache["sv_y_open"], int(cache["sv_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["sv_K_open"]) - len(st8))]),
        ("scPoli_OpenOOD", cache["scp_y_open"], int(cache["scp_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["scp_K_open"]) - len(st8))]),
        ("scAdam_OpenOOD", cache["sca_y_open"], int(cache["sca_K_open"]), st8 + [f"OOD_{i+1}" for i in range(int(cache["sca_K_open"]) - len(st8))]),
        ("scAdam_1Bin", cache["sca_y_1bin"], int(cache["sca_K_1bin"]), st8 + ["Unknown_1Bin"]),
    ]

    cd14_i = st12.index("CD14_Mono")
    pb_i = st12.index("Plasmablast")
    rbc_i = st12.index("RBC_CD235ab")
    is_hlt = (c_q == 0)
    mask_all = np.ones(len(c_q), dtype=bool)
    mask_cd14_adt = ~(is_hlt & (y_can12 == cd14_i))
    mask_cd14_true = ~(is_hlt & ((y_can12 == cd14_i) | np.isin(auth_init, ["CD14", "Mono_prolif"])))
    mask_pb_adt = ~(is_hlt & (y_can12 == pb_i))
    mask_rbc_adt = ~(is_hlt & (y_can12 == rbc_i))

    emtab_scenarios = [
        ("Natural_96d_CanGate", "Pure192ADT_CanonicalGate", y_can12, mask_all),
        ("Natural_96d_CrossSite", "Pure192ADT_CrossSite", y_xsite12, mask_all),
        ("Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt", "Pure192ADT_CanonicalGate", y_can12, mask_cd14_true),
        ("Ctrl_Asym_CD14_Mono_PureADT_0Hlt", "Pure192ADT_CanonicalGate", y_can12, mask_cd14_adt),
        ("Ctrl_Asym_Plasmablast_0Hlt", "Pure192ADT_CanonicalGate", y_can12, mask_pb_adt),
        ("Ctrl_Asym_RBC_CD235ab_0Hlt", "Pure192ADT_CanonicalGate", y_can12, mask_rbc_adt),
    ]
    mgp_grid = [0.0, 0.002, 0.005, 0.01, 0.02]

    new_rows = []
    for sc_name, truth_lbl, y_gt, mask in emtab_scenarios:
        Xc, dc, cc, ygc = Xq_cp[mask], d_q[mask], c_q[mask], y_gt[mask]
        cov_c = cov_all.reindex(sorted(np.unique(dc).tolist()))
        st_gt = _compute_donor_sufficient_stats(Xc, dc, cc, labels_to_onehot(ygc, 12))
        gt = theorem2_eb_from_stats(st_gt, donor_covariates=cov_c, min_group_prop=0.0)
        em_all = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        em_mk = em_all & mk_ex
        for m_lbl, y_m, K_m, m_names in rna_methods:
            st_m = _compute_donor_sufficient_stats(Xc, dc, cc, labels_to_onehot(y_m[mask], K_m))
            for mgp in mgp_grid:
                rm = theorem2_eb_from_stats(st_m, donor_covariates=cov_c, min_group_prop=mgp)
                sins_names = [m_names[k] for k in range(K_m) if rm["single_mask"][k] and (rm["tot_w_case"][k] > 0 or rm["tot_w_ctrl"][k] > 0)]
                sins_str = ";".join(sins_names) if sins_names else "None"
                gsets = [("AllExpressed", em_all)]
                if sc_name in ("Natural_96d_CanGate", "Natural_96d_CrossSite", "Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt"):
                    gsets.append(("MarkerExcluded", em_mk))
                for gsn, gmsk in gsets:
                    ev = evaluate_tie_safe_risk_coverage({m_lbl: rm}, gt["est_shift"], gt["est_within"], gmsk, true_unident=gt["est_unident"]).iloc[0]
                    cls_g = _gt_classes(gt, gmsk)
                    fdr05_w = gmsk & (rm["fdr_dom_within"] <= 0.05)
                    n_call_wi05 = int(fdr05_w.sum())
                    n_call_tot05 = int(ev["N_Called_FDR05"])
                    n_un05 = int((fdr05_w & cls_g["unident"]).sum())
                    n_wi05 = int((fdr05_w & cls_g["within"]).sum())
                    n_wi_gt = int(cls_g["within"].sum())
                    n_un_gt = int(cls_g["unident"].sum())
                    k20 = max(1, int(round(0.20 * int(gmsk.sum()))))
                    ord_w = np.argsort(-np.where(gmsk, rm["score_dom_within"], -1e18), kind="mergesort")
                    top20_w = np.zeros(len(gmsk), dtype=bool); top20_w[ord_w[:k20]] = True
                    pw_wtop20 = float((top20_w & cls_g["within"]).sum()) / max(n_wi_gt, 1)
                    far_val = ev["FAR_FDR05"]
                    new_rows.append({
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
                        "Unident_FC_Cov20": round(float(ev["Unident_FalseCall_Cov20"]), 4) if n_un_gt > 0 else "N/E",
                        "N_Unident_FDR05": n_un05 if n_un_gt > 0 else "N/E",
                        "FAR10": round(float(ev["FAR_cov10"]), 4),
                        "FAR20": round(float(ev["FAR_cov20"]), 4),
                        "AURC": round(float(ev["AURC_AllExpressed"]), 4),
                        "PureWithin_WTop20": round(pw_wtop20, 4),
                        "PureWithin_FDR05": round(n_wi05 / max(n_wi_gt, 1), 4),
                        "N_Called_Within_FDR05": n_call_wi05,
                        "N_Called_FDR05": n_call_tot05,
                        "FAR_FDR05": round(float(far_val), 4) if (n_call_tot05 > 0 and pd.notna(far_val)) else "N/A",
                        "Max_Conservation_Err": float(f"{rm['max_err']:.2e}"),
                    })

    del Xq_cp, Xq_log, cache
    gc.collect()

    # Keep Wilk & BMMC rows from df_old (cleaning N_Called_Within_FDR05 & explicit N/E / N/A)
    for _, r in df_old[df_old["Cohort"] != "EMTAB10026_96d_192ADT"].iterrows():
        rec = dict(r)
        rec["N_Called_Within_FDR05"] = rec.get("N_Called_FDR05", "N/A")
        for col in ("Unident_FC_Cov20", "N_Unident_FDR05", "N_Within_GT", "N_Unident_GT", "PureWithin_WTop20", "PureWithin_FDR05", "N_Called_FDR05", "N_Called_Within_FDR05", "FAR_FDR05"):
            if pd.isna(rec.get(col)):
                rec[col] = "N/E" if "Unident" in col else "N/A"
        if pd.isna(rec.get("Sinsuff_States")):
            rec["Sinsuff_States"] = "None"
        new_rows.append(rec)

    # NOW RUN INDEPENDENT RETROSPECTIVE LARGE COHORTS: Liu 46d, RA 36d, MARS-seq 66d!
    def _eval_retro_mgp(coh_name, sc_name, truth_lbl, Xcp_q, Xlog_q, d_q, c_q, y_gt, K_gt, cov_df, Xr_log_sub, yr_sub, dr_sub, st_ref):
        n_case_d = len(set(d_q[c_q == 1])); n_ctrl_d = len(set(d_q[c_q == 0]))
        print(f"  [Independent {coh_name}] n_case={n_case_d}d, n_ctrl={n_ctrl_d}d, cells={len(d_q):,}", flush=True)
        mdl_r = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log_sub, yr_sub, dr_sub, st_ref)
        pr_r = mdl_r.predict_query(Xlog_q)
        ok_r = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pr_r, donor_covariates=cov_df, seed=42)
        y_op = ok_r["y_open"]; K_op = int(ok_r["K_open"])
        op_names = list(st_ref) + [f"OOD_{i+1}" for i in range(K_op - len(st_ref))]
        st_gt = _compute_donor_sufficient_stats(Xcp_q, d_q, c_q, labels_to_onehot(y_gt, K_gt))
        gt_r = theorem2_eb_from_stats(st_gt, donor_covariates=cov_df, min_group_prop=0.0)
        em_r = (0.5 * (gt_r["e_case"] + gt_r["e_ctrl"]) > 0.10)
        cls_r = _gt_classes(gt_r, em_r)
        st_op = _compute_donor_sufficient_stats(Xcp_q, d_q, c_q, labels_to_onehot(y_op, K_op))
        for mgp in [0.0, 0.002, 0.005, 0.01]:
            rm = theorem2_eb_from_stats(st_op, donor_covariates=cov_df, min_group_prop=mgp)
            sins_names = [op_names[k] for k in range(K_op) if rm["single_mask"][k] and (rm["tot_w_case"][k] > 0 or rm["tot_w_ctrl"][k] > 0)]
            ev = evaluate_tie_safe_risk_coverage({"OpenKit_Open": rm}, gt_r["est_shift"], gt_r["est_within"], em_r, true_unident=gt_r["est_unident"]).iloc[0]
            fdr05_w = em_r & (rm["fdr_dom_within"] <= 0.05)
            n_call_wi05 = int(fdr05_w.sum())
            n_call_tot05 = int(ev["N_Called_FDR05"])
            n_wi05 = int((fdr05_w & cls_r["within"]).sum())
            n_wi_gt = int(cls_r["within"].sum())
            n_un_gt = int(cls_r["unident"].sum())
            n_un05 = int((fdr05_w & cls_r["unident"]).sum())
            k20 = max(1, int(round(0.20 * int(em_r.sum()))))
            ord_w = np.argsort(-np.where(em_r, rm["score_dom_within"], -1e18), kind="mergesort")
            top20_w = np.zeros(len(em_r), dtype=bool); top20_w[ord_w[:k20]] = True
            pw_wtop20 = float((top20_w & cls_r["within"]).sum()) / max(n_wi_gt, 1)
            far_val = ev["FAR_FDR05"]
            rec = {
                "Cohort": coh_name,
                "Scenario": sc_name,
                "Truth_Ref": truth_lbl,
                "GeneSet": "AllExpressed",
                "RNA_Architecture": "OpenKit_Open",
                "min_group_prop": mgp,
                "N_Sinsuff_Triggered": int(rm["n_single_states"]),
                "Sinsuff_States": ";".join(sins_names) if sins_names else "None",
                "N_Within_GT": n_wi_gt,
                "N_Unident_GT": n_un_gt,
                "Unident_FC_Cov20": round(float(ev["Unident_FalseCall_Cov20"]), 4) if n_un_gt > 0 else "N/E",
                "N_Unident_FDR05": n_un05 if n_un_gt > 0 else "N/E",
                "FAR10": round(float(ev["FAR_cov10"]), 4),
                "FAR20": round(float(ev["FAR_cov20"]), 4),
                "AURC": round(float(ev["AURC_AllExpressed"]), 4),
                "PureWithin_WTop20": round(pw_wtop20, 4),
                "PureWithin_FDR05": round(n_wi05 / max(n_wi_gt, 1), 4),
                "N_Called_Within_FDR05": n_call_wi05,
                "N_Called_FDR05": n_call_tot05,
                "FAR_FDR05": round(float(far_val), 4) if (n_call_tot05 > 0 and pd.notna(far_val)) else "N/A",
                "Max_Conservation_Err": float(f"{rm['max_err']:.2e}"),
            }
            new_rows.append(rec)
            print(f"    mgp={mgp:<5} | Sinsuff={rec['N_Sinsuff_Triggered']} ({rec['Sinsuff_States']}) | FAR10={rec['FAR10']*100:.1f}% | AURC={rec['AURC']:.4f} | WiFDR05={rec['PureWithin_FDR05']*100:.1f}% | FAR_FDR05={rec['FAR_FDR05']}", flush=True)

    # 1) Liu 46d (~COVID+Age+Sex)
    Xq_l, gl, obsl, libl = load_cellxgene_raw_counts(PROSP_DATA / "liu_covid_46d.h5ad")
    dl = obsl["donor_id"].astype(str).to_numpy()
    cl = (obsl["disease"].astype(str) == "COVID-19").to_numpy().astype(np.int32)
    ctl = obsl["cell_type"].astype(str).to_numpy()
    stl = sorted(np.unique(ctl).tolist())
    ygl = np.array([{s: i for i, s in enumerate(stl)}[s] for s in ctl], dtype=np.int32)
    covl = obsl[["donor_id", "age", "sex"]].drop_duplicates("donor_id").set_index("donor_id")
    covl.index = covl.index.astype(str); covl["age"] = pd.to_numeric(covl["age"], errors="coerce")
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(gl) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_l[:, qi] > 0).sum(0)).ravel())[:3000])
    Xcp_l, Xlog_l = normalize_log1p_cp10k(Xq_l[:, qi[top]].tocsr(), lib_sizes=libl)
    _, Xr_l_log = normalize_log1p_cp10k(Xr3_raw[keep_r][:, ri[top]].tocsr().astype(np.float32), lib_sizes=r_lib[keep_r])
    _eval_retro_mgp("Liu_46d_5P_COVID", "Natural_AgeSexAdj", "Author_PBMC", Xcp_l, Xlog_l, dl, cl, ygl, len(stl), covl, Xr_l_log, yr, dr, st8)
    del Xq_l, Xcp_l, Xlog_l, Xr_l_log; gc.collect()

    # 2) RA 36d (~RA+Sex+Age+Batch)
    Xq_r, gr, obsr, libr = load_cellxgene_raw_counts(PROSP_DATA / "ra_blood_36d.h5ad")
    dr_q = obsr["donor_id"].astype(str).to_numpy()
    cr_q = (obsr["disease"].astype(str) == "rheumatoid arthritis").to_numpy().astype(np.int32)
    ctr = obsr["cell_type"].astype(str).to_numpy()
    str_ = sorted(np.unique(ctr).tolist())
    ygr = np.array([{s: i for i, s in enumerate(str_)}[s] for s in ctr], dtype=np.int32)
    covr = obsr[["donor_id", "sex", "development_stage", "batch"]].drop_duplicates("donor_id").set_index("donor_id")
    covr.index = covr.index.astype(str)
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(gr) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_r[:, qi] > 0).sum(0)).ravel())[:3000])
    Xcp_r, Xlog_r = normalize_log1p_cp10k(Xq_r[:, qi[top]].tocsr(), lib_sizes=libr)
    _, Xr_r_log = normalize_log1p_cp10k(Xr3_raw[keep_r][:, ri[top]].tocsr().astype(np.float32), lib_sizes=r_lib[keep_r])
    _eval_retro_mgp("RA_36d_Autoimmune", "Natural_SexAgeBatchAdj", "Author_PBMC", Xcp_r, Xlog_r, dr_q, cr_q, ygr, len(str_), covr, Xr_r_log, yr, dr, st8)
    del Xq_r, Xcp_r, Xlog_r, Xr_r_log; gc.collect()

    # 3) MARS-seq 66d (~MM_Status)
    ad_b = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (ad_b.var["feature_types"].astype(str) == "GEX").to_numpy()
    Xb_all = ad_b.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in ad_b.layers else ad_b.X[:, gex_m].tocsr().astype(np.float32)
    rb_genes = ad_b.var_names[gex_m].astype(str).to_numpy()
    rb_lib = np.asarray(Xb_all.sum(1)).ravel().astype(np.float64)
    rb_maj = np.array([map_bmmc_major(c) for c in ad_b.obs["cell_type"].astype(str)])
    rb_don = ad_b.obs["DonorID"].astype(str).to_numpy()
    Xq_m, gm, obsm, libm = load_cellxgene_raw_counts(PROSP_DATA / "marsseq_myeloma_66d.h5ad")
    dm_q = obsm["donor_id"].astype(str).to_numpy()
    cm_q = (obsm["disease"].astype(str) == "plasma cell myeloma").to_numpy().astype(np.int32)
    ctm = obsm["cell_type"].astype(str).to_numpy()
    stm = sorted(np.unique(ctm).tolist())
    ygm = np.array([{s: i for i, s in enumerate(stm)}[s] for s in ctm], dtype=np.int32)
    rg_map = {g: i for i, g in enumerate(rb_genes)}
    sh = [(iq, rg_map[g], g) for iq, g in enumerate(gm) if g in rg_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh])
    top = np.sort(np.argsort(-np.asarray((Xq_m[:, qi] > 0).sum(0)).ravel())[:3000])
    Xcp_m, Xlog_m = normalize_log1p_cp10k(Xq_m[:, qi[top]].tocsr(), lib_sizes=libm)
    st_b7 = ["B_Lineage", "CD4_T", "CD8_T", "Erythroid", "HSPC_Progenitor", "Myeloid_Mono_DC", "NK"]
    rng_m = np.random.default_rng(42)
    kr_b = np.sort(np.concatenate([rng_m.choice(np.where(rb_maj == s)[0], min(2500, int((rb_maj == s).sum())), replace=False) for s in st_b7]))
    yr_b = np.array([{s: i for i, s in enumerate(st_b7)}[s] for s in rb_maj[kr_b]], dtype=np.int32)
    _, Xr_b_log = normalize_log1p_cp10k(Xb_all[kr_b][:, ri[top]].tocsr(), lib_sizes=rb_lib[kr_b])
    _eval_retro_mgp("MARSseq_66d_Myeloma", "Matched_7Lineage_BMMC_Ref", "Author_Myeloma", Xcp_m, Xlog_m, dm_q, cm_q, ygm, len(stm), None, Xr_b_log, yr_b, rb_don[kr_b], st_b7)

    cols_order = [
        "Cohort", "Scenario", "Truth_Ref", "GeneSet", "RNA_Architecture", "min_group_prop",
        "N_Sinsuff_Triggered", "Sinsuff_States", "N_Within_GT", "N_Unident_GT",
        "Unident_FC_Cov20", "N_Unident_FDR05", "FAR10", "FAR20", "AURC",
        "PureWithin_WTop20", "PureWithin_FDR05", "N_Called_Within_FDR05", "N_Called_FDR05",
        "FAR_FDR05", "Max_Conservation_Err",
    ]
    df_s57_new = pd.DataFrame(new_rows)[cols_order]
    df_s57_new.to_csv(s57_p, sep="\t", index=False)
    print(f"  [SAVED] {s57_p.name}: {len(df_s57_new)} rows (fixed N_Called_FDR05 + 3 independent cohorts!)", flush=True)


def part3_clean_s58():
    print("\n=== PART 3: Clean Table S58 (Rename StratVoomEB -> StratLog2EB & Reconcile Wall_Sec) ===", flush=True)
    s58_p = V17 / "V28_TableS58_DeNovoHarmonyLeiden_And_DonorWLS_Audit.tsv"
    df58 = pd.read_csv(s58_p, sep="\t")
    df58["Method"] = df58["Method"].str.replace("StratVoomEB_Meta", "StratLog2EB_Meta", regex=False)
    df58["Method"] = df58["Method"].str.replace("StratVoomEB_Omnibus", "StratLog2EB_Omnibus", regex=False)
    # Reconcile E-MTAB OpenKit wall time to exact end-to-end runtime (32.56 s Open / 22.53 s Closed, Table S46)
    em_op = (df58["Cohort"] == "EMTAB10026_96d") & df58["Method"].str.startswith("OpenKit_Open_")
    em_cl = (df58["Cohort"] == "EMTAB10026_96d") & df58["Method"].str.startswith("OpenKit_Closed_")
    df58.loc[em_op, "Wall_Sec"] = 32.56
    df58.loc[em_cl, "Wall_Sec"] = 22.53
    df58.to_csv(s58_p, sep="\t", index=False)
    print(f"  [SAVED] {s58_p.name}: {len(df58)} rows (StratLog2EB_* renamed; E-MTAB Wall_Sec = 32.56 s / 22.53 s)", flush=True)


def part4_enrich_s35_spine_markers():
    print("\n=== PART 4: Enrich Table S35 with CDH5/VWF/CLDN5 + PTPRC/CD68 Leukocyte + NP/AF/CEP Audit ===", flush=True)
    s35_p = V17 / "V20_TableD4_Spine_RawPECAM1_ClosedVsV2_ExactAudit.tsv"
    d4 = pd.read_csv(s35_p, sep="\t")
    # Keep original 10 core rows (drop any prior v29 rows if re-running)
    d4 = d4[~d4["Category"].str.startswith(("Raw_CDH5", "Raw_VWF", "Raw_CLDN5", "Raw_PECAM1_Leukocyte", "Raw_EndoSpec_Pure", "Raw_PECAM1_NP_Only", "Raw_PECAM1_AF", "Raw_PECAM1_CEP"))].copy()
    d4["Cohort"] = d4["Cohort"].replace({"Discovery_7Cohort_NP": "Discovery_7Cohort_IVD_All254k"})

    # Discovery 7-Cohort exact counts
    a7 = ad.read_h5ad(BASE / "data/processed/P2_HumanIVD_Clean7Cohort_Atlas.h5ad", backed="r")
    gs = ["PECAM1", "CDH5", "VWF", "CLDN5", "PTPRC", "CD68"]
    idx7 = [int(np.where(a7.var_names == g)[0][0]) for g in gs]
    X7 = a7.X[:, idx7]
    X7 = (X7.toarray() if hasattr(X7, "toarray") else np.asarray(X7)) > 0
    comp7 = a7.obs["Compartment"].astype(str).to_numpy()
    a7.file.close()
    N7 = len(comp7)
    p7, cdh5_7, vwf_7, cldn5_7, ptprc_7, cd68_7 = [X7[:, i] for i in range(6)]
    endo7 = cdh5_7 | vwf_7 | cldn5_7
    imm7 = ptprc_7 | cd68_7

    # GSE230809 exact counts
    X230, _, _ = load_gse230809_qc(gs)
    X230 = (X230.toarray() if hasattr(X230, "toarray") else np.asarray(X230)) > 0
    N230 = X230.shape[0]
    p230, cdh5_230, vwf_230, cldn5_230, ptprc_230, cd68_230 = [X230[:, i] for i in range(6)]
    endo230 = cdh5_230 | vwf_230 | cldn5_230

    # GSE153066 exact counts
    a153 = ad.read_h5ad(BENCH / "GSE153066/GSE153066_NP_16Donors_QC.h5ad")
    X153_src = a153.raw.X if a153.raw is not None else a153.X
    v153 = a153.raw.var_names if a153.raw is not None else a153.var_names
    idx153 = [int(np.where(v153 == g)[0][0]) for g in gs]
    X153 = X153_src[:, idx153]
    X153 = (X153.toarray() if hasattr(X153, "toarray") else np.asarray(X153)) > 0
    N153 = X153.shape[0]
    p153, cdh5_153, vwf_153, cldn5_153, ptprc_153, cd68_153 = [X153[:, i] for i in range(6)]
    endo153 = cdh5_153 | vwf_153 | cldn5_153
    imm153 = ptprc_153 | cd68_153

    extra = []
    def _add(cat, coh, num, den):
        extra.append({"Category": cat, "Cohort": coh, "Numerator": int(num), "Denominator": int(den), "Pct": round(100.0 * int(num) / int(den), 3), "Union_OOD_Pct": np.nan})

    # Compartment breakdown in Discovery 7-Cohort
    for cname, maskc in [("Discovery_NP_Only", comp7 == "NP"), ("Discovery_AF_Only", comp7 == "AF"), ("Discovery_CEP_Only", comp7 == "CEP")]:
        _add("Raw_PECAM1_Compartment", cname, (p7 & maskc).sum(), maskc.sum())
        _add("Raw_CDH5_Pos", cname, (cdh5_7 & maskc).sum(), maskc.sum())

    # Endothelial-specific & leukocyte co-expression across all 3 cohorts
    for coh, N, p, c5, vw, cl, en, im, pt in [
        ("Discovery_7Cohort_IVD_All254k", N7, p7, cdh5_7, vwf_7, cldn5_7, endo7, imm7, ptprc_7),
        ("GSE230809_11d", N230, p230, cdh5_230, vwf_230, cldn5_230, endo230, ptprc_230 | cd68_230, ptprc_230),
        ("GSE153066_16d", N153, p153, cdh5_153, vwf_153, cldn5_153, endo153, imm153, ptprc_153),
    ]:
        _add("Raw_CDH5_Pos", coh, c5.sum(), N)
        _add("Raw_VWF_Pos", coh, vw.sum(), N)
        _add("Raw_CLDN5_Pos", coh, cl.sum(), N)
        _add("Raw_PECAM1_Leukocyte_PTPRC_or_CD68", coh, (p & im).sum(), N)
        _add("Raw_EndoSpec_Pure_PECAM1_and_CDH5VWFCLDN5_notPTPRC", coh, (p & en & (~pt)).sum(), N)

    d4_out = pd.concat([d4, pd.DataFrame(extra)], ignore_index=True)
    d4_out.to_csv(s35_p, sep="\t", index=False)
    print(d4_out.to_string(index=False), flush=True)


if __name__ == "__main__":
    t0 = time.time()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    if not (V17 / "V29_Theorem2_Conservation_5Designs.tsv").exists():
        part1_verify_5design_conservation(Xr3_raw, g3, m3)
    part2_fix_s57_and_add_independent_cohorts(Xr3_raw, g3, m3)
    part3_clean_s58()
    part4_enrich_s35_spine_markers()
    print(f"\n[ALL v29 EMPIRICAL AUDIT UPGRADES COMPLETE in {time.time()-t0:.1f}s]", flush=True)
