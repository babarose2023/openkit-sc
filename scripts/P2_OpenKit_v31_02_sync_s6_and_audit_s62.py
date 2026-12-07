#!/usr/bin/env python3
"""
P2_OpenKit_v31_02_sync_s6_and_audit_s62.py
1. Syncs Table S6 strictly to unified single-thread V30 SSOT (and replaces stale [Prospective] -> [Retrospective]).
2. Audits ALL 22 natural non-plasma trap markers in 66-donor Multiple Myeloma (Table S62), adding explicit
   Stage1_Gate_Pass, Ungated_Sshared_edgeR_FDR, SingleR_edgeR_FDR, and CellTypist_edgeR_FDR columns with
   accurate Role naming (no false "Blocked" claim when Stage1_within_frac >= 0.50).
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
DEV = BASE / "results/v16_openkit_v2_dev"
V17 = BASE / "results/v17_sprint_audit"
V30 = BASE / "results/v30_official_ssot"

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))
sys.path.append("/home/zhangjiang/storage/.envs/openkit_official_bench")
sys.path.append("/home/zhangjiang/storage/.envs/openkit_v2_ext")

from openkit_sc import OpenKitTransferModel, apply_openkit_conservation_gate, bh_fdr, run_openkit_v2
from openkit_sc.baselines import CommunityTransferSuite
from P2_OpenKit_v20_01_symmetric_celltypist_and_exact_audits import BENCH, load_hao_10x3p_healthy_reference, map_hao_l2_to_8_leukocytes
from P2_OpenKit_v31_01_gated_nb_emtab_and_natural_mm import _run_edger_ql, _run_stratified_acat_omnibus, normalize_log1p_cp10k_with_full_lib


def sync_table_s6():
    s6_old = pd.read_csv(DEV / "V16_TableS1C_CrossPlatform_v1_vs_v2_OODFix_Summary.tsv", sep="\t")
    f10 = pd.read_csv(V30 / "V30_Master_10Regime_FAR10.tsv", sep="\t").set_index("Method")
    aur = pd.read_csv(V30 / "V30_Master_10Regime_AURC.tsv", sep="\t").set_index("Method")
    p4_tel = pd.read_csv(V17 / "V17_TableP4D_GSE164378_5P_OODTelemetry.tsv", sep="\t").iloc[0]

    col_map = {
        0: "Wilk44k_13d_SeqWell",
        1: "PROSP_MARSseq_66d_MM",
        2: "PROSP_Liu_46d_5pCOVID_Adj",
        3: "PROSP_RA_36d_Nat_Adj",
    }
    rows = []
    for idx, r in s6_old.iterrows():
        c = col_map[idx]
        d = dict(r)
        d["Cohort"] = str(d["Cohort"]).replace("[Prospective]", "[Retrospective]")
        d["v1_AURC"] = round(float(aur.loc["OpenKit_v1_Legacy", c]), 4)
        d["v2_AURC"] = round(float(aur.loc["OpenKit_v2_EB", c]), 4)
        d["v1_FAR10_Pct"] = round(float(f10.loc["OpenKit_v1_Legacy", c]), 2)
        d["v2_FAR10_Pct"] = round(float(f10.loc["OpenKit_v2_EB", c]), 2)
        rows.append(d)

    c5 = "PROSP_5P_Pure54ADT_8dPair"
    rows.append({
        "Cohort": "Vacc 5' 54-ADT (GSE164378, 8x2) [Cross-Chem Sparse]",
        "Platform_Shift": "10x 3' Ref -> 10x 5' + 54-ADT",
        "v1_DistOOD_Pct": round(float(p4_tel["v1_DistOOD_Pct"]), 2),
        "v2_DistOOD_Pct": round(float(p4_tel["v2_DistOOD_Pct"]), 2),
        "v1_UnionOOD_Pct": np.nan,
        "v2_UnionOOD_Pct": round(float(p4_tel["v2_UnionOOD_Pct"]), 2),
        "v1_AURC": round(float(aur.loc["OpenKit_v1_Legacy", c5]), 4),
        "v2_AURC": round(float(aur.loc["OpenKit_v2_EB", c5]), 4),
        "v1_FAR10_Pct": round(float(f10.loc["OpenKit_v1_Legacy", c5]), 2),
        "v2_FAR10_Pct": round(float(f10.loc["OpenKit_v2_EB", c5]), 2),
    })
    df_s6 = pd.DataFrame(rows)
    out_s6 = V30 / "V31_TableS6_CrossPlatform_OODFix_SingleThread_SSOT.tsv"
    df_s6.to_csv(out_s6, sep="\t", index=False)
    print("=== TABLE S6 SYNCED TO V30 SINGLE-THREAD SSOT ===")
    print(df_s6.to_string(index=False))


def audit_s62_all_traps():
    mm = ad.read_h5ad(BASE / "data/prospective_v2/marsseq_myeloma_66d.h5ad")
    obs = mm.obs.copy()
    is_mm = (obs["disease"].astype(str) == "plasma cell myeloma").to_numpy()
    donors = obs["donor_id"].astype(str).to_numpy()
    true_grp = obs["group"].astype(str).to_numpy()
    X_raw_mm = (mm.raw.X if mm.raw is not None else mm.X)
    X_raw_mm = X_raw_mm.tocsr() if sp.issparse(X_raw_mm) else sp.csr_matrix(X_raw_mm)
    mm_genes = mm.var["feature_name"].astype(str).to_numpy() if "feature_name" in mm.var.columns else mm.var_names.astype(str).to_numpy()
    mm_full_lib = np.maximum(np.asarray(X_raw_mm.sum(axis=1)).ravel().astype(np.float64), 1.0)

    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}
    seen_g, sh = set(), []
    for iq, g in enumerate(mm_genes):
        if g in g3_map and g not in seen_g:
            seen_g.add(g); sh.append((iq, g3_map[g], g))
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])

    X_mm_sh = X_raw_mm[:, qi].tocsr()
    mean_cp = np.asarray((X_mm_sh.multiply(1e4 / mm_full_lib[:, None])).mean(axis=0)).ravel()
    top3k = np.sort(np.argsort(-mean_cp)[:3000])
    X_mm_3k = X_mm_sh[:, top3k].tocsr().astype(np.float32)
    genes_3k = ga[top3k]; ri_3k = ri[top3k]
    Xq_cp, Xq_log = normalize_log1p_cp10k_with_full_lib(X_mm_3k, mm_full_lib)

    l2 = m3["celltype.l2"].astype(str).to_numpy()
    maj8 = map_hao_l2_to_8_leukocytes(l2)
    day0 = (m3["time"].astype(str) == "0").to_numpy()
    st8 = sorted(["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"])
    s2i = {s: i for i, s in enumerate(st8)}
    keep_r = day0 & np.isin(maj8, st8)
    rng_r = np.random.default_rng(42)
    kr = np.sort(np.concatenate([
        np.sort(rng_r.choice(np.where(keep_r & (maj8 == s))[0], size=2000, replace=False))
        if int((keep_r & (maj8 == s)).sum()) > 2000 else np.where(keep_r & (maj8 == s))[0]
        for s in st8
    ]))
    _, Xr_log = normalize_log1p_cp10k_with_full_lib(Xr3_raw[kr][:, ri_3k].tocsr(), r_full_lib[kr])
    yr8 = np.array([s2i[s] for s in maj8[kr]], dtype=np.int32)
    dr8 = m3["donor"].astype(str).to_numpy()[kr]
    del Xr3_raw, m3, g3, X_raw_mm, X_mm_sh, mm

    ok_mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, st8)
    ok_pred = ok_mdl.predict_query(Xq_log)
    ok_5 = run_openkit_v2(Xq_cp, Xq_log, donors, is_mm, ok_pred, n_ood_clusters=4, min_group_prop=0.005, seed=42)

    uniq_d = sorted(np.unique(donors).tolist())
    d_is_mm = np.array([bool(is_mm[donors == d][0]) for d in uniq_d])
    meta_mm = pd.DataFrame({"cond": ["case" if c else "ctrl" for c in d_is_mm]}, index=uniq_d)

    m_plasma = (true_grp == "Plasma cells")
    pb_plasma = np.column_stack([np.asarray(X_mm_3k[m_plasma & (donors == d)].sum(axis=0)).ravel() for d in uniq_d])
    lfc_gt_pl, p_gt_pl = _run_edger_ql(pb_plasma, meta_mm, formula="~ C(cond, Treatment(reference='ctrl'))")
    fdr_gt_pl = bh_fdr(p_gt_pl)

    m_nonpl_asym = np.isin(true_grp, ["Stroma", "T cells", "Platlets", "RBC"])
    mu_pl = np.asarray(Xq_cp[m_plasma].mean(axis=0)).ravel()
    mu_asym = np.asarray(Xq_cp[m_nonpl_asym].mean(axis=0)).ravel()
    natural_trap = (mu_asym > 1.0) & (mu_asym / np.maximum(mu_pl, 0.05) >= 4.0) & (p_gt_pl > 0.10)
    true_plasma_de = (fdr_gt_pl <= 0.05) & (np.abs(lfc_gt_pl) >= 1.0)

    pb_tot = np.column_stack([np.asarray(X_mm_3k[donors == d].sum(axis=0)).ravel() for d in uniq_d])
    _, p_wc = _run_edger_ql(pb_tot, meta_mm, formula="~ C(cond, Treatment(reference='ctrl'))")
    fdr_wc = bh_fdr(p_wc)

    cs = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, 8)
    sr_ed = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, cs.predict_singler_official(Xq_log), cov_df=None, engine="edgeR")
    ct_ed = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, cs.predict_celltypist_official(Xq_log, majority_voting=True), cov_df=None, engine="edgeR")

    shared_mm = set(np.where(ok_5["shared_mask"])[0].tolist())
    ok_s2 = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, ok_5["y_open"], cov_df=None, engine="edgeR", allowed_states=shared_mm)
    act_mm = (0.5 * (ok_5["e_case"] + ok_5["e_ctrl"]) > 0.10)
    gated_mm = apply_openkit_conservation_gate(ok_5, ok_s2["p_omni"], active_mask=act_mm)

    # Full 22-trap audit!
    trap_idx = np.where(natural_trap)[0]
    trap_rows = []
    for gi in trap_idx:
        trap_rows.append({
            "Gene": genes_3k[gi],
            "Stage1_within_frac": round(float(gated_mm["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_mm["unident_frac"][gi]), 4),
            "Stage1_Gate_Pass": bool(gated_mm["gate_pass"][gi]),
            "WholeCohort_FDR": float(f"{fdr_wc[gi]:.3e}"),
            "SingleR_edgeR_FDR": float(f"{sr_ed['fdr_omni'][gi]:.3e}"),
            "CellTypist_edgeR_FDR": float(f"{ct_ed['fdr_omni'][gi]:.3e}"),
            "OpenKit_3Way_FDR": float(f"{ok_5['fdr_dom_within'][gi]:.3e}"),
            "Ungated_Sshared_edgeR_FDR": float(f"{ok_s2['fdr_omni'][gi]:.3e}"),
            "OpenKit_Gated_TwoStage_FDR": float(f"{gated_mm['fdr_gated'][gi]:.3e}"),
        })
    df_t22 = pd.DataFrame(trap_rows).sort_values("Stage1_within_frac")
    print("\n=== ALL 22 NATURAL NON-PLASMA TRAPS AUDIT (66d MM) ===")
    print(df_t22.to_string(index=False))

    # Rebuild V31_TableS62_NaturalMyeloma_TopDiscovered_And_Blocked_Genes.tsv & Combined cleanly!
    g_rows = []
    cand_disc = np.where(gated_mm["called_gated"] & true_plasma_de)[0]
    ord_disc = cand_disc[np.argsort(fdr_gt_pl[cand_disc])[:25]]
    for gi in ord_disc:
        g_rows.append({
            "Gene": genes_3k[gi],
            "Role": "Discovered_WithinPlasma_MM_Driver",
            "AuthorPurePlasma_log2FC": round(float(lfc_gt_pl[gi]), 3),
            "AuthorPurePlasma_FDR": float(f"{fdr_gt_pl[gi]:.3e}"),
            "Stage1_within_frac": round(float(gated_mm["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_mm["unident_frac"][gi]), 4),
            "Stage1_Gate_Pass": bool(gated_mm["gate_pass"][gi]),
            "WholeCohort_edgeR_FDR": float(f"{fdr_wc[gi]:.3e}"),
            "SingleR_edgeR_FDR": float(f"{sr_ed['fdr_omni'][gi]:.3e}"),
            "CellTypist_edgeR_FDR": float(f"{ct_ed['fdr_omni'][gi]:.3e}"),
            "OpenKit_3Way_FDR": float(f"{ok_5['fdr_dom_within'][gi]:.3e}"),
            "Ungated_Sshared_edgeR_FDR": float(f"{ok_s2['fdr_omni'][gi]:.3e}"),
            "OpenKit_Gated_TwoStage_FDR": float(f"{gated_mm['fdr_gated'][gi]:.3e}"),
        })

    # Include ALL 22 natural non-plasma trap markers honestly (both Stage1_Gate_Pass==False blocked AND passed traps!)
    for gi in trap_idx[np.argsort(gated_mm["fdr_gated"][trap_idx])]:
        role = (
            "Stage1_Gate_Blocked_Natural_Trap" if (not bool(gated_mm["gate_pass"][gi]) and bool(ok_s2["fdr_omni"][gi] <= 0.05))
            else ("Gated_FalsePositive_Natural_Trap" if bool(gated_mm["called_gated"][gi]) else "NonCalled_Natural_Trap_Audit")
        )
        g_rows.append({
            "Gene": genes_3k[gi],
            "Role": role,
            "AuthorPurePlasma_log2FC": round(float(lfc_gt_pl[gi]), 3),
            "AuthorPurePlasma_FDR": float(f"{fdr_gt_pl[gi]:.3e}"),
            "Stage1_within_frac": round(float(gated_mm["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_mm["unident_frac"][gi]), 4),
            "Stage1_Gate_Pass": bool(gated_mm["gate_pass"][gi]),
            "WholeCohort_edgeR_FDR": float(f"{fdr_wc[gi]:.3e}"),
            "SingleR_edgeR_FDR": float(f"{sr_ed['fdr_omni'][gi]:.3e}"),
            "CellTypist_edgeR_FDR": float(f"{ct_ed['fdr_omni'][gi]:.3e}"),
            "OpenKit_3Way_FDR": float(f"{ok_5['fdr_dom_within'][gi]:.3e}"),
            "Ungated_Sshared_edgeR_FDR": float(f"{ok_s2['fdr_omni'][gi]:.3e}"),
            "OpenKit_Gated_TwoStage_FDR": float(f"{gated_mm['fdr_gated'][gi]:.3e}"),
        })

    df_genes = pd.DataFrame(g_rows)
    df_genes.to_csv(V30 / "V31_TableS62_NaturalMyeloma_TopDiscovered_And_Blocked_Genes.tsv", sep="\t", index=False)

    s62a = pd.read_csv(V30 / "V31_TableS62_NaturalMyeloma_ZeroDeletion_Sinsuff_Summary.tsv", sep="\t")
    s62a.insert(0, "Section", "PartA_6Method_Summary")
    s62b = df_genes.copy()
    s62b.insert(0, "Section", "PartB_TopDrivers_And_All22TrapsAudit")
    pd.concat([s62a, s62b], ignore_index=True).to_csv(V30 / "V31_TableS62_Combined_NaturalMyeloma.tsv", sep="\t", index=False)
    print("\n[SAVED UPDATED S62 GENE AUDIT TABLE WITH ALL 22 TRAPS + STAGE1_GATE_PASS]")


if __name__ == "__main__":
    sync_table_s6()
    audit_s62_all_traps()
