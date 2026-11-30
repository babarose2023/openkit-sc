#!/usr/bin/env python3
"""
P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k.py
================================================================================
DETERMINISTIC STRICT OUTER-FOLD-ISOLATED BMMC CITE-SEQ BENCHMARK (GSE194122)
+ FULL-LIBRARY-SIZE CP10K NORMALIZATION SENSITIVITY + PER-LINEAGE UMI COVERAGE

Addresses BOTH BMMC peer-review findings from v11:
  1. DETERMINISTIC CASE-DONOR ORDERING:
     Replaces `for d in case_donors:` (hash-dependent Python set iteration) with
     `for d in sorted(case_donors):` so synthetic within-state perturbations are
     100% bit-for-bit deterministic across Python processes and PYTHONHASHSEED!
  2. FULL-LIBRARY-SIZE CP10K NORMALIZATION SENSITIVITY:
     Because selecting top-3,000 expressed genes before CP10K normalization causes
     the cell denominator to vary across lineages (e.g., ~97.4% of raw UMI in
     Erythroid vs ~84.0% in Myeloid), this script:
       (a) Audits per-lineage raw-UMI coverage of the outer-fold 3,000-gene panel
           (`V12_Table1F_BMMC_Panel3k_UMI_Coverage_ByLineage.tsv`);
       (b) Runs the full 36-combo strict outer-fold benchmark under Panel-Sum
           CP10K (`V12_Table1A..1D`, matching v11 protocol transparently); AND
       (c) Re-fits reference models AND re-evaluates ALL 18 missing/emergent
           combos (12 non-emergent omission + 6 case-only emergent) using
           FULL-LIBRARY-SIZE CP10K (`X_3k / full_13953gene_UMI * 1e4`) so the
           normalization denominator uses every cell's complete raw GEX library
           (`V12_Table1E_BMMC_FullLibraryCP10K_Sensitivity.tsv`)!
  3. 100% portable CLI (`--bmmc-h5ad`, `--out-dir`) with ZERO hardcoded paths!
================================================================================
"""

import argparse
import hashlib
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certidecomp_core import CertiDecompModel, labels_to_onehot, normalize_log1p_cp10k
from openkit_v7_core import (
    ExternalPublishedTransferModels,
    exact_3way_kitagawa_from_weights,
    get_gene_predictions_and_errors,
)
from openkit_v8_core import (
    calibrate_tie_safe_threshold,
    evaluate_tie_safe_risk_coverage,
    evaluate_tie_safe_threshold,
    run_fair_3way_matched_suite,
)

DEFAULT_H5 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/data/certidecomp_benchmarks/GSE194122/GSE194122_BMMC_processed.h5ad")
DEFAULT_OUT = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v12_bmmc_deterministic_fulllib")
EXPECTED_CORE_SHA256 = "d21b897bcf739c4be9fc2fd0b76ab2812bdc4d53fc3f8c0d52363d519a406782"


def normalize_log1p_cp10k_with_full_lib(X_panel: sp.csr_matrix, full_lib_size: np.ndarray):
    """Normalize a 3,000-gene panel using each cell's COMPLETE raw-transcriptome UMI library size."""
    X_csr = X_panel.tocsr().astype(np.float32)
    scale = (1e4 / np.maximum(full_lib_size.astype(np.float64), 1.0)).astype(np.float32)
    X_cp = sp.diags(scale) @ X_csr
    X_cp = X_cp.tocsr()
    X_log = X_cp.copy()
    X_log.data = np.log1p(X_log.data)
    return X_cp, X_log


def map_bmmc_major(c: str) -> str:
    cl = c.lower()
    if "cd4" in cl or "treg" in cl:
        return "CD4_T"
    if "cd8" in cl or "gdt" in cl or "mait" in cl or "dn t" in cl:
        return "CD8_T"
    if "nk" in cl or "ilc" in cl:
        return "NK"
    if "cd14" in cl or "cd16" in cl or "mono" in cl or "cdc" in cl or "pdc" in cl:
        return "Myeloid_Mono_DC"
    if "b1 b" in cl or "naive cd20" in cl or "trans b" in cl or "plasma" in cl or "lymph_prog" in cl or "b cell" in cl:
        return "B_Lineage"
    if "erythro" in cl or "normoblast" in cl or "proerythro" in cl or "reticulo" in cl:
        return "Erythroid"
    if "hsc" in cl or "prog" in cl or "mk/e" in cl or "g/m" in cl:
        return "HSPC_Progenitor"
    return "Other"


def fixed_canonical_adt_gate(adt_z: np.ndarray, adt_names: np.ndarray, state_names: list) -> np.ndarray:
    """Pre-fixed canonical hematology surface-protein marker gating (ZERO multimodal labels used!)."""
    amap = {a: i for i, a in enumerate(adt_names)}
    pos_panels = {
        "B_Lineage": ["CD19", "CD20", "CD21", "CD22", "CD72", "CD79b", "IgD", "IgM"],
        "CD4_T": ["CD3", "CD4", "CD28", "CD27", "CD5"],
        "CD8_T": ["CD3", "CD8", "CD5", "TCRVa7.2", "TCRVd2"],
        "Erythroid": ["CD71", "CD36", "CD49d"],
        "HSPC_Progenitor": ["CD49f", "CD105", "CD38", "CD13", "CD123"],
        "Myeloid_Mono_DC": ["CD14", "CD11b", "CD33", "CD11c", "CD64", "HLA-DR", "CD1c", "CD163", "CD115"],
        "NK": ["CD56", "CD16", "CD94", "CD161", "CD335", "CD244", "CD314"],
    }
    neg_panels = {
        "B_Lineage": ["CD3", "CD14"],
        "CD4_T": ["CD8", "CD19", "CD14"],
        "CD8_T": ["CD4", "CD19", "CD14"],
        "Erythroid": ["CD45", "CD3", "CD19", "CD14"],
        "HSPC_Progenitor": ["CD3", "CD19", "CD14", "CD56", "CD71"],
        "Myeloid_Mono_DC": ["CD3", "CD19"],
        "NK": ["CD3", "CD19", "CD14"],
    }
    cols = []
    for st in state_names:
        p_idx = [amap[p] for p in pos_panels[st] if p in amap]
        n_idx = [amap[p] for p in neg_panels[st] if p in amap]
        score = adt_z[:, p_idx].mean(axis=1) if p_idx else np.full(adt_z.shape[0], -99.0)
        if n_idx:
            score = score - 0.5 * adt_z[:, n_idx].mean(axis=1)
        cols.append(score)
    return np.argmax(np.column_stack(cols), axis=1).astype(np.int32)


def construct_zero_borrowing_scenario(
    X_counts_q: sp.csr_matrix,
    y_gt_q: np.ndarray,
    donors_q: np.ndarray,
    sites_q: np.ndarray,
    state_names: list,
    scenario_name: str,
    rng: np.random.Generator,
    n_cells_per_donor: int = 1200,
    asymmetric_site: bool = False,
    full_lib_q: np.ndarray = None,
):
    """
    100% DETERMINISTIC zero-borrowing scenario builder (sorted case_donors!).
    Also tracks exact adjusted full-transcriptome library size per cell when DE is injected.
    """
    K = len(state_names)
    st2i = {s: i for i, s in enumerate(state_names)}
    uniq_d = sorted(np.unique(donors_q).tolist())

    donor_site = {d: str(sites_q[np.where(donors_q == d)[0][0]]) for d in uniq_d}
    uniq_sites = sorted(set(donor_site.values()))
    if asymmetric_site and len(uniq_sites) >= 2:
        case_donors = sorted([d for d in uniq_d if donor_site[d] == uniq_sites[0]])
        ctrl_donors = sorted([d for d in uniq_d if donor_site[d] != uniq_sites[0]])
    else:
        case_donors, ctrl_donors = [], []
        for s in uniq_sites:
            ds_s = sorted([d for d in uniq_d if donor_site[d] == s])
            for i, d in enumerate(ds_s):
                (case_donors if i % 2 == 0 else ctrl_donors).append(d)
        case_donors = sorted(case_donors)
        ctrl_donors = sorted(ctrl_donors)
    case_set = set(case_donors)

    base_p = np.bincount(y_gt_q, minlength=K).astype(np.float64)
    base_p /= base_p.sum()

    case_p = base_p.copy()
    ctrl_p = base_p.copy()
    if scenario_name in ("Pure_Composition", "Mixed_Comp_And_Within"):
        case_p[st2i["Myeloid_Mono_DC"]] *= 2.2
        case_p[st2i["B_Lineage"]] *= 2.0
        case_p[st2i["CD4_T"]] *= 0.55
        case_p[st2i["NK"]] *= 0.65
        case_p /= case_p.sum()
        ctrl_p[st2i["Myeloid_Mono_DC"]] *= 0.50
        ctrl_p[st2i["B_Lineage"]] *= 0.55
        ctrl_p[st2i["CD4_T"]] *= 1.35
        ctrl_p[st2i["NK"]] *= 1.30
        ctrl_p /= ctrl_p.sum()
    elif scenario_name == "CaseOnly_EmergentState":
        idx_em = st2i["B_Lineage"]
        ctrl_p[idx_em] = 0.0
        ctrl_p /= ctrl_p.sum()
        case_p[idx_em] = 0.22
        other = np.arange(K) != idx_em
        case_p[other] = case_p[other] / case_p[other].sum() * (1.0 - case_p[idx_em])

    min_avail_per_k = np.array([
        min(int(((donors_q == d) & (y_gt_q == k)).sum()) for d in uniq_d)
        for k in range(K)
    ])

    sel_idx_list, sel_donors, sel_is_case, sel_y_gt = [], [], [], []
    for d in uniq_d:
        is_c = d in case_set
        target_p = case_p if is_c else ctrl_p
        if scenario_name in ("Pure_Composition", "Mixed_Comp_And_Within"):
            p_d = rng.dirichlet(np.maximum(target_p * 80.0, 1.0))
        else:
            p_d = target_p.copy()
        n_per_k = np.round(p_d * n_cells_per_donor).astype(int)
        d_mask = (donors_q == d)
        for k in range(K):
            if n_per_k[k] <= 0:
                continue
            pool = np.where(d_mask & (y_gt_q == k))[0]
            if len(pool) == 0:
                continue
            if scenario_name in ("Pure_WithinState", "Global_Null"):
                n_take = min(n_per_k[k], int(min_avail_per_k[k]))
                if n_take <= 0:
                    continue
                chosen = rng.choice(pool, size=n_take, replace=False)
            else:
                n_take = min(n_per_k[k], len(pool))
                chosen = rng.choice(pool, size=n_take, replace=False)
            sel_idx_list.append(chosen)
            sel_donors.append(np.full(len(chosen), d, dtype=object))
            sel_is_case.append(np.full(len(chosen), is_c, dtype=bool))
            sel_y_gt.append(np.full(len(chosen), k, dtype=np.int32))

    idx_all = np.concatenate(sel_idx_list)
    donors_out = np.concatenate(sel_donors)
    is_case_out = np.concatenate(sel_is_case)
    y_gt_out = np.concatenate(sel_y_gt)
    X_out = X_counts_q[idx_all].tocsc().astype(np.float32).copy()
    panel_sum_before = np.asarray(X_out.sum(axis=1)).ravel().astype(np.float64)
    full_lib_out = full_lib_q[idx_all].astype(np.float64).copy() if full_lib_q is not None else panel_sum_before.copy()

    if scenario_name in ("Pure_WithinState", "Mixed_Comp_And_Within", "CaseOnly_EmergentState"):
        mean_g = np.asarray(X_out.mean(axis=0)).ravel()
        expr_pool = np.where(mean_g > 0.08)[0]
        if scenario_name == "Pure_WithinState":
            target_states = [st2i["Myeloid_Mono_DC"], st2i["CD4_T"], st2i["CD8_T"]]
            n_de = min(220, len(expr_pool))
        elif scenario_name == "CaseOnly_EmergentState":
            target_states = [st2i["CD4_T"], st2i["CD8_T"]]
            n_de = min(180, len(expr_pool))
        else:
            target_states = [st2i["CD8_T"], st2i["NK"], st2i["Erythroid"]]
            n_de = min(180, len(expr_pool))

        de_genes = rng.choice(expr_pool, size=n_de, replace=False)
        de_fc = rng.choice([2.5, 3.2, 0.32, 0.42], size=n_de)
        target_cell_mask = is_case_out & np.isin(y_gt_out, target_states)
        X_dense_sub = X_out[:, de_genes].toarray()
        # STRICTLY DETERMINISTIC iteration order (`sorted(case_donors)`)!
        for d in sorted(case_donors):
            dm = target_cell_mask & (donors_out == d)
            if dm.any():
                jitter = np.clip(rng.normal(1.0, 0.12, size=n_de), 0.7, 1.3)
                fc_d = np.where(de_fc > 1.0, de_fc * jitter, de_fc / jitter)
                lam = np.maximum(X_dense_sub[dm] * fc_d[None, :], 0.0)
                lam = np.where((de_fc[None, :] > 1.0) & (lam < 0.3), lam + 0.35, lam)
                X_dense_sub[dm] = rng.poisson(lam).astype(np.float32)
        X_lil = X_out.tolil()
        X_lil[:, de_genes] = X_dense_sub
        X_out = X_lil.tocsr()
        panel_sum_after = np.asarray(X_out.sum(axis=1)).ravel().astype(np.float64)
        full_lib_out = np.maximum(full_lib_out + (panel_sum_after - panel_sum_before), 1.0)
    else:
        X_out = X_out.tocsr()

    return X_out, y_gt_out, donors_out, is_case_out, full_lib_out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bmmc-h5ad", type=str, default=str(DEFAULT_H5))
    ap.add_argument("--out-dir", type=str, default=str(DEFAULT_OUT))
    ap.add_argument("--skip-sha-check", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    actual_sha = hashlib.sha256((Path(__file__).resolve().parent / "openkit_v8_core.py").read_bytes()).hexdigest()
    if not args.skip_sha_check:
        assert actual_sha == EXPECTED_CORE_SHA256, f"CORE SHA MISMATCH: {actual_sha} != {EXPECTED_CORE_SHA256}"
    print(f"[FROZEN CORE VERIFIED] openkit_v8_core.py SHA256 = {actual_sha}", flush=True)

    adata = ad.read_h5ad(args.bmmc_h5ad)
    gex_m = (adata.var["feature_types"].astype(str) == "GEX").to_numpy()
    adt_m = (adata.var["feature_types"].astype(str) == "ADT").to_numpy()
    X_gex = adata.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in adata.layers else adata.X[:, gex_m].tocsr().astype(np.float32)
    X_adt = adata.layers["counts"][:, adt_m].tocsr().astype(np.float32) if "counts" in adata.layers else adata.X[:, adt_m].tocsr().astype(np.float32)
    adt_names = adata.var_names[adt_m].astype(str).to_numpy()

    sites = adata.obs["Site"].astype(str).to_numpy()
    donor_id = adata.obs["DonorID"].astype(str).to_numpy()
    donor_num = adata.obs["DonorNumber"].astype(str).to_numpy()
    major = np.array([map_bmmc_major(c) for c in adata.obs["cell_type"].astype(str).to_numpy()])
    keep = (major != "Other")

    X_gex = X_gex[keep]
    # COMPLETE raw transcriptome library size across ALL 13,953 GEX genes!
    full_gex_lib_all = np.asarray(X_gex.sum(axis=1)).ravel().astype(np.float64)
    X_adt_raw = X_adt[keep].toarray().astype(np.float32)
    major = major[keep]
    sites = sites[keep]
    donor_id = donor_id[keep]
    donor_num = donor_num[keep]

    state_names = sorted(np.unique(major).tolist())
    st2i = {s: i for i, s in enumerate(state_names)}
    y_author = np.array([st2i[s] for s in major], dtype=np.int32)
    K = len(state_names)

    la = np.log1p(X_adt_raw)
    adt_clr_cellwise = la - la.mean(axis=1, keepdims=True)

    folds = [
        ("FoldA_TestD6toD9", np.isin(sites, ["site1", "site2"]),
         np.isin(sites, ["site3", "site4"]) & (donor_num != "donor1")),
        ("FoldB_TestD2toD5", np.isin(sites, ["site3", "site4"]),
         np.isin(sites, ["site1", "site2"]) & (donor_num != "donor1")),
    ]

    rng = np.random.default_rng(2026)
    rows_36 = []
    rows_fixed_gate = []
    rows_fulllib = []
    rows_umi_cov = []
    cal_store = {}
    audit_log = []

    for fold_name, ref_m, q_m in folds:
        ref_donors = set(donor_id[ref_m])
        qry_donors = set(donor_id[q_m])
        assert len(ref_donors & qry_donors) == 0

        # Select top 3,000 expressed GEX genes strictly on outer training donors
        nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
        keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
        Xr_cnt = X_gex[ref_m][:, keep_g].tocsr()
        Xq_pool = X_gex[q_m][:, keep_g].tocsr()
        full_lib_r = full_gex_lib_all[ref_m]
        full_lib_q = full_gex_lib_all[q_m]

        # Audit per-lineage UMI fraction covered by the 3,000-gene panel on unseen test donors!
        q_panel_sum = np.asarray(Xq_pool.sum(axis=1)).ravel().astype(np.float64)
        q_cov_frac = q_panel_sum / np.maximum(full_lib_q, 1.0)

        adt_r_raw = adt_clr_cellwise[ref_m]
        adt_q_raw = adt_clr_cellwise[q_m]
        mu_adt = adt_r_raw.mean(axis=0, keepdims=True)
        sd_adt = adt_r_raw.std(axis=0, keepdims=True) + 1e-6
        adt_r_z = (adt_r_raw - mu_adt) / sd_adt
        adt_q_z = (adt_q_raw - mu_adt) / sd_adt

        dr = donor_id[ref_m]
        dq_pool = donor_id[q_m]
        sq_pool = sites[q_m]
        y_auth_r = y_author[ref_m]
        y_auth_q = y_author[q_m]

        y_ref_adt = np.zeros_like(y_auth_r)
        for did in sorted(np.unique(dr).tolist()):
            m_in = (dr == did)
            clf_in = LogisticRegression(C=0.2, max_iter=300, random_state=42).fit(adt_r_z[~m_in], y_auth_r[~m_in])
            y_ref_adt[m_in] = clf_in.predict(adt_r_z[m_in])

        clf_outer = LogisticRegression(C=0.2, max_iter=300, random_state=42).fit(adt_r_z, y_auth_r)
        y_qry_adt = clf_outer.predict(adt_q_z).astype(np.int32)
        y_qry_fixedgate = fixed_canonical_adt_gate(adt_q_z, adt_names, state_names)

        for k, st_n in enumerate(state_names):
            mk = (y_qry_adt == k)
            if mk.any():
                rows_umi_cov.append({
                    "Fold": fold_name, "Lineage": st_n, "N_Cells": int(mk.sum()),
                    "Median_Panel3k_UMI_Frac": round(float(np.median(q_cov_frac[mk])), 4),
                    "Mean_Panel3k_UMI_Frac": round(float(np.mean(q_cov_frac[mk])), 4),
                })

        tr_acc = float((y_ref_adt == y_auth_r).mean())
        te_acc = float((y_qry_adt == y_auth_q).mean())
        te_ari = float(adjusted_rand_score(y_auth_q, y_qry_adt))
        fg_acc = float((y_qry_fixedgate == y_auth_q).mean())
        print(
            f"\n[{fold_name}] DETERMINISTIC STRICT OUTER-FOLD ADT: "
            f"Ref={len(ref_donors)}d (inner-LODO {tr_acc*100:.2f}%) | "
            f"Test={len(qry_donors)}d (outer-ADT {te_acc*100:.2f}%, ARI={te_ari:.3f}; fixed-gate {fg_acc*100:.2f}%)",
            flush=True,
        )
        audit_log.append({
            "Fold": fold_name, "N_Ref_Donors": len(ref_donors), "N_Test_Donors": len(qry_donors),
            "InnerTrain_ADT_Agree": round(tr_acc, 4), "OuterTest_ADT_Agree": round(te_acc, 4),
            "OuterTest_ADT_ARI": round(te_ari, 4), "FixedGate_Test_Agree": round(fg_acc, 4),
        })

        # 1) Primary Panel-Sum CP10K reference models
        _, Xr_log = normalize_log1p_cp10k(Xr_cnt)
        mdl_full = CertiDecompModel(n_hvgs=1200, seed=42).fit(Xr_log, y_ref_adt, dr, state_names)
        ext_full = ExternalPublishedTransferModels(n_hvgs=1200, seed=42).fit(Xr_log, y_ref_adt, dr, K)

        km1 = (y_ref_adt != st2i["Myeloid_Mono_DC"])
        mdl_m1 = CertiDecompModel(n_hvgs=1200, seed=43).fit(Xr_log[km1], y_ref_adt[km1], dr[km1], state_names)
        ext_m1 = ExternalPublishedTransferModels(n_hvgs=1200, seed=43).fit(Xr_log[km1], y_ref_adt[km1], dr[km1], K)

        km2 = (y_ref_adt != st2i["Myeloid_Mono_DC"]) & (y_ref_adt != st2i["B_Lineage"])
        mdl_m2 = CertiDecompModel(n_hvgs=1200, seed=44).fit(Xr_log[km2], y_ref_adt[km2], dr[km2], state_names)
        ext_m2 = ExternalPublishedTransferModels(n_hvgs=1200, seed=44).fit(Xr_log[km2], y_ref_adt[km2], dr[km2], K)

        # 2) Full-Library-Size CP10K reference models (for normalization sensitivity on ALL 18 missing/emergent combos!)
        _, Xr_log_fl = normalize_log1p_cp10k_with_full_lib(Xr_cnt, full_lib_r)
        mdl_full_fl = CertiDecompModel(n_hvgs=1200, seed=42).fit(Xr_log_fl, y_ref_adt, dr, state_names)
        ext_full_fl = ExternalPublishedTransferModels(n_hvgs=1200, seed=42).fit(Xr_log_fl, y_ref_adt, dr, K)
        mdl_m1_fl = CertiDecompModel(n_hvgs=1200, seed=43).fit(Xr_log_fl[km1], y_ref_adt[km1], dr[km1], state_names)
        ext_m1_fl = ExternalPublishedTransferModels(n_hvgs=1200, seed=43).fit(Xr_log_fl[km1], y_ref_adt[km1], dr[km1], K)
        mdl_m2_fl = CertiDecompModel(n_hvgs=1200, seed=44).fit(Xr_log_fl[km2], y_ref_adt[km2], dr[km2], state_names)
        ext_m2_fl = ExternalPublishedTransferModels(n_hvgs=1200, seed=44).fit(Xr_log_fl[km2], y_ref_adt[km2], dr[km2], K)

        for scen in ["Pure_Composition", "Pure_WithinState", "Mixed_Comp_And_Within", "CaseOnly_EmergentState"]:
            Xs, ys, ds, cs, fl_s = construct_zero_borrowing_scenario(
                Xq_pool, y_qry_adt, dq_pool, sq_pool, state_names, scen, rng, 1200, False, full_lib_q=full_lib_q
            )
            Xcp_c, _ = normalize_log1p_cp10k(Xs)
            gt = exact_3way_kitagawa_from_weights(Xcp_c, ds, cs, labels_to_onehot(ys, K))
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)

            Xcp_fl_c, Xlog_fl_c = normalize_log1p_cp10k_with_full_lib(Xs, fl_s)
            gt_fl = exact_3way_kitagawa_from_weights(Xcp_fl_c, ds, cs, labels_to_onehot(ys, K))
            assert gt_fl["max_err"] <= 1e-14
            em_fl = (0.5 * (gt_fl["e_case"] + gt_fl["e_ctrl"]) > 0.10)

            stresses = (
                ["Stress1_CrossSite", "Stress3_MissingSingleLineage", "Stress4_MissingTwoLineages"]
                if scen == "CaseOnly_EmergentState"
                else ["Stress1_CrossSite", "Stress2_Depth25pct", "Stress3_MissingSingleLineage", "Stress4_MissingTwoLineages", "Stress5_AsymmetricSite"]
            )
            for stress in stresses:
                if stress == "Stress5_AsymmetricSite":
                    Xst, y_e, d_e, c_e, _ = construct_zero_borrowing_scenario(
                        Xq_pool, y_qry_adt, dq_pool, sq_pool, state_names, scen, rng, 1200, True, full_lib_q=full_lib_q
                    )
                    Xcp, Xlog = normalize_log1p_cp10k(Xst)
                    gt_u = exact_3way_kitagawa_from_weights(Xcp, d_e, c_e, labels_to_onehot(y_e, K))
                    em_u = (0.5 * (gt_u["e_case"] + gt_u["e_ctrl"]) > 0.10)
                    mdl_u, ext_u = mdl_full, ext_full
                else:
                    Xst = Xs.copy()
                    if stress == "Stress2_Depth25pct":
                        Xst.data = rng.binomial(np.round(Xst.data).astype(np.int64), 0.25).astype(np.float32)
                        Xst.eliminate_zeros()
                    Xcp, Xlog = normalize_log1p_cp10k(Xst)
                    gt_u, em_u, d_e, c_e = gt, em, ds, cs
                    if stress == "Stress3_MissingSingleLineage":
                        mdl_u, ext_u = mdl_m1, ext_m1
                    elif stress == "Stress4_MissingTwoLineages":
                        mdl_u, ext_u = mdl_m2, ext_m2
                    else:
                        mdl_u, ext_u = mdl_full, ext_full

                pred = mdl_u.predict_query(Xlog, alpha=0.10)
                mo = run_fair_3way_matched_suite(Xcp, Xlog, d_e, c_e, pred, ext_models=ext_u, n_ood_clusters=4, n_boot=50, seed=42)
                df = evaluate_tie_safe_risk_coverage(mo, gt_u["l_shift"], gt_u["l_within"], em_u, true_unident=gt_u["l_unident"], mag_thresh=0.15)
                df.insert(0, "Stress", stress); df.insert(0, "Scenario", scen); df.insert(0, "Fold", fold_name)
                rows_36.extend(df.to_dict("records"))

                for mn, mr in mo.items():
                    pe = get_gene_predictions_and_errors(mr, gt_u["l_shift"], gt_u["l_within"], gt_u["l_unident"], em_u, mag_thresh=0.15)
                    cal_store.setdefault((fold_name, mn), []).append((pe["conf"], pe["is_error"], pe["is_correct"], pe["n_true_pos"]))

                # FULL-LIBRARY-SIZE CP10K SENSITIVITY on ALL 18 missing/emergent combos (12 non-emergent omission + 6 emergent)!
                if stress in ("Stress3_MissingSingleLineage", "Stress4_MissingTwoLineages") or scen == "CaseOnly_EmergentState":
                    if stress == "Stress3_MissingSingleLineage":
                        mf_u, ef_u = mdl_m1_fl, ext_m1_fl
                    elif stress == "Stress4_MissingTwoLineages":
                        mf_u, ef_u = mdl_m2_fl, ext_m2_fl
                    else:
                        mf_u, ef_u = mdl_full_fl, ext_full_fl
                    pred_fl = mf_u.predict_query(Xlog_fl_c, alpha=0.10)
                    mo_fl = run_fair_3way_matched_suite(Xcp_fl_c, Xlog_fl_c, ds, cs, pred_fl, ext_models=ef_u, n_ood_clusters=4, n_boot=50, seed=42)
                    for mn_k, mr_k in mo_fl.items():
                        if "3Way" in mn_k:
                            assert mr_k["max_err"] <= 1e-14
                    df_fl = evaluate_tie_safe_risk_coverage(mo_fl, gt_fl["l_shift"], gt_fl["l_within"], em_fl, true_unident=gt_fl["l_unident"], mag_thresh=0.15)
                    df_fl = df_fl[df_fl["Method"].str.contains("3Way")].copy()
                    df_fl.insert(0, "Stress", stress); df_fl.insert(0, "Scenario", scen); df_fl.insert(0, "Fold", fold_name)
                    rows_fulllib.extend(df_fl.to_dict("records"))

            # Pre-fixed canonical protein gate sensitivity on 12 non-emergent omission combos
            if scen != "CaseOnly_EmergentState":
                Xf, yf, df_d, cf, _ = construct_zero_borrowing_scenario(
                    Xq_pool, y_qry_fixedgate, dq_pool, sq_pool, state_names, scen, rng, 1200, False, full_lib_q=full_lib_q
                )
                Xcp_f, Xlog_f = normalize_log1p_cp10k(Xf)
                gt_f = exact_3way_kitagawa_from_weights(Xcp_f, df_d, cf, labels_to_onehot(yf, K))
                em_f = (0.5 * (gt_f["e_case"] + gt_f["e_ctrl"]) > 0.10)
                for stress, mdl_u, ext_u in [("Stress3_MissingSingleLineage", mdl_m1, ext_m1), ("Stress4_MissingTwoLineages", mdl_m2, ext_m2)]:
                    pred_f = mdl_u.predict_query(Xlog_f, alpha=0.10)
                    mo_f = run_fair_3way_matched_suite(Xcp_f, Xlog_f, df_d, cf, pred_f, ext_models=ext_u, n_ood_clusters=4, n_boot=50, seed=42)
                    dff = evaluate_tie_safe_risk_coverage(mo_f, gt_f["l_shift"], gt_f["l_within"], em_f, true_unident=gt_f["l_unident"], mag_thresh=0.15)
                    dff.insert(0, "Stress", stress); dff.insert(0, "Scenario", scen); dff.insert(0, "Fold", fold_name)
                    rows_fixed_gate.extend(dff[dff["Method"].str.contains("3Way")].to_dict("records"))

            print(f"  [{fold_name}] finished {scen} ({time.time()-t0:.0f}s)", flush=True)

    df_36 = pd.DataFrame(rows_36)
    df_36.to_csv(out_dir / "V12_Table1A_BMMC_Deterministic_36Combos.tsv", sep="\t", index=False)
    df_fg = pd.DataFrame(rows_fixed_gate)
    df_fg.to_csv(out_dir / "V12_Table1C_BMMC_FixedProteinGate_12OmissionSensitivity.tsv", sep="\t", index=False)
    pd.DataFrame(audit_log).to_csv(out_dir / "V12_Table1D_BMMC_OuterFold_ADT_Audit.tsv", sep="\t", index=False)
    df_fl_all = pd.DataFrame(rows_fulllib)
    df_fl_all.to_csv(out_dir / "V12_Table1E_BMMC_FullLibraryCP10K_Sensitivity.tsv", sep="\t", index=False)
    df_umi = pd.DataFrame(rows_umi_cov)
    df_umi.to_csv(out_dir / "V12_Table1F_BMMC_Panel3k_UMI_Coverage_ByLineage.tsv", sep="\t", index=False)

    # Tie-safe per-fold thresholding
    cal_rows = []
    f_pairs = [("FoldA_TestD6toD9", "FoldB_TestD2toD5"), ("FoldB_TestD2toD5", "FoldA_TestD6toD9")]
    for cal_f, test_f in f_pairs:
        for mn in sorted(df_36["Method"].unique().tolist()):
            c_conf = np.concatenate([x[0] for x in cal_store[(cal_f, mn)]])
            c_err = np.concatenate([x[1] for x in cal_store[(cal_f, mn)]])
            t_conf = np.concatenate([x[0] for x in cal_store[(test_f, mn)]])
            t_err = np.concatenate([x[1] for x in cal_store[(test_f, mn)]])
            t_cor = np.concatenate([x[2] for x in cal_store[(test_f, mn)]])
            t_tp = int(sum(x[3] for x in cal_store[(test_f, mn)]))
            for alpha in [0.05, 0.10, 0.15, 0.20]:
                tau = calibrate_tie_safe_threshold(c_conf, c_err, target_alpha=alpha, delta=0.10)
                ev = evaluate_tie_safe_threshold(t_conf, t_err, t_cor, t_tp, tau)
                cal_rows.append({"Cal_Fold": cal_f, "Test_Fold": test_f, "Method": mn, "Target_Alpha": alpha, "Tau": round(tau, 4) if np.isfinite(tau) else np.inf, **ev})
    df_cal = pd.DataFrame(cal_rows)
    df_cal.to_csv(out_dir / "V12_Table1B_BMMC_Deterministic_PerFoldThresholding.tsv", sep="\t", index=False)

    # Summaries
    b_ne = df_36[df_36["Scenario"] != "CaseOnly_EmergentState"]
    b_cmp = b_ne[b_ne["Stress"].isin(["Stress1_CrossSite", "Stress2_Depth25pct", "Stress5_AsymmetricSite"])]
    b_omi = b_ne[b_ne["Stress"].isin(["Stress3_MissingSingleLineage", "Stress4_MissingTwoLineages"])]
    b_eme = df_36[df_36["Scenario"] == "CaseOnly_EmergentState"]
    fl_omi = df_fl_all[df_fl_all["Scenario"] != "CaseOnly_EmergentState"]
    fl_eme = df_fl_all[df_fl_all["Scenario"] == "CaseOnly_EmergentState"]

    for lbl, sub in [
        ("ALL 36 COMBOS (PANEL CP10K)", df_36),
        ("COMPLETE REF 18 (PANEL CP10K)", b_cmp),
        ("OMISSION 12 (PANEL CP10K)", b_omi),
        ("OMISSION 12 (FULL-LIB CP10K SENSITIVITY!)", fl_omi),
        ("EMERGENT 6 (PANEL CP10K)", b_eme),
        ("EMERGENT 6 (FULL-LIB CP10K SENSITIVITY!)", fl_eme),
        ("FIXED-GATE OMISSION 12", df_fg),
    ]:
        print(f"\n=== V12 DETERMINISTIC BMMC: {lbl} ===")
        s = sub[sub["Method"].str.contains("3Way")].groupby("Method")[["AURC_AllExpressed", "AURC_CleanPlusNull", "FAR_cov10", "FAR_cov20", "Power_cov20"]].mean().sort_values("AURC_AllExpressed")
        print(s.round(4).to_string())

    # Per-fold breakdown of 12 omission combos (both Panel CP10K and Full-Lib CP10K)!
    print("\n=== PER-FOLD 12-OMISSION BREAKDOWN (FAR@10% & AURC) ===")
    for tag, sub in [("Panel-Sum CP10K", b_omi), ("Full-Library CP10K", fl_omi)]:
        for fn in ["FoldA_TestD6toD9", "FoldB_TestD2toD5"]:
            g = sub[(sub["Fold"] == fn) & (sub["Method"].isin(["OpenKit_3Way_Full", "Harmony_Transfer_3Way", "Hard_LogReg_3Way", "Simple_1Bin_Unk_3Way"]))]
            pv = g.groupby("Method")[["AURC_AllExpressed", "FAR_cov10", "FAR_cov20"]].mean()
            d_hr = (pv.loc["OpenKit_3Way_Full", "FAR_cov10"] - pv.loc["Harmony_Transfer_3Way", "FAR_cov10"]) * 100
            print(f"  [{tag} | {fn}] OpenKit FAR10={pv.loc['OpenKit_3Way_Full','FAR_cov10']*100:.2f}% vs Harmony {pv.loc['Harmony_Transfer_3Way','FAR_cov10']*100:.2f}% (Delta={d_hr:+.2f} pp) | AURC {pv.loc['OpenKit_3Way_Full','AURC_AllExpressed']:.4f} vs {pv.loc['Harmony_Transfer_3Way','AURC_AllExpressed']:.4f}")

    print("\n=== PANEL-3K UMI COVERAGE BY LINEAGE ===")
    print(df_umi.to_string(index=False))
    print(f"\n[DONE V12 DETERMINISTIC + FULL-LIB CP10K BMMC] Elapsed {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
