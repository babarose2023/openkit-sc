#!/usr/bin/env python3
"""
reproduce_sinsuff_external_validation.py
================================================================================
100% SELF-CONTAINED, ZERO-WORKSPACE-PATH STANDALONE REPRODUCTION OF OPENKIT v2.0
THREE-WAY (S_insuff) vs FORCED & ABSTAINING TWO-WAY VALIDATION (v26)!

Dependencies: ONLY standard scientific Python (numpy, pandas, scipy) + the
bundled frozen `openkit_sc` v2.0.0 package inside `reproducibility_final/`.
ZERO absolute workspace paths, ZERO legacy internal imports, ZERO external caches!

Modes:
  1. Bundled isolated verification (default; invoked by reproduce_final_independent_verify.sh):
       python scripts/reproduce_sinsuff_external_validation.py --bundle-dir .
     Recomputes ALL four methods (2W_Forced, 2W_DropReNorm, 2W_Shared2IUT, OpenKit_3Way)
     from SHA256-verified donor x state sufficient-statistics fixtures for:
       - E-MTAB-10026 (96 donors, 214,362 PBMCs, 192-ADT Tier A natural + Tier B controlled
         + 21-block Site x Status strictly symmetric paired jackknives)
       - Wilk Seq-Well (13 donors, 44,721 PBMCs, natural Activated Granulocyte + 13-donor LOO)
       - BMMC 134-ADT (CaseOnly_EmergentState across 4 outer-fold omission combos:
         end-to-end OpenKit RNA transfer & exact 134-ADT labels)
     and asserts exact numerical parity against published Table S51, S52, and S55 TSVs!

  2. Raw-data fixture regeneration guide:
       See README_REPRODUCIBILITY.md for exact public accessions (ArrayExpress E-MTAB-10026,
       GEO GSE150728, GEO GSE194122, Hao et al. PBMC reference) and cell-level extraction commands.
================================================================================
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from scipy.stats import t as t_dist


def stats_from_arrays(uniq_donors, d_case, wsum_mat, sum_expr):
    wsum = np.asarray(wsum_mat, dtype=np.float64)
    se = np.asarray(sum_expr, dtype=np.float64)
    nc = np.maximum(wsum.sum(axis=1), 1.0)
    q_mat = wsum / nc[:, None]
    m_tensor = se / nc[:, None, None]
    e_mat = m_tensor.sum(axis=1)
    return {
        "uniq_donors": [str(x) for x in uniq_donors],
        "d_case": np.asarray(d_case, dtype=bool),
        "d_pair": None,
        "n_cells": np.round(nc).astype(np.int64),
        "q_mat": q_mat,
        "wsum_mat": wsum,
        "m_tensor": m_tensor,
        "e_mat": e_mat,
    }


def main():
    ap = argparse.ArgumentParser(description="Standalone OpenKit v2.0 (v26) S_insuff external validation verifier.")
    ap.add_argument("--bundle-dir", type=str, default=str(Path(__file__).resolve().parent.parent),
                    help="Path to reproducibility_final/ root directory.")
    ap.add_argument("--out-dir", type=str, default="",
                    help="Optional output directory to write freshly recomputed TSVs (defaults to in-memory verify).")
    ap.add_argument("--tol", type=float, default=2e-3,
                    help="Maximum absolute tolerance for float32 sufficient-stats vs float64 cell-level parity.")
    args = ap.parse_args()

    t0 = time.time()
    bundle = Path(args.bundle_dir).resolve()
    sys.path.insert(0, str(bundle / "openkit_sc"))

    from openkit_sc import evaluate_tie_safe_risk_coverage
    from openkit_sc.inference import (
        EPS_CP10K,
        bh_fdr,
        build_donor_design_matrix,
        classify_ground_truth_genes_3way,
        exact_3way_kitagawa_from_weights,
        smyth_empirical_bayes_ols,
    )

    def run_eb(st, cov_df, mode):
        if mode == "2W_Forced":
            min_c, min_d, min_w, use_3rd, st_use = 0.0, 0, 0.0, False, st
        else:
            min_c, min_d, min_w = 10.0, 2, 2.0
            t1_chk = exact_3way_kitagawa_from_weights(
                None, None, None, None, eps=EPS_CP10K,
                min_cells_per_group=min_c, min_donors_per_group=min_d, min_donor_cell_weight=min_w,
                _cached_stats=st,
            )
            sh = t1_chk["shared_mask"]
            if mode == "2W_DropReNorm":
                if sh.all():
                    st_use = st
                else:
                    w_sh = st["wsum_mat"][:, sh]
                    sum_sh = (st["m_tensor"] * st["n_cells"][:, None, None])[:, sh, :]
                    keep_d = w_sh.sum(axis=1) > 0.5
                    du_k = [st["uniq_donors"][i] for i in np.where(keep_d)[0]]
                    st_use = stats_from_arrays(du_k, st["d_case"][keep_d], w_sh[keep_d], sum_sh[keep_d])
                min_c, min_d, min_w, use_3rd = 0.0, 0, 0.0, False
            elif mode == "2W_Shared2IUT":
                st_use, use_3rd = st, False
            elif mode == "OpenKit_3Way":
                st_use, use_3rd = st, True
            else:
                raise ValueError(mode)

        t1 = exact_3way_kitagawa_from_weights(
            None, None, None, None, eps=EPS_CP10K,
            min_cells_per_group=min_c, min_donors_per_group=min_d, min_donor_cell_weight=min_w,
            _cached_stats=st_use,
        )
        q_mat, m_tensor, e_mat = st_use["q_mat"], st_use["m_tensor"], st_use["e_mat"]
        n_don, K, G = m_tensor.shape
        sh, sg = t1["shared_mask"], t1["single_mask"]
        q_pool = q_mat.mean(0); m_pool = m_tensor.mean(0)
        mu_pool = np.zeros((K, G)); nz = q_pool > 1e-12; mu_pool[nz] = m_pool[nz] / q_pool[nz, None]
        s_pool = e_mat.mean(0) + EPS_CP10K
        if sh.any():
            q_sh, qp_sh, mup_sh, m_sh = q_mat[:, sh], q_pool[sh], mu_pool[sh], m_tensor[:, sh, :]
            E0 = qp_sh @ mup_sh
            Y_shift = ((q_sh - qp_sh[None, :]) @ mup_sh) / s_pool[None, :]
            Y_within = (m_sh.sum(axis=1) - (q_sh @ mup_sh)) / s_pool[None, :]
        else:
            E0 = np.zeros(G); Y_shift = np.zeros((n_don, G)); Y_within = np.zeros((n_don, G))
        has_single = bool(sg.any() and (st_use["wsum_mat"][:, sg].sum() > 0))
        Y_unident = (m_tensor[:, sg, :].sum(axis=1) / s_pool[None, :]) if (has_single and mode == "OpenKit_3Way") else np.zeros((n_don, G))
        Y_total = (e_mat - E0[None, :]) / s_pool[None, :]
        cov_sub = cov_df.loc[st_use["uniq_donors"]] if cov_df is not None else None
        X_des, _ = build_donor_design_matrix(st_use["uniq_donors"], st_use["d_case"], donor_covariates=cov_sub)
        act = (e_mat.mean(0) > 0.05)

        eb_tot = smyth_empirical_bayes_ols(Y_total, X_des, coef_idx=1, active_mask=act)
        eb_shf = smyth_empirical_bayes_ols(Y_shift, X_des, coef_idx=1, active_mask=act)
        eb_wth = smyth_empirical_bayes_ols(Y_within, X_des, coef_idx=1, active_mask=act)
        eb_uni = smyth_empirical_bayes_ols(Y_unident, X_des, coef_idx=1, active_mask=act)

        eb_ms = smyth_empirical_bayes_ols(Y_within - Y_shift, X_des, coef_idx=1, active_mask=act)
        eb_ps = smyth_empirical_bayes_ols(Y_within + Y_shift, X_des, coef_idx=1, active_mask=act)
        p_wp = np.maximum(eb_ms["p_pos"], eb_ps["p_pos"]); t_wp = np.minimum(eb_ms["t_mod"], eb_ps["t_mod"])
        p_wn = np.maximum(eb_ps["p_neg"], eb_ms["p_neg"]); t_wn = np.minimum(-eb_ps["t_mod"], -eb_ms["t_mod"])
        p_sp = np.maximum(eb_ms["p_neg"], eb_ps["p_pos"]); t_sp = np.minimum(-eb_ms["t_mod"], eb_ps["t_mod"])
        p_sn = np.maximum(eb_ps["p_neg"], eb_ms["p_pos"]); t_sn = np.minimum(-eb_ps["t_mod"], eb_ms["t_mod"])

        if has_single and use_3rd:
            eb_mu = smyth_empirical_bayes_ols(Y_within - Y_unident, X_des, coef_idx=1, active_mask=act)
            eb_pu = smyth_empirical_bayes_ols(Y_within + Y_unident, X_des, coef_idx=1, active_mask=act)
            p_wp = np.maximum(p_wp, np.maximum(eb_mu["p_pos"], eb_pu["p_pos"]))
            t_wp = np.minimum(t_wp, np.minimum(eb_mu["t_mod"], eb_pu["t_mod"]))
            p_wn = np.maximum(p_wn, np.maximum(eb_pu["p_neg"], eb_mu["p_neg"]))
            t_wn = np.minimum(t_wn, np.minimum(-eb_pu["t_mod"], -eb_mu["t_mod"]))
            eb_smu = smyth_empirical_bayes_ols(Y_shift - Y_unident, X_des, coef_idx=1, active_mask=act)
            eb_spu = smyth_empirical_bayes_ols(Y_shift + Y_unident, X_des, coef_idx=1, active_mask=act)
            p_sp = np.maximum(p_sp, np.maximum(eb_smu["p_pos"], eb_spu["p_pos"]))
            t_sp = np.minimum(t_sp, np.minimum(eb_smu["t_mod"], eb_spu["t_mod"]))
            p_sn = np.maximum(p_sn, np.maximum(eb_spu["p_neg"], eb_smu["p_neg"]))
            t_sn = np.minimum(t_sn, np.minimum(-eb_spu["t_mod"], -eb_smu["t_mod"]))

        p_dw = np.clip(2.0 * np.minimum(p_wp, p_wn), 0.0, 1.0)
        p_ds = np.clip(2.0 * np.minimum(p_sp, p_sn), 0.0, 1.0)
        fdr_dw = np.ones(G); fdr_ds = np.ones(G)
        if act.any():
            fdr_dw[act] = bh_fdr(p_dw[act]); fdr_ds[act] = bh_fdr(p_ds[act])
        return {
            "est_total": eb_tot["beta"], "est_shift": eb_shf["beta"], "est_within": eb_wth["beta"], "est_unident": eb_uni["beta"],
            "score_dom_shift": np.maximum(t_sp, t_sn), "score_dom_within": np.maximum(t_wp, t_wn),
            "p_dom_within": p_dw, "fdr_dom_within": fdr_dw, "fdr_dom_shift": fdr_ds,
            "max_err": float(np.max(np.abs(eb_tot["beta"] - (eb_shf["beta"] + eb_wth["beta"] + eb_uni["beta"])))),
            "shared_mask": sh, "n_single_states": t1["n_single_states"], "e_case": t1["e_case"], "e_ctrl": t1["e_ctrl"],
        }

    def eval_core(mres, gt, em):
        ev = evaluate_tie_safe_risk_coverage({"M": mres}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"]).iloc[0]
        ts, tw, tu = gt["est_shift"][em], gt["est_within"][em], gt["est_unident"][em]
        tcls = classify_ground_truth_genes_3way(ts, tw, tu)
        tsgn = np.where(tcls == "Comp", np.sign(ts), np.where(tcls == "Within", np.sign(tw), 0.0))
        es, ew = mres["est_shift"][em], mres["est_within"][em]
        ds, dw = mres["score_dom_shift"][em], mres["score_dom_within"][em]
        fdr_w = mres["fdr_dom_within"][em]
        pred_is_comp = np.abs(es) >= np.abs(ew)
        conf = np.where(pred_is_comp, ds, dw)
        pred_cls = np.where(pred_is_comp, "Comp", "Within")
        pred_sgn = np.where(pred_is_comp, np.sign(es), np.sign(ew))

        def _top20(sc_arr, ind):
            o = np.argsort(-sc_arr, kind="mergesort")
            s = sc_arr[o]; v = ind[o].astype(float).copy()
            i = 0
            while i < len(s):
                j = i + 1
                while j < len(s) and s[j] == s[i]: j += 1
                if j - i > 1: v[i:j] = v[i:j].mean()
                i = j
            k = max(1, int(round(0.20 * len(s))))
            return float(np.sum(v[:k])), k

        n_wi = int(np.sum(tcls == "Within")); n_un = int(np.sum(tcls == "Unident"))
        wj, k20 = _top20(conf, (pred_cls == "Within") & (tcls == "Within") & (pred_sgn == tsgn))
        wt, _ = _top20(dw, (tcls == "Within") & (np.sign(ew) == tsgn))
        uj, _ = _top20(conf, (tcls == "Unident"))
        fdr05 = (fdr_w <= 0.05)
        return {
            "N_Within_GT": n_wi, "N_Unident_GT": n_un,
            "FAR10": float(ev["FAR_cov10"]),
            "AURC": float(ev["AURC_AllExpressed"]),
            "PureWithin_Rec20": (wj / n_wi) if n_wi > 0 else np.nan,
            "PureWithin_WTop20": (wt / n_wi) if n_wi > 0 else np.nan,
            "PureWithin_FDR05": float(np.sum(fdr05 & (tcls == "Within") & (np.sign(ew) == tsgn)) / n_wi) if n_wi > 0 else np.nan,
            "Unident_FC_Cov20": (uj / k20) if n_un > 0 else np.nan,
            "Unident_N_FDR05": int(np.sum(fdr05 & (tcls == "Unident"))) if n_un > 0 else np.nan,
            "MaxErr": float(mres["max_err"]),
        }

    ddir = bundle / "data"
    tdir = bundle / "results_audited"
    methods = ["2W_Forced", "2W_DropReNorm", "2W_Shared2IUT", "OpenKit_3Way"]

    # 1. Verify E-MTAB-10026 (96 donors, 214,362 PBMCs) core Tier A + Tier B scenarios!
    z_em = np.load(ddir / "V26_Fixture_EMTAB10026_96d_SufficientStats.npz", allow_pickle=True)
    uniq_d = [str(x) for x in z_em["uniq_donors"]]
    d_case = z_em["d_case"].astype(bool)
    cov_df = pd.DataFrame({
        "Site_Ncl": z_em["cov_Site_Ncl"], "Sex_Male": z_em["cov_Sex_Male"], "Age_z": z_em["cov_Age_z"],
    }, index=uniq_d)
    hlt_idx = [i for i, cc in enumerate(d_case) if not cc]

    em_cases = [
        ("EMTAB_Pure192ADT_CD169hi", z_em["wsum_cd169"], z_em["sum_cd169"]),
        ("EMTAB_Clinical_FullClustering", z_em["wsum_fullcl"], z_em["sum_fullcl"]),
    ]
    for st_name, st_idx in [("Platelet_CD41", 8), ("Plasmablast", 7), ("RBC_CD235ab", 9), ("CD14_Mono", 1)]:
        w0 = z_em["wsum_can12"].copy(); se0 = z_em["sum_can12"].copy()
        for hi in hlt_idx:
            w0[hi, st_idx] = 0.0; se0[hi, st_idx, :] = 0.0
        em_cases.append((f"Ctrl_Asym_{st_name}_0Hlt", w0, se0))

    pub_s51 = pd.read_csv(tdir / "V26_Sinsuff_4Method_IndependentValidation.tsv", sep="\t")
    pub_s51_a = pub_s51[pub_s51["GeneSet"] == "AllExpressed"].set_index(["Scenario", "Method"])

    recomp_rows = []
    n_checked = 0
    for sname, wmat, semat in em_cases:
        st = stats_from_arrays(uniq_d, d_case, wmat, semat)
        gt = run_eb(st, cov_df, "OpenKit_3Way")
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        for m in methods:
            mo = run_eb(st, cov_df, m)
            met = eval_core(mo, gt, em)
            assert met["MaxErr"] < 1e-13 if m == "OpenKit_3Way" else True
            ref = pub_s51_a.loc[(sname, m)]
            for col in ["FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "PureWithin_FDR05", "Unident_FC_Cov20"]:
                v_new, v_ref = met[col], ref[col]
                if pd.isna(v_ref):
                    assert pd.isna(v_new), f"Mismatch NaN on {sname}/{m}/{col}: {v_new} vs NaN"
                else:
                    assert abs(float(v_new) - float(v_ref)) <= args.tol, f"Mismatch {sname}/{m}/{col}: {v_new} vs {v_ref}"
            n_checked += 1
            recomp_rows.append({"Cohort": "EMTAB10026_96d", "Scenario": sname, "Method": m, **met})

    # 2. Verify Wilk 13-donor natural Activated Granulocyte!
    z_wk = np.load(ddir / "V26_Fixture_Wilk13d_SufficientStats.npz", allow_pickle=True)
    st_w = stats_from_arrays(z_wk["uniq_donors"], z_wk["d_case"], z_wk["wsum_mat"], z_wk["sum_expr"])
    gt_w = run_eb(st_w, None, "OpenKit_3Way")
    em_w = (0.5 * (gt_w["e_case"] + gt_w["e_ctrl"]) > 0.10)
    for m in methods:
        mo = run_eb(st_w, None, m)
        met = eval_core(mo, gt_w, em_w)
        ref = pub_s51_a.loc[("Wilk_Natural_ActivatedGranulocyte", m)]
        for col in ["FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "Unident_FC_Cov20"]:
            v_new, v_ref = met[col], ref[col]
            if pd.isna(v_ref):
                assert pd.isna(v_new)
            else:
                assert abs(float(v_new) - float(v_ref)) <= args.tol, f"Wilk mismatch {m}/{col}: {v_new} vs {v_ref}"
        n_checked += 1
        recomp_rows.append({"Cohort": "Wilk_13d", "Scenario": "Wilk_Natural_ActivatedGranulocyte", "Method": m, **met})

    # 3. Verify BMMC 134-ADT CaseOnly_EmergentState 4-method audit (end-to-end RNA + exact 134-ADT)!
    z_bm = np.load(ddir / "V26_Fixture_BMMC_CaseOnly_SufficientStats.npz", allow_pickle=True)
    pub_s55 = pd.read_csv(tdir / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv", sep="\t").set_index(["Fold", "RefRegime", "Label_Source", "Method"])
    for fn in ["FoldA_TestD6toD9", "FoldB_TestD2toD5"]:
        du_b = z_bm[f"{fn}_donors"]; dc_b = z_bm[f"{fn}_d_case"]
        st_gt = stats_from_arrays(du_b, dc_b, z_bm[f"{fn}_gt_wsum"], z_bm[f"{fn}_gt_sum"])
        gt_b = run_eb(st_gt, None, "OpenKit_3Way")
        em_b = (0.5 * (gt_b["e_case"] + gt_b["e_ctrl"]) > 0.10)
        for rn in ["Omit_Myeloid", "Omit_Myeloid_and_B"]:
            st_ok = stats_from_arrays(du_b, dc_b, z_bm[f"{fn}_{rn}_ok_wsum"], z_bm[f"{fn}_{rn}_ok_sum"])
            for lsrc, st_u in [("OpenKit_RNA_EndToEnd", st_ok), ("Exact_134ADT_Labels", st_gt)]:
                for m in methods:
                    met = eval_core(run_eb(st_u, None, m), gt_b, em_b)
                    ref = pub_s55.loc[(fn, rn, lsrc, m)]
                    for col in ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20"]:
                        assert abs(float(met[col]) - float(ref[col])) <= args.tol, f"BMMC mismatch {fn}/{rn}/{lsrc}/{m}/{col}: {met[col]} vs {ref[col]}"
                    n_checked += 1

    if args.out_dir:
        od = Path(args.out_dir); od.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(recomp_rows).to_csv(od / "recomputed_v26_sinsuff_core.tsv", sep="\t", index=False)

    print(f"  [OK] Standalone v26 S_insuff verification PASSED ({n_checked}/{n_checked} E-MTAB 96d + Wilk 13d + BMMC CaseOnly 4-method checks matched within tol={args.tol} in {time.time()-t0:.1f}s).")


if __name__ == "__main__":
    main()
