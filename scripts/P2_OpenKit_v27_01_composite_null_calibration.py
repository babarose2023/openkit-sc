#!/usr/bin/env python3
"""
P2_OpenKit_v27_01_composite_null_calibration.py
================================================================================
ZERO-WORKSPACE-PATH STANDALONE KNOWN-INJECTION SEMI-SYNTHETIC MISATTRIBUTION
STRESS TEST (Table S56) ON REAL 96-DONOR HUMAN CITE-SEQ PROPORTIONS & COVARIATES.

Evaluates empirical non-injected call fraction and injected-signal detection
rate under known zero-injection labels when real case-control composition shifts
and a condition-dependent single-arm S_insuff state (Plasmablast or CD14_Mono)
are simultaneously active across 20 Monte Carlo replicates (E-MTAB-10026;
96 donors; ~COVID + Site + Sex + Age_z).

Methodological Scope Note:
  - Evaluates empirical misattribution against known binary injection labels
    (80% non-injected delta_within == 0 vs 20% 1.45x within-state injected).
  - Does NOT equate binary injection status with strict dominance-IUT truth
    (in the CD14_Mono stress regime, 33-52 of 600 injected genes do not exceed
    the strict |beta_within| > max(|beta_shift|, |beta_unident|) dominance
    estimand under expected expression).
  - Whole_PB tests total expression contrast (beta_total != 0); reporting its
    non-injected call fraction measures misattribution if total-DE calls are
    interpreted as within-state DE, rather than testing Whole_PB's nominal FDR
    for its own total-DE target.

Usage:
  1. Generate/write Table S56 from workspace or bundle:
       python scripts/P2_OpenKit_v27_01_composite_null_calibration.py \
           --bundle-dir . --out-dir results_audited
  2. Isolated /tmp parity verification (invoked by reproduce_final_independent_verify.sh):
       python scripts/P2_OpenKit_v27_01_composite_null_calibration.py \
           --bundle-dir . --out-dir /tmp/s56_chk --verify
================================================================================
"""

from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import argparse
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd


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
    ap = argparse.ArgumentParser(description="Standalone known-injection semi-synthetic misattribution stress test (Table S56).")
    ap.add_argument("--bundle-dir", type=str, default=str(Path(__file__).resolve().parent.parent),
                    help="Root directory containing openkit_sc/ and data/ (or results/v17_sprint_audit/).")
    ap.add_argument("--out-dir", type=str, default="",
                    help="Directory to write V27_CompositeNull_Calibration_20Rep_Summary.tsv (defaults to results/v17_sprint_audit if present, else bundle-dir/results_audited).")
    ap.add_argument("--verify", action="store_true",
                    help="Assert exact numerical parity against bundle-dir/results_audited/V27_CompositeNull_Calibration_20Rep_Summary.tsv.")
    ap.add_argument("--tol", type=float, default=1e-6, help="Max absolute tolerance for --verify parity check.")
    args = ap.parse_args()

    t0 = time.time()
    root = Path(args.bundle_dir).resolve()
    sys.path.insert(0, str(root / "openkit_sc"))

    from openkit_sc.inference import (
        EPS_CP10K,
        bh_fdr,
        build_donor_design_matrix,
        exact_3way_kitagawa_from_weights,
        smyth_empirical_bayes_ols,
    )

    # Locate fixture cleanly via relative paths (bundle data/ first, then workspace results/v17_sprint_audit/)
    cand_fix = [
        root / "data/V26_Fixture_EMTAB10026_96d_SufficientStats.npz",
        root / "results/v17_sprint_audit/V26_Fixture_EMTAB10026_96d_SufficientStats.npz",
    ]
    fix_path = next((p for p in cand_fix if p.exists()), None)
    assert fix_path is not None, f"Fixture V26_Fixture_EMTAB10026_96d_SufficientStats.npz not found under {root}"

    def run_whole_pb(st: dict, cov_df: pd.DataFrame) -> dict:
        e_mat = st["e_mat"]
        G = e_mat.shape[1]
        s_pool = e_mat.mean(0) + EPS_CP10K
        Y_tot = (e_mat - e_mat.mean(0, keepdims=True)) / s_pool[None, :]
        X_des, _ = build_donor_design_matrix(st["uniq_donors"], st["d_case"], donor_covariates=cov_df.loc[st["uniq_donors"]])
        act = (e_mat.mean(0) > 0.05)
        eb = smyth_empirical_bayes_ols(Y_tot, X_des, coef_idx=1, active_mask=act)
        p = np.where(act, np.clip(2.0 * np.minimum(eb["p_pos"], eb["p_neg"]), 0.0, 1.0), 1.0)
        fdr = np.ones(G, dtype=np.float64)
        if act.sum() > 0:
            fdr[act] = bh_fdr(p[act])
        return {"p": p, "fdr": fdr, "active": act}

    def run_eb_mode(st: dict, cov_df: pd.DataFrame, mode: str) -> dict:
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
            Y_shift = ((q_sh - qp_sh[None, :]) @ mup_sh) / s_pool[None, :]
            Y_within = (m_sh.sum(axis=1) - (q_sh @ mup_sh)) / s_pool[None, :]
        else:
            Y_shift = np.zeros((n_don, G)); Y_within = np.zeros((n_don, G))
        has_single = bool(sg.any() and (st_use["wsum_mat"][:, sg].sum() > 0))
        Y_unident = (m_tensor[:, sg, :].sum(axis=1) / s_pool[None, :]) if (has_single and mode == "OpenKit_3Way") else np.zeros((n_don, G))
        X_des, _ = build_donor_design_matrix(st_use["uniq_donors"], st_use["d_case"], donor_covariates=cov_df.loc[st_use["uniq_donors"]])
        act = (e_mat.mean(0) > 0.05)

        eb_ms = smyth_empirical_bayes_ols(Y_within - Y_shift, X_des, coef_idx=1, active_mask=act)
        eb_ps = smyth_empirical_bayes_ols(Y_within + Y_shift, X_des, coef_idx=1, active_mask=act)
        p_wp = np.maximum(eb_ms["p_pos"], eb_ps["p_pos"])
        p_wn = np.maximum(eb_ps["p_neg"], eb_ms["p_neg"])
        if has_single and use_3rd:
            eb_mu = smyth_empirical_bayes_ols(Y_within - Y_unident, X_des, coef_idx=1, active_mask=act)
            eb_pu = smyth_empirical_bayes_ols(Y_within + Y_unident, X_des, coef_idx=1, active_mask=act)
            p_wp = np.maximum(p_wp, np.maximum(eb_mu["p_pos"], eb_pu["p_pos"]))
            p_wn = np.maximum(p_wn, np.maximum(eb_pu["p_neg"], eb_mu["p_neg"]))

        p_dw = np.clip(2.0 * np.minimum(p_wp, p_wn), 0.0, 1.0)
        fdr_dw = np.ones(G, dtype=np.float64)
        if act.sum() > 0:
            fdr_dw[act] = bh_fdr(p_dw[act])
        return {"p": np.where(act, p_dw, 1.0), "fdr": fdr_dw, "active": act}

    def run_stress_regime(regime_name, uniq_donors, wsum_orig, sum_orig, d_case, cov_df, s_names, sinsuff_state, n_reps=20, seed_base=2027):
        D, K, G = sum_orig.shape
        wsum = wsum_orig.copy().astype(np.float64)
        idx_ins = s_names.index(sinsuff_state)
        wsum[d_case == 0, idx_ins] = 0.0

        tot_k = np.maximum(wsum_orig.sum(axis=0), 1e-9)
        mu_base = sum_orig.sum(axis=0) / tot_k[:, None]
        mu_dk_obs = np.divide(
            sum_orig,
            np.maximum(wsum_orig[:, :, None], 1e-9),
            out=np.zeros_like(sum_orig, dtype=np.float64),
            where=wsum_orig[:, :, None] > 0.5,
        )
        resid_dk = np.where(wsum_orig[:, :, None] > 0.5, mu_dk_obs - mu_base[None, :, :], 0.0)

        other_mask = np.ones(K, dtype=bool); other_mask[idx_ins] = False
        other_mean = np.maximum(mu_base[other_mask].mean(axis=0), 0.05)
        sinsuff_enriched = (mu_base[idx_ins] > 0.5) & (mu_base[idx_ins] / other_mean >= 2.0)

        shared_std = mu_base[other_mask].std(axis=0)
        shared_mean = np.maximum(mu_base[other_mask].mean(axis=0), 0.05)
        comp_enriched = (~sinsuff_enriched) & (shared_std / shared_mean >= 1.2) & (shared_mean > 0.1)

        methods = ["Whole_PB", "2W_Forced", "2W_DropReNorm", "2W_Shared2IUT", "OpenKit_3Way"]
        per_method = {m: [] for m in methods}

        for rep in range(n_reps):
            rng = np.random.default_rng(seed_base + rep * 37)
            perm_d = rng.permutation(D)
            mu_sim = np.clip(mu_base[None, :, :] + resid_dk[perm_d], 0.0, None)

            active_base = mu_base.mean(axis=0) > 0.08
            cand_idx = np.where(active_base)[0]
            n_inj = min(600, len(cand_idx) // 4)
            inj_idx = rng.choice(cand_idx, size=n_inj, replace=False)
            is_inj = np.zeros(G, dtype=bool); is_inj[inj_idx] = True
            is_noninj = ~is_inj

            signs = rng.choice([-1.0, 1.0], size=n_inj)
            fc = np.where(signs > 0, 1.45, 1.0 / 1.45)
            for gi, mult in zip(inj_idx, fc):
                mu_sim[d_case == 1, :, gi] = np.clip(mu_sim[d_case == 1, :, gi] * mult, 0.0, None)
                mu_sim[d_case == 1, idx_ins, gi] = np.clip(mu_base[idx_ins, gi] + resid_dk[perm_d[d_case == 1], idx_ins, gi], 0.0, None)

            sum_sim = mu_sim * wsum[:, :, None]
            st = stats_from_arrays(uniq_donors, d_case, wsum, sum_sim)

            res_map = {"Whole_PB": run_whole_pb(st, cov_df)}
            for m in ["2W_Forced", "2W_DropReNorm", "2W_Shared2IUT", "OpenKit_3Way"]:
                res_map[m] = run_eb_mode(st, cov_df, mode=m)

            for m in methods:
                r = res_map[m]
                act = r["active"]
                called05 = act & (r["fdr"] <= 0.05)
                n_call = int(called05.sum())
                n_noninj_call = int((called05 & is_noninj).sum())
                n_inj_call = int((called05 & is_inj).sum())
                noninj_frac = (n_noninj_call / n_call) if n_call > 0 else 0.0
                inj_det = n_inj_call / max(int((is_inj & act).sum()), 1)

                ni_act = is_noninj & act
                sins_ni = ni_act & sinsuff_enriched
                comp_ni = ni_act & comp_enriched
                per_method[m].append({
                    "NonInjected_p05": float((r["p"][ni_act] < 0.05).mean()) if ni_act.sum() > 0 else np.nan,
                    "Comp_NonInjected_p05": float((r["p"][comp_ni] < 0.05).mean()) if comp_ni.sum() > 0 else np.nan,
                    "Sinsuff_NonInjected_p05": float((r["p"][sins_ni] < 0.05).mean()) if sins_ni.sum() > 0 else np.nan,
                    "Comp_NonInjected_BH05": float((called05[comp_ni]).mean()) if comp_ni.sum() > 0 else np.nan,
                    "Sinsuff_NonInjected_BH05": float((called05[sins_ni]).mean()) if sins_ni.sum() > 0 else np.nan,
                    "NonInjected_CallFrac_BH05": noninj_frac,
                    "Injected_DetectRate_BH05": inj_det,
                    "N_Called_BH05": n_call,
                    "N_NonInjected_Calls_BH05": n_noninj_call,
                    "N_Sinsuff_NonInj": int(sins_ni.sum()),
                    "N_Comp_NonInj": int(comp_ni.sum()),
                })

        rows = []
        for m in methods:
            dfm = pd.DataFrame(per_method[m])
            rows.append({
                "Regime": regime_name,
                "S_insuff_State": sinsuff_state,
                "N_Replicates": n_reps,
                "N_Donors": D,
                "Method": m,
                "N_Comp_NonInj_Mean": round(float(dfm["N_Comp_NonInj"].mean()), 1),
                "N_Sinsuff_NonInj_Mean": round(float(dfm["N_Sinsuff_NonInj"].mean()), 1),
                "NonInjected_p05_Mean": round(float(dfm["NonInjected_p05"].mean()), 4),
                "NonInjected_p05_SEM": round(float(dfm["NonInjected_p05"].sem()), 4),
                "Comp_NonInjected_p05_Mean": round(float(dfm["Comp_NonInjected_p05"].mean()), 4),
                "Sinsuff_NonInjected_p05_Mean": round(float(dfm["Sinsuff_NonInjected_p05"].mean()), 4),
                "Comp_NonInjected_BH05_Mean": round(float(dfm["Comp_NonInjected_BH05"].mean()), 4),
                "Sinsuff_NonInjected_BH05_Mean": round(float(dfm["Sinsuff_NonInjected_BH05"].mean()), 4),
                "NonInjected_CallFrac_BH05_Mean": round(float(dfm["NonInjected_CallFrac_BH05"].mean()), 4),
                "NonInjected_CallFrac_BH05_SEM": round(float(dfm["NonInjected_CallFrac_BH05"].sem()), 4),
                "Injected_DetectRate_BH05_Mean": round(float(dfm["Injected_DetectRate_BH05"].mean()), 4),
                "Injected_DetectRate_BH05_SEM": round(float(dfm["Injected_DetectRate_BH05"].sem()), 4),
                "N_Called_BH05_Mean": round(float(dfm["N_Called_BH05"].mean()), 1),
                "N_NonInjected_Calls_BH05_Mean": round(float(dfm["N_NonInjected_Calls_BH05"].mean()), 1),
            })
        return rows

    z = np.load(fix_path, allow_pickle=True)
    uniq_donors = [str(x) for x in z["uniq_donors"]]
    d_case = z["d_case"].astype(np.int32)
    cov_df = pd.DataFrame({
        "Site_Ncl": z["cov_Site_Ncl"].astype(np.float64),
        "Sex_Male": z["cov_Sex_Male"].astype(np.float64),
        "Age_z": z["cov_Age_z"].astype(np.float64),
    }, index=uniq_donors)
    s_names = [str(x) for x in z["st12_names"]]
    wsum = z["wsum_can12"].astype(np.float64)
    sum_expr = z["sum_can12"].astype(np.float64)

    all_rows = []
    all_rows.extend(run_stress_regime(
        "KnownInjection_RealComp_CaseOnly_Plasmablast", uniq_donors, wsum, sum_expr, d_case, cov_df, s_names,
        sinsuff_state="Plasmablast", n_reps=20, seed_base=2027,
    ))
    all_rows.extend(run_stress_regime(
        "KnownInjection_RealComp_CaseOnly_CD14Mono", uniq_donors, wsum, sum_expr, d_case, cov_df, s_names,
        sinsuff_state="CD14_Mono", n_reps=20, seed_base=3027,
    ))
    df = pd.DataFrame(all_rows)

    if args.out_dir:
        out_dir = Path(args.out_dir).resolve()
    elif (root / "results/v17_sprint_audit").exists():
        out_dir = root / "results/v17_sprint_audit"
    else:
        out_dir = root / "results_audited"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_p = out_dir / "V27_CompositeNull_Calibration_20Rep_Summary.tsv"
    df.to_csv(out_p, sep="\t", index=False)

    if args.verify:
        ref_p = root / "results_audited/V27_CompositeNull_Calibration_20Rep_Summary.tsv"
        assert ref_p.exists(), f"Reference S56 TSV missing at {ref_p}"
        ref_df = pd.read_csv(ref_p, sep="\t")
        assert list(df.columns) == list(ref_df.columns), "S56 column mismatch!"
        assert len(df) == len(ref_df) == 10, f"S56 row count mismatch: {len(df)}"
        num_cols = [c for c in df.columns if c not in ("Regime", "S_insuff_State", "Method")]
        max_diff = 0.0
        for c in num_cols:
            d_c = float(np.max(np.abs(df[c].to_numpy(dtype=float) - ref_df[c].to_numpy(dtype=float))))
            max_diff = max(max_diff, d_c)
            assert d_c <= args.tol, f"S56 parity mismatch in {c}: max|diff|={d_c:.2e} > {args.tol}"
        print(f"  [OK] Standalone Table S56 known-injection stress test verified (10/10 rows, max|diff|={max_diff:.2e} in {time.time()-t0:.1f}s).")
    else:
        print(f"[SAVED] {out_p} ({len(df)} rows in {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
