#!/usr/bin/env python3
"""Unit tests verifying Theorem 1, Theorem 2 covariate conservation, global-null calibration,
platform-invariant OOD shift resilience, tie-safe abstain-all, and AnnData API."""

import numpy as np
import pandas as pd
import anndata as ad
from openkit_sc import (
    OpenKitTransferModel,
    covariate_adjusted_3way_eb,
    exact_3way_kitagawa_from_weights,
    labels_to_onehot,
    normalize_log1p_cp10k,
    calibrate_tie_safe_threshold,
    evaluate_tie_safe_threshold,
    openkit_decompose_anndata,
)


def _synth_multi_donor(n_donors=16, n_cells_per_d=80, G=120, K=4, seed=42, pure_null=False, add_age_confound=False):
    rng = np.random.default_rng(seed)
    X_list, d_list, c_list, y_list, age_map = [], [], [], [], {}
    base_mu = rng.gamma(2.0, 1.5, size=(K, G))
    for d in range(n_donors):
        is_c = d >= (n_donors // 2)
        age = (55.0 + rng.normal(0, 5)) if (add_age_confound and is_c) else (35.0 + rng.normal(0, 5))
        age_map[f"D{d:02d}"] = age
        props = np.array([0.4, 0.3, 0.2, 0.1])
        if (not pure_null) and is_c:
            props = np.array([0.2, 0.3, 0.2, 0.3])  # true composition shift on state 3 vs 0
        y_d = rng.choice(K, size=n_cells_per_d, p=props)
        mu_d = base_mu[y_d].copy()
        if add_age_confound:
            # First 20 genes purely driven by age!
            mu_d[:, :20] *= np.exp(0.03 * (age - 45.0))
        if (not pure_null) and is_c:
            # Genes 20..40 true within-state DE across all states!
            mu_d[:, 20:40] *= 2.2
        counts = rng.poisson(np.maximum(mu_d, 0.05)).astype(np.float32)
        X_list.append(counts)
        d_list.append(np.full(n_cells_per_d, f"D{d:02d}"))
        c_list.append(np.full(n_cells_per_d, is_c))
        y_list.append(y_d)
    X = np.vstack(X_list)
    donors = np.concatenate(d_list)
    is_case = np.concatenate(c_list)
    y = np.concatenate(y_list)
    cov_df = pd.DataFrame({"age": [age_map[f"D{d:02d}"] for d in range(n_donors)]}, index=[f"D{d:02d}" for d in range(n_donors)])
    return X, donors, is_case, y, cov_df


def test_theorem1_and_theorem2_exact_conservation():
    X, donors, is_case, y, cov_df = _synth_multi_donor(n_donors=16, add_age_confound=True, seed=1)
    # Force state 3 to be case-only single-group state
    y_single = y.copy()
    y_single[(~is_case) & (y_single == 3)] = 0
    Xcp, _ = normalize_log1p_cp10k(X)
    W = labels_to_onehot(y_single, 4)

    t1 = exact_3way_kitagawa_from_weights(Xcp, donors, is_case, W)
    assert t1["max_err"] < 1e-13, f"Theorem 1 conservation err {t1['max_err']}"
    assert t1["n_single_states"] == 1

    t2 = covariate_adjusted_3way_eb(Xcp, donors, is_case, W, donor_covariates=cov_df)
    assert t2["donor_max_err"] < 1e-13, f"Donor conservation err {t2['donor_max_err']}"
    assert t2["max_err"] < 1e-13, f"Covariate-adjusted beta conservation err {t2['max_err']}"
    assert "age" in t2["design_cols"]


def test_global_null_calibration_and_iut_validity():
    X, donors, is_case, y, cov_df = _synth_multi_donor(n_donors=24, G=600, pure_null=True, seed=7)
    Xcp, _ = normalize_log1p_cp10k(X)
    W = labels_to_onehot(y, 4)
    res = covariate_adjusted_3way_eb(Xcp, donors, is_case, W, donor_covariates=cov_df)
    fpr_total = float((res["p_total"] < 0.05).mean())
    fpr_dom_w = float((res["p_dom_within"] < 0.05).mean())
    fpr_dom_s = float((res["p_dom_shift"] < 0.05).mean())
    assert fpr_total < 0.10, f"Total null FPR too high: {fpr_total}"
    assert fpr_dom_w <= 0.05, f"IUT within null FPR violated: {fpr_dom_w}"
    assert fpr_dom_s <= 0.05, f"IUT shift null FPR violated: {fpr_dom_s}"
    assert (res["fdr_dom_within"] <= 0.05).sum() == 0
    assert (res["fdr_dom_shift"] <= 0.05).sum() == 0


def test_platform_invariant_ood_gate_resists_affine_shift():
    X_ref, d_ref, _, y_ref, _ = _synth_multi_donor(n_donors=8, n_cells_per_d=150, G=300, K=4, pure_null=True, seed=11)
    _, Xr_log = normalize_log1p_cp10k(X_ref)
    mdl = OpenKitTransferModel(n_hvgs=200, seed=11).fit(Xr_log, y_ref, d_ref, ["S0", "S1", "S2", "S3"])

    # Simulate severe cross-platform gene-capture distortion (gene-specific multiplicative efficiency!)
    rng = np.random.default_rng(12)
    X_q, _, _, y_q, _ = _synth_multi_donor(n_donors=6, n_cells_per_d=150, G=300, K=4, pure_null=True, seed=13)
    gene_eff = rng.lognormal(mean=-0.3, sigma=0.7, size=(1, 300)).astype(np.float32)
    X_q_shift = np.round(X_q * gene_eff)
    _, Xq_log = normalize_log1p_cp10k(X_q_shift)
    pred = mdl.predict_query(Xq_log)
    assert pred["frac_ood_dist"] < 0.15, f"Platform-invariant distance gate over-triggered: {pred['frac_ood_dist']}"


def test_tie_safe_abstain_all_adversarial():
    cal_c = np.full(100, 5.0)
    cal_e = np.ones(100, dtype=int)
    tau = calibrate_tie_safe_threshold(cal_c, cal_e, target_alpha=0.10)
    assert not np.isfinite(tau)
    for sc in (5.0, 7.0):
        ev = evaluate_tie_safe_threshold(np.full(100, sc), np.ones(100), np.zeros(100), 10, tau)
        assert ev["N_Called"] == 0 and ev["Abstain_All"] is True and np.isnan(ev["Empirical_FAR"])


def test_anndata_native_api_end_to_end():
    X_r, d_r, _, y_r, _ = _synth_multi_donor(n_donors=6, n_cells_per_d=100, G=250, K=4, pure_null=True, seed=21)
    X_q, d_q, c_q, _, cov_q = _synth_multi_donor(n_donors=12, n_cells_per_d=100, G=250, K=4, pure_null=False, add_age_confound=True, seed=22)
    genes = [f"G{i}" for i in range(250)]
    ad_r = ad.AnnData(X=X_r, obs=pd.DataFrame({"cell_type": [f"S{i}" for i in y_r], "donor": d_r}), var=pd.DataFrame(index=genes))
    age_vec = [cov_q.loc[d, "age"] for d in d_q]
    ad_q = ad.AnnData(
        X=X_q,
        obs=pd.DataFrame({"donor": d_q, "disease": np.where(c_q, "Case", "Ctrl"), "age": age_vec}),
        var=pd.DataFrame(index=genes),
    )
    res = openkit_decompose_anndata(
        ad_q, ad_r, ref_label_key="cell_type", ref_donor_key="donor",
        query_donor_key="donor", condition_key="disease", case_value="Case",
        covariate_keys=["age"], n_hvgs=200, seed=42,
    )
    assert res["max_err"] < 1e-13
    assert "openkit_state" in ad_q.obs.columns
    assert len(res["gene_table"]) == 250


def test_min_group_prop_sinsuff_trigger_and_conservation():
    """Verify proportion-adaptive min_group_prop isolates trace bleed-through into S_insuff."""
    X, donors, is_case, y, cov_df = _synth_multi_donor(n_donors=24, n_cells_per_d=200, G=120, K=4, seed=31)
    y_bleed = y.copy()
    # Remove state 3 from controls except 15 trace misclassified cells (0.625% of ctrl arm)
    ctrl_idx = np.where(~is_case)[0]
    y_bleed[ctrl_idx[y_bleed[ctrl_idx] == 3]] = 0
    # Inject 3 bleed-through cells into each of 5 control donors (15 total -> breaks O(1) >=10 / >=2d)
    ctrl_donors = sorted(np.unique(donors[~is_case]))
    for cd in ctrl_donors[:5]:
        c_cells = np.where((donors == cd) & (~is_case))[0][:3]
        y_bleed[c_cells] = 3
    Xcp, _ = normalize_log1p_cp10k(X)
    W = labels_to_onehot(y_bleed, 4)

    r0 = covariate_adjusted_3way_eb(Xcp, donors, is_case, W, donor_covariates=cov_df, min_group_prop=0.0)
    r1 = covariate_adjusted_3way_eb(Xcp, donors, is_case, W, donor_covariates=cov_df, min_group_prop=0.01)
    assert r0["n_single_states"] == 0, f"Expected O(1) bleed-through at mgp=0.0, got {r0['n_single_states']}"
    assert r1["n_single_states"] == 1, f"Expected S_insuff trigger at mgp=0.01, got {r1['n_single_states']}"
    assert r1["single_mask"][3] and r1["max_err"] < 1e-13 and r1["donor_max_err"] < 1e-13


def test_donor_wls_exact_theorem2_conservation():
    """Verify positive donor weights (WLS) preserve Theorem 2 conservation <= 1e-13."""
    X, donors, is_case, y, cov_df = _synth_multi_donor(n_donors=16, add_age_confound=True, seed=37)
    Xcp, _ = normalize_log1p_cp10k(X)
    W = labels_to_onehot(y, 4)
    w_vec = np.linspace(1.0, 10.0, 16)
    r_wls = covariate_adjusted_3way_eb(Xcp, donors, is_case, W, donor_covariates=cov_df, donor_weights=w_vec)
    assert r_wls["max_err"] < 1e-13, f"WLS beta conservation err {r_wls['max_err']}"
    assert r_wls["donor_max_err"] < 1e-13, f"WLS donor conservation err {r_wls['donor_max_err']}"


def test_enable_ood_false_and_min_group_prop_anndata():
    """Verify enable_ood=False (closed mode) and min_group_prop forward cleanly in AnnData API."""
    X_r, d_r, _, y_r, _ = _synth_multi_donor(n_donors=6, n_cells_per_d=100, G=250, K=4, pure_null=True, seed=41)
    X_q, d_q, c_q, _, cov_q = _synth_multi_donor(n_donors=12, n_cells_per_d=100, G=250, K=4, pure_null=False, add_age_confound=True, seed=42)
    genes = [f"G{i}" for i in range(250)]
    ad_r = ad.AnnData(X=X_r, obs=pd.DataFrame({"cell_type": [f"S{i}" for i in y_r], "donor": d_r}), var=pd.DataFrame(index=genes))
    ad_q = ad.AnnData(
        X=X_q,
        obs=pd.DataFrame({"donor": d_q, "disease": np.where(c_q, "Case", "Ctrl"), "age": [cov_q.loc[d, "age"] for d in d_q]}),
        var=pd.DataFrame(index=genes),
    )
    res_closed = openkit_decompose_anndata(
        ad_q, ad_r, ref_label_key="cell_type", ref_donor_key="donor",
        query_donor_key="donor", condition_key="disease", case_value="Case",
        covariate_keys=["age"], n_hvgs=200, seed=42, enable_ood=False, min_group_prop=0.005,
    )
    assert res_closed["K_open"] == res_closed["K_ref"]
    assert res_closed["frac_ood"] == 0.0
    assert res_closed["max_err"] < 1e-13


def test_enable_anchor_recenter_toggle_anndata():
    """Verify enable_anchor_recenter forwards cleanly in openkit_decompose_anndata."""
    X_r, d_r, _, y_r, _ = _synth_multi_donor(n_donors=6, n_cells_per_d=100, G=250, K=4, pure_null=True, seed=43)
    X_q, d_q, c_q, _, cov_q = _synth_multi_donor(n_donors=12, n_cells_per_d=100, G=250, K=4, pure_null=False, add_age_confound=True, seed=44)
    genes = [f"G{i}" for i in range(250)]
    ad_r = ad.AnnData(X=X_r, obs=pd.DataFrame({"cell_type": [f"S{i}" for i in y_r], "donor": d_r}), var=pd.DataFrame(index=genes))
    ad_q = ad.AnnData(
        X=X_q,
        obs=pd.DataFrame({"donor": d_q, "disease": np.where(c_q, "Case", "Ctrl"), "age": [cov_q.loc[d, "age"] for d in d_q]}),
        var=pd.DataFrame(index=genes),
    )
    r_off = openkit_decompose_anndata(
        ad_q, ad_r, ref_label_key="cell_type", ref_donor_key="donor",
        query_donor_key="donor", condition_key="disease", case_value="Case",
        covariate_keys=["age"], n_hvgs=200, seed=42, enable_anchor_recenter=False,
    )
    assert r_off["max_err"] < 1e-13
    assert r_off["transfer_pred"]["platform_shift_delta"] == 0.0


def test_conservation_gate_blocks_leakage_trap_markers():
    """Verify Stage-1 gene-level conservation gate blocks trap markers while keeping true within-state DE."""
    from openkit_sc import apply_openkit_conservation_gate, combine_acat_omnibus

    # 30 genes: 0..9 true within-state DE, 10..19 omitted-lineage shift traps, 20..29 S_insuff single-arm traps
    est_within = np.concatenate([np.full(10, 0.80), np.full(10, 0.08), np.full(10, 0.05)])
    est_shift = np.concatenate([np.full(10, 0.05), np.full(10, 0.75), np.full(10, 0.05)])
    est_unident = np.concatenate([np.full(10, 0.00), np.full(10, 0.00), np.full(10, 0.70)])
    # Suppose Stage-2 per-state edgeR fires p=1e-6 on BOTH true DE and leaked trap markers!
    p_mat = np.vstack([np.full(30, 1e-6), np.full(30, 0.40)])
    p_acat = combine_acat_omnibus(p_mat, weights=np.array([0.5, 0.5]))
    assert np.all(p_acat < 1e-5)

    res = apply_openkit_conservation_gate(
        {"est_within": est_within, "est_shift": est_shift, "est_unident": est_unident},
        p_acat,
    )
    assert res["n_called_stage2"] == 30
    assert res["n_called_gated"] == 10
    assert res["n_gate_blocked"] == 20
    assert np.all(res["called_gated"][:10])
    assert not np.any(res["called_gated"][10:])


def test_acat_omnibus_and_gated_null_control():
    """Verify ACAT omnibus stays calibrated under correlated null states and gating never inflates null calls."""
    from openkit_sc import apply_openkit_conservation_gate, combine_acat_omnibus
    from scipy.stats import norm

    rng = np.random.default_rng(123)
    # 2,000 null genes with strong shared donor correlation across 6 cell states!
    G, K = 2000, 6
    shared_z = rng.normal(0.0, 1.0, size=(1, G))
    state_z = np.sqrt(0.7) * shared_z + np.sqrt(0.3) * rng.normal(0.0, 1.0, size=(K, G))
    p_mat = 2.0 * norm.sf(np.abs(state_z))
    p_acat = combine_acat_omnibus(p_mat)
    assert float((p_acat < 0.05).mean()) < 0.075, f"Correlated ACAT null FPR inflated: {(p_acat < 0.05).mean()}"

    stage1_mock = {
        "est_within": rng.normal(0, 0.1, G),
        "est_shift": rng.normal(0, 0.1, G),
        "est_unident": np.zeros(G),
    }
    g_res = apply_openkit_conservation_gate(stage1_mock, p_acat, fdr_alpha=0.05)
    assert g_res["n_called_gated"] <= g_res["n_called_stage2"]
    assert g_res["n_called_gated"] <= 2


if __name__ == "__main__":
    test_theorem1_and_theorem2_exact_conservation()
    test_global_null_calibration_and_iut_validity()
    test_platform_invariant_ood_gate_resists_affine_shift()
    test_tie_safe_abstain_all_adversarial()
    test_anndata_native_api_end_to_end()
    test_min_group_prop_sinsuff_trigger_and_conservation()
    test_donor_wls_exact_theorem2_conservation()
    test_enable_ood_false_and_min_group_prop_anndata()
    test_enable_anchor_recenter_toggle_anndata()
    test_conservation_gate_blocks_leakage_trap_markers()
    test_acat_omnibus_and_gated_null_control()
    print("[ALL 11/11 OPENKIT_SC v2.3.0 UNIT TESTS PASSED 100%]")
