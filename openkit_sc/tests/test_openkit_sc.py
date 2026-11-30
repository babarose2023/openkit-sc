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
        assert ev["N_Called"] == 0 and ev["Abstain_All"] is True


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


if __name__ == "__main__":
    test_theorem1_and_theorem2_exact_conservation()
    test_global_null_calibration_and_iut_validity()
    test_platform_invariant_ood_gate_resists_affine_shift()
    test_tie_safe_abstain_all_adversarial()
    test_anndata_native_api_end_to_end()
    print("[ALL OPENKIT_SC v2.0 UNIT TESTS PASSED 100%]")
