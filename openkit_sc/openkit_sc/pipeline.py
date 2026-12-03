#!/usr/bin/env python3
"""
openkit_sc/pipeline.py
================================================================================
High-Level OpenKit Pipeline & AnnData-Native User API:
  - Strictly group-blind donor-only Harmony multi-cluster OOD discovery
  - Unified Proposition 1–2 Covariate-Adjusted Empirical Bayes IUT Engine
  - Clean `openkit_decompose_anndata(...)` entry point for Scanpy/AnnData workflows.
================================================================================
"""

from __future__ import annotations

import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
import harmonypy as hm

from .transfer import OpenKitTransferModel, labels_to_onehot, normalize_log1p_cp10k
from .inference import covariate_adjusted_3way_eb, exact_3way_kitagawa_from_weights

warnings.filterwarnings("ignore")


def discover_ood_clusters_group_blind(
    X_log,
    y_anchor: np.ndarray,
    is_ood: np.ndarray,
    K_ref: int,
    donors: np.ndarray,
    pair_ids: np.ndarray | None = None,
    n_ood_clusters: int = 4,
    min_ood_cells: int = 100,
    min_cells_per_cluster: int = 200,
    seed: int = 42,
) -> tuple[np.ndarray, int]:
    """
    Strictly group-blind (donor-only Harmony, ZERO condition/disease labels)
    multi-cluster discovery on OOD cells (ZERO cell deletion!).
    """
    y_open = np.asarray(y_anchor, dtype=np.int32).copy()
    is_ood = np.asarray(is_ood, dtype=bool)
    n_ood = int(is_ood.sum())
    if n_ood < min_ood_cells:
        return y_open, int(K_ref)

    X_ood = X_log[is_ood]
    mean = np.asarray(X_ood.mean(axis=0)).ravel()
    sq = np.asarray(X_ood.power(2).mean(axis=0)).ravel() if sp.issparse(X_ood) else np.mean(X_ood ** 2, axis=0)
    disp = np.maximum(sq - mean ** 2, 0.0) / (mean + 0.05)
    n_hvg = min(800, X_ood.shape[1])
    hvgs = np.argsort(-disp)[:n_hvg]
    Xo = X_ood[:, hvgs].toarray().astype(np.float32) if sp.issparse(X_ood) else X_ood[:, hvgs].astype(np.float32)
    Xo = (Xo - Xo.mean(axis=0, keepdims=True)) / (Xo.std(axis=0, keepdims=True) + 1e-6)
    n_pc = min(15, Xo.shape[0] - 1, Xo.shape[1] - 1)
    Zo = TruncatedSVD(n_components=n_pc, random_state=seed).fit_transform(Xo)

    harm_key = pair_ids[is_ood].astype(str) if pair_ids is not None else donors[is_ood].astype(str)
    if len(np.unique(harm_key)) >= 2:
        meta = pd.DataFrame({"donor": harm_key})
        ho = hm.run_harmony(Zo, meta, ["donor"], max_iter_harmony=8, random_state=seed, verbose=False)
        Zo_use = ho.Z_corr.T if ho.Z_corr.shape[0] == n_pc else ho.Z_corr
    else:
        Zo_use = Zo

    nc = min(int(n_ood_clusters), max(1, n_ood // int(min_cells_per_cluster)))
    if nc == 1:
        ood_c = np.zeros(n_ood, dtype=np.int32)
    else:
        ood_c = MiniBatchKMeans(n_clusters=nc, random_state=seed, n_init=5, batch_size=2048).fit_predict(Zo_use)

    y_open[is_ood] = int(K_ref) + ood_c
    return y_open, int(K_ref) + nc


def pack_3way_eb_method(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    W: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    pair_ids: np.ndarray | None = None,
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    min_group_prop: float = 0.0,
    donor_weights: np.ndarray | None = None,
) -> dict:
    """
    Applies the EXACT SAME OpenKit Theorem 2 Covariate-Adjusted Exact 3-Way
    Empirical Bayes + Berger IUT engine to ANY cell-state weight matrix W!
    Ensures 100% apple-to-apple comparison across all external transfer baselines.
    """
    return covariate_adjusted_3way_eb(
        X_cp10k,
        donors,
        is_case,
        W,
        donor_covariates=donor_covariates,
        pair_ids=pair_ids,
        min_cells_per_group=min_cells_per_group,
        min_donors_per_group=min_donors_per_group,
        min_group_prop=min_group_prop,
        donor_weights=donor_weights,
    )


def run_openkit_v2(
    X_cp10k,
    X_log,
    donors: np.ndarray,
    is_case: np.ndarray,
    pred_dict: dict,
    donor_covariates: pd.DataFrame | None = None,
    pair_ids: np.ndarray | None = None,
    n_ood_clusters: int = 4,
    min_cells_per_group: float = 10.0,
    min_donors_per_group: int = 2,
    seed: int = 42,
    enable_ood: bool = True,
    min_group_prop: float = 0.0,
    donor_weights: np.ndarray | None = None,
) -> dict:
    """
    Runs the complete streamlined OpenKit engine:
      1. Platform-invariant anchor-recentered spherical OOD + ensemble confidence flagging
         (set `enable_ood=False` on high-coverage >92% references for closed-world routing)
      2. Strictly group-blind donor-only Harmony multi-cluster OOD discovery (zero cell deletion)
      3. Theorem 2 Covariate-Adjusted Exact 3-Way Decomposition + Smyth Empirical Bayes
         moderated-t & Berger Two-Sided IUT Mechanism Dominance Inference (p-values & FDR),
         with optional proportion-adaptive `min_group_prop` and donor WLS weights.
    """
    p_ens = pred_dict["p_ens"]
    K_ref = p_ens.shape[1]
    y_anchor = np.argmax(p_ens, axis=1).astype(np.int32)
    if enable_ood:
        is_ood = np.asarray(pred_dict["is_ood"], dtype=bool)
        y_open, K_open = discover_ood_clusters_group_blind(
            X_log, y_anchor, is_ood, K_ref, donors,
            pair_ids=pair_ids, n_ood_clusters=n_ood_clusters, seed=seed,
        )
    else:
        is_ood = np.zeros(len(y_anchor), dtype=bool)
        y_open, K_open = y_anchor.copy(), int(K_ref)

    W_open = labels_to_onehot(y_open, K_open)
    res = pack_3way_eb_method(
        X_cp10k, donors, is_case, W_open,
        donor_covariates=donor_covariates,
        pair_ids=pair_ids,
        min_cells_per_group=min_cells_per_group,
        min_donors_per_group=min_donors_per_group,
        min_group_prop=min_group_prop,
        donor_weights=donor_weights,
    )
    res["y_open"] = y_open
    res["K_open"] = K_open
    res["K_ref"] = K_ref
    res["is_ood"] = is_ood
    res["enable_ood"] = bool(enable_ood)
    res["min_group_prop"] = float(min_group_prop)
    res["frac_ood"] = float(is_ood.mean())
    res["frac_ood_dist"] = float(pred_dict.get("frac_ood_dist", 0.0)) if enable_ood else 0.0
    res["frac_ood_conf"] = float(pred_dict.get("frac_ood_conf", 0.0)) if enable_ood else 0.0
    res["platform_shift_delta"] = float(pred_dict.get("platform_shift_delta", 0.0))
    return res


def openkit_decompose_anndata(
    adata_query,
    adata_ref,
    ref_label_key: str,
    ref_donor_key: str,
    query_donor_key: str,
    condition_key: str,
    case_value: str,
    covariate_keys: list[str] | None = None,
    pair_key: str | None = None,
    n_hvgs: int = 1200,
    n_ood_clusters: int = 4,
    fdr_alpha: float = 0.05,
    inplace_obs: bool = True,
    seed: int = 42,
    enable_ood: bool = True,
    enable_anchor_recenter: bool = True,
    min_group_prop: float = 0.0,
    donor_weights: np.ndarray | None = None,
) -> dict:
    """
    AnnData/Scanpy-native end-to-end entry point for OpenKit (openkit-sc).
    Accepts raw-count AnnData objects for reference and query cohorts, aligns shared genes,
    normalizes with full-library-size CP10K, runs open-set spherical transfer +
    covariate-adjusted three-way Empirical Bayes inference, and returns a tidy gene table.
    """
    ref_genes = adata_ref.var_names.astype(str)
    q_genes = adata_query.var_names.astype(str)
    shared_genes = ref_genes.intersection(q_genes)
    if len(shared_genes) < 200:
        raise ValueError(f"Only {len(shared_genes)} shared genes between reference and query AnnData.")

    ad_r = adata_ref[:, shared_genes]
    ad_q = adata_query[:, shared_genes]

    # Use full-library-size CP10K denominator on the original query counts when raw counts are present!
    q_lib = np.asarray(adata_query.X.sum(axis=1)).ravel().astype(np.float64)
    r_lib = np.asarray(adata_ref.X.sum(axis=1)).ravel().astype(np.float64)

    _, Xr_log = normalize_log1p_cp10k(ad_r.X.tocsr() if sp.issparse(ad_r.X) else np.asarray(ad_r.X), lib_sizes=r_lib)
    Xq_cp, Xq_log = normalize_log1p_cp10k(ad_q.X.tocsr() if sp.issparse(ad_q.X) else np.asarray(ad_q.X), lib_sizes=q_lib)

    state_names = sorted(adata_ref.obs[ref_label_key].astype(str).unique().tolist())
    s2i = {s: i for i, s in enumerate(state_names)}
    y_ref = np.array([s2i[s] for s in adata_ref.obs[ref_label_key].astype(str)], dtype=np.int32)
    ref_donors = adata_ref.obs[ref_donor_key].astype(str).to_numpy()

    model = OpenKitTransferModel(n_hvgs=min(n_hvgs, len(shared_genes)), seed=seed)
    model.fit(Xr_log, y_ref, ref_donors, state_names)
    pred = model.predict_query(Xq_log, enable_anchor_recenter=enable_anchor_recenter)

    q_donors = adata_query.obs[query_donor_key].astype(str).to_numpy()
    is_case = (adata_query.obs[condition_key].astype(str) == str(case_value)).to_numpy()
    pair_ids = adata_query.obs[pair_key].astype(str).to_numpy() if pair_key is not None else None

    donor_cov = None
    if covariate_keys:
        donor_cov = (
            adata_query.obs[[query_donor_key] + list(covariate_keys)]
            .drop_duplicates(subset=[query_donor_key])
            .set_index(query_donor_key)
        )
        donor_cov.index = donor_cov.index.astype(str)

    res = run_openkit_v2(
        Xq_cp, Xq_log, q_donors, is_case, pred,
        donor_covariates=donor_cov,
        pair_ids=pair_ids,
        n_ood_clusters=n_ood_clusters,
        seed=seed,
        enable_ood=enable_ood,
        min_group_prop=min_group_prop,
        donor_weights=donor_weights,
    )

    open_names = list(state_names) + [f"OOD_{i+1}" for i in range(res["K_open"] - res["K_ref"])]
    if inplace_obs:
        adata_query.obs["openkit_state"] = pd.Categorical([open_names[i] for i in res["y_open"]])
        adata_query.obs["openkit_is_ood"] = res["is_ood"]
        adata_query.obs["openkit_max_prob"] = pred["max_p"]
        adata_query.obs["openkit_d_cos"] = pred["d_cos"]

    # Build clean publication-ready per-gene DataFrame
    call = np.full(len(shared_genes), "Abstain", dtype=object)
    call[res["fdr_dom_shift"] <= fdr_alpha] = "Composition_Shift"
    call[res["fdr_dom_within"] <= fdr_alpha] = "Within_State_DE"
    call[(res["fdr_unident"] <= fdr_alpha) & (res["unident_frac"] >= 0.5)] = "Unidentifiable_SingleGroup"

    gene_df = pd.DataFrame({
        "gene": shared_genes.to_numpy(),
        "beta_total": res["est_total"],
        "beta_shift": res["est_shift"],
        "beta_within": res["est_within"],
        "beta_unident": res["est_unident"],
        "unident_frac": res["unident_frac"],
        "t_total": res["t_total"],
        "p_total": res["p_total"],
        "fdr_total": res["fdr_total"],
        "t_shift": res["t_shift"],
        "p_shift": res["p_shift"],
        "fdr_shift": res["fdr_shift"],
        "t_within": res["t_within"],
        "p_within": res["p_within"],
        "fdr_within": res["fdr_within"],
        "t_dom_shift": res["score_dom_shift"],
        "p_dom_shift": res["p_dom_shift"],
        "fdr_dom_shift": res["fdr_dom_shift"],
        "t_dom_within": res["score_dom_within"],
        "p_dom_within": res["p_dom_within"],
        "fdr_dom_within": res["fdr_dom_within"],
        "mechanism_call": call,
    })
    res["gene_table"] = gene_df
    res["state_names"] = open_names
    res["transfer_pred"] = pred
    return res
