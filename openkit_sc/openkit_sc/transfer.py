#!/usr/bin/env python3
"""
openkit_sc/transfer.py
================================================================================
OpenKit v2.0 Platform-Invariant Multi-Geometry Reference Transfer &
Anchor-Recentered Spherical Cosine OOD Gate.

Fixes the cross-platform PCA distance-gate over-triggering diagnosed in OpenKit v1:
  - v1.0 standardized query HVGs using reference mean/SD and computed Euclidean PCA
    distance (`d_q > d_q98`), triggering falsely on 73.5% of Wilk Seq-Well cells.
  - v2.0 uses:
      1. Predominantly shift-invariant 5-geometry LODO temperature-calibrated
         ensemble (`cosine_uncentered`, `cosine_zscored`, `logreg_selfz_pca`,
         `mlp_selfz_pca`, `logreg_pca` — 4/5 invariant to per-gene affine platform shifts).
      2. Spherical (L2-normalized) self-standardized PCA cosine distance to nearest
         reference class centroid, combined with strictly GROUP-BLIND anchor-core
         recentering (`m_A + s_ref * max(MAD_A, MAD_ref)`) that absorbs global
         cross-platform capture/dropout shifts while preserving high sensitivity
         to genuinely omitted/novel lineages.
      3. Zero cell deletion and zero disease-label leakage.
================================================================================
"""

from __future__ import annotations

import warnings
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize_scalar
from scipy.special import softmax, logsumexp
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier

warnings.filterwarnings("ignore")

EPS_CP10K = 0.1
MAD_SCALE = 1.4826


def labels_to_onehot(labels: np.ndarray, K: int) -> np.ndarray:
    labels = np.asarray(labels, dtype=np.int64)
    W = np.zeros((len(labels), int(K)), dtype=np.float32)
    W[np.arange(len(labels)), labels] = 1.0
    return W


def select_hvgs_sparse(X_log, n_top: int = 1200) -> np.ndarray:
    if sp.issparse(X_log):
        mean = np.asarray(X_log.mean(axis=0)).ravel()
        sq_mean = np.asarray(X_log.power(2).mean(axis=0)).ravel()
        var = np.maximum(sq_mean - mean ** 2, 0.0)
    else:
        mean = X_log.mean(axis=0)
        var = X_log.var(axis=0)
    disp = var / (mean + 0.05)
    n_top = min(int(n_top), X_log.shape[1])
    return np.sort(np.argsort(-disp)[:n_top])


def normalize_log1p_cp10k(X_counts, lib_sizes: np.ndarray | None = None):
    """Linear CP10K and log1p(CP10K); supports optional full-library-size denominator."""
    if lib_sizes is None:
        if sp.issparse(X_counts):
            sums = np.asarray(X_counts.sum(axis=1)).ravel().astype(np.float64)
        else:
            sums = X_counts.sum(axis=1).astype(np.float64)
    else:
        sums = np.asarray(lib_sizes, dtype=np.float64).ravel()

    inv = (1e4 / np.maximum(sums, 1.0)).astype(np.float32)
    if sp.issparse(X_counts):
        X_cp10k = (sp.diags(inv) @ X_counts).tocsr()
        X_log = X_cp10k.copy()
        X_log.data = np.log1p(X_log.data)
    else:
        X_cp10k = (X_counts * inv[:, None]).astype(np.float32)
        X_log = np.log1p(X_cp10k)
    return X_cp10k, X_log


def _dense_hvg(X_log, hvg_idx: np.ndarray) -> np.ndarray:
    sub = X_log[:, hvg_idx]
    return sub.toarray().astype(np.float32) if sp.issparse(sub) else np.asarray(sub, dtype=np.float32)


def _zscore_cols(X: np.ndarray, mu=None, sd=None):
    if mu is None:
        mu = X.mean(axis=0, keepdims=True)
    if sd is None:
        sd = X.std(axis=0, keepdims=True) + 1e-6
    return np.clip((X - mu) / sd, -8.0, 8.0), mu, sd


def _row_l2_normalize(X: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    return X / np.maximum(norms, 1e-8)


def _fit_temperature_nll(logits: np.ndarray, y_true: np.ndarray, present_classes: np.ndarray) -> float:
    logits64 = logits.astype(np.float64)
    mask = np.ones(logits.shape[1], dtype=bool)
    mask[present_classes] = False
    if mask.any():
        logits64 = logits64.copy()
        logits64[:, mask] = -1e4
    rows = np.arange(len(y_true))

    def nll(log_t):
        t = np.exp(log_t)
        scaled = logits64 * t
        lse = logsumexp(scaled, axis=1)
        return float(np.mean(lse - scaled[rows, y_true]))

    res = minimize_scalar(nll, bounds=(-2.0, 5.0), method="bounded")
    return float(np.exp(res.x))


def _fit_single_fold_models_v2(X_tr: np.ndarray, y_tr: np.ndarray, K: int, seed: int = 42):
    present = np.unique(y_tr)
    # C1: Uncentered unit-norm class centroids (scale-invariant)
    Xn1 = _row_l2_normalize(X_tr)
    C1 = np.zeros((K, X_tr.shape[1]), dtype=np.float32)
    for k in present:
        v = Xn1[y_tr == k].mean(axis=0)
        C1[k] = v / (np.linalg.norm(v) + 1e-8)

    # C2: Self-standardized unit-norm class centroids (affine-shift invariant)
    X_z, mu_ref, sd_ref = _zscore_cols(X_tr)
    Xn2 = _row_l2_normalize(X_z)
    C2 = np.zeros((K, X_tr.shape[1]), dtype=np.float32)
    for k in present:
        v = Xn2[y_tr == k].mean(axis=0)
        C2[k] = v / (np.linalg.norm(v) + 1e-8)

    n_pcs = min(40, X_tr.shape[1] - 1, X_tr.shape[0] - 1)
    svd = TruncatedSVD(n_components=n_pcs, random_state=seed)
    Z_tr = svd.fit_transform(X_z)
    z_mu = Z_tr.mean(axis=0, keepdims=True)
    z_sd = Z_tr.std(axis=0, keepdims=True) + 1e-6
    Z_tr_s = (Z_tr - z_mu) / z_sd

    # Spherical unit-norm PCA centroids for platform-invariant cosine OOD scoring
    Z_tr_unit = _row_l2_normalize(Z_tr_s)
    C_pca_unit = np.zeros((K, Z_tr_s.shape[1]), dtype=np.float32)
    for k in present:
        v = Z_tr_unit[y_tr == k].mean(axis=0)
        C_pca_unit[k] = v / (np.linalg.norm(v) + 1e-8)

    rng = np.random.default_rng(seed)
    if len(y_tr) > 15000:
        keep = []
        per_k = max(500, 15000 // len(present))
        for k in present:
            idx_k = np.where(y_tr == k)[0]
            if len(idx_k) > per_k:
                idx_k = rng.choice(idx_k, size=per_k, replace=False)
            keep.append(idx_k)
        sub_idx = np.sort(np.concatenate(keep))
    else:
        sub_idx = np.arange(len(y_tr))

    # Fit classifiers on L2-normalized PCA (spherical) AND standardized PCA
    clf_lr_ref = LogisticRegression(C=0.5, max_iter=300, random_state=seed).fit(Z_tr_s[sub_idx], y_tr[sub_idx])
    clf_lr_sph = LogisticRegression(C=2.0, max_iter=300, random_state=seed).fit(Z_tr_unit[sub_idx], y_tr[sub_idx])
    clf_mlp_sph = MLPClassifier(
        hidden_layer_sizes=(64, 32), alpha=1e-2, max_iter=80, early_stopping=True, random_state=seed
    ).fit(Z_tr_unit[sub_idx], y_tr[sub_idx])

    return {
        "C1": C1,
        "C2": C2,
        "C_pca_unit": C_pca_unit,
        "mu_ref": mu_ref,
        "sd_ref": sd_ref,
        "svd": svd,
        "z_mu": z_mu,
        "z_sd": z_sd,
        "clf_lr_ref": clf_lr_ref,
        "clf_lr_sph": clf_lr_sph,
        "clf_mlp_sph": clf_mlp_sph,
        "K": K,
        "present": present,
    }


def _predict_single_fold_v2(models: dict, X_q: np.ndarray):
    """
    Returns raw unscaled logits across 5 diverse geometries (4/5 invariant to
    per-gene affine cross-platform shift) PLUS platform-invariant spherical cosine
    distance `d_cos_sph` to the nearest reference class centroid!
    """
    K = models["K"]
    present = models["present"]
    absent = np.ones(K, dtype=bool)
    absent[present] = False

    # G1: Uncentered cosine similarity (scale-invariant)
    Xn1 = _row_l2_normalize(X_q)
    z1 = (Xn1 @ models["C1"].T).astype(np.float32)

    # G2: Query self-z-scored cosine similarity (affine-shift invariant)
    Xq_self_z, _, _ = _zscore_cols(X_q)
    Xn2 = _row_l2_normalize(Xq_self_z)
    z2 = (Xn2 @ models["C2"].T).astype(np.float32)

    # Self-z-scored PCA -> spherical unit norm (affine & depth invariant!)
    Zq_self_raw = models["svd"].transform(Xq_self_z)
    Zq_self_s = (Zq_self_raw - Zq_self_raw.mean(axis=0, keepdims=True)) / (Zq_self_raw.std(axis=0, keepdims=True) + 1e-6)
    Zq_self_unit = _row_l2_normalize(Zq_self_s)

    # Reference-standardized PCA (retains sensitivity to absolute expression shifts on same platform)
    Xq_ref_z, _, _ = _zscore_cols(X_q, models["mu_ref"], models["sd_ref"])
    Zq_ref_s = (models["svd"].transform(Xq_ref_z) - models["z_mu"]) / models["z_sd"]

    def _expand_logp(clf, Z):
        pr = np.clip(clf.predict_proba(Z), 1e-7, 1.0)
        out = np.full((len(Z), K), -16.0, dtype=np.float32)
        for ci, cls in enumerate(clf.classes_):
            out[:, int(cls)] = np.log(pr[:, ci])
        return out

    # G3: Self-z spherical PCA Logistic Regression (shift-invariant)
    z3 = _expand_logp(models["clf_lr_sph"], Zq_self_unit)
    # G4: Self-z spherical PCA MLP (nonlinear & shift-invariant)
    z4 = _expand_logp(models["clf_mlp_sph"], Zq_self_unit)
    # G5: Reference-standardized PCA Logistic Regression (same-platform anchor)
    z5 = _expand_logp(models["clf_lr_ref"], Zq_ref_s)

    if absent.any():
        for z in (z1, z2, z3, z4, z5):
            z[:, absent] = -1e4

    # Platform-invariant spherical cosine distance in self-z PCA space AND HVG space
    sim_pca = Zq_self_unit @ models["C_pca_unit"][present].T
    sim_hvg = Xn2 @ models["C2"][present].T
    d_cos_sph = (0.5 * (1.0 - np.max(sim_pca, axis=1)) + 0.5 * (1.0 - np.max(sim_hvg, axis=1))).astype(np.float32)

    logits = {
        "cosine_uncentered": z1,
        "cosine_zscored": z2,
        "logreg_selfz_sph": z3,
        "mlp_selfz_sph": z4,
        "logreg_ref_pca": z5,
    }
    return logits, d_cos_sph


class OpenKitTransferModel:
    """
    OpenKit v2.0 Reference-Trained Platform-Invariant Multi-Geometry Transfer &
    Anchor-Recentered Spherical OOD Model (strictly group-blind, zero query-label leakage).
    """

    def __init__(
        self,
        n_hvgs: int = 1200,
        ood_conf_thresh: float = 0.55,
        anchor_conf_thresh: float = 0.70,
        ood_dist_quantile: float = 0.98,
        min_anchor_cells: int = 200,
        seed: int = 42,
    ):
        self.n_hvgs = int(n_hvgs)
        self.ood_conf_thresh = float(ood_conf_thresh)
        self.anchor_conf_thresh = float(anchor_conf_thresh)
        self.ood_dist_quantile = float(ood_dist_quantile)
        self.min_anchor_cells = int(min_anchor_cells)
        self.seed = int(seed)

    def fit(self, X_ref_log, y_ref: np.ndarray, ref_donors: np.ndarray, state_names: list[str]):
        self.state_names = list(state_names)
        self.K = len(self.state_names)
        self.present_classes = np.unique(y_ref)
        self.hvg_idx = select_hvgs_sparse(X_ref_log, self.n_hvgs)
        X_ref = _dense_hvg(X_ref_log, self.hvg_idx)

        self.full_models = _fit_single_fold_models_v2(X_ref, y_ref, self.K, seed=self.seed)

        # Out-of-Donor (LODO) calibration for temperature scaling AND spherical OOD tail statistics!
        uniq_d = np.unique(ref_donors)
        n_folds = min(len(uniq_d), 4)
        donor_to_fold = {d: i % n_folds for i, d in enumerate(uniq_d)}
        fold_ids = np.array([donor_to_fold[d] for d in ref_donors])

        self.geom_names = [
            "cosine_uncentered",
            "cosine_zscored",
            "logreg_selfz_sph",
            "mlp_selfz_sph",
            "logreg_ref_pca",
        ]
        oof_logits = {g: np.zeros((len(y_ref), self.K), dtype=np.float32) for g in self.geom_names}
        oof_d_cos = np.zeros(len(y_ref), dtype=np.float32)

        if n_folds >= 2:
            for f in range(n_folds):
                tr, va = (fold_ids != f), (fold_ids == f)
                m_f = _fit_single_fold_models_v2(X_ref[tr], y_ref[tr], self.K, seed=self.seed + f)
                lg_f, dc_f = _predict_single_fold_v2(m_f, X_ref[va])
                for g in self.geom_names:
                    oof_logits[g][va] = lg_f[g]
                oof_d_cos[va] = dc_f
        else:
            rng = np.random.default_rng(self.seed)
            perm = rng.permutation(len(y_ref)) % 3
            for f in range(3):
                tr, va = (perm != f), (perm == f)
                m_f = _fit_single_fold_models_v2(X_ref[tr], y_ref[tr], self.K, seed=self.seed + f)
                lg_f, dc_f = _predict_single_fold_v2(m_f, X_ref[va])
                for g in self.geom_names:
                    oof_logits[g][va] = lg_f[g]
                oof_d_cos[va] = dc_f

        # Exact NLL temperature calibration per geometry strictly on LODO folds
        self.temps = {}
        oof_probs = {}
        for g in self.geom_names:
            t_g = _fit_temperature_nll(oof_logits[g], y_ref, self.present_classes)
            self.temps[g] = t_g
            oof_probs[g] = softmax(oof_logits[g] * t_g, axis=1).astype(np.float32)

        # Reference spherical cosine OOD tail statistics strictly from LODO unseen donors
        self.ref_d_cos_median = float(np.median(oof_d_cos))
        self.ref_d_cos_mad = float(max(MAD_SCALE * np.median(np.abs(oof_d_cos - self.ref_d_cos_median)), 1e-3))
        self.ref_d_cos_q = float(np.quantile(oof_d_cos, self.ood_dist_quantile))
        self.ref_tail_z = float(max((self.ref_d_cos_q - self.ref_d_cos_median) / self.ref_d_cos_mad, 2.0))
        return self

    def predict_query(self, X_q_log, enable_anchor_recenter: bool = True) -> dict:
        X_q = _dense_hvg(X_q_log, self.hvg_idx)
        raw_logits, d_cos = _predict_single_fold_v2(self.full_models, X_q)
        geom_probs = {
            g: softmax(raw_logits[g] * self.temps[g], axis=1).astype(np.float32)
            for g in self.geom_names
        }

        # Group-blind cross-platform self-check:
        # Compare shift-invariant geometries (G1-G4) against reference-anchored G5.
        p_inv = sum(geom_probs[g] for g in self.geom_names[:4]) / 4.0
        p_ref = geom_probs["logreg_ref_pca"]
        agree_ref_vs_inv = float((np.argmax(p_inv, axis=1) == np.argmax(p_ref, axis=1)).mean())
        # Downweight reference-standardized PCA smoothly ONLY when strong global platform shift is detected
        # (measured strictly group-blind via agreement between self-z and ref-z geometries!).
        w_ref = float(np.clip((agree_ref_vs_inv - 0.55) / 0.30, 0.0, 1.0)) * 0.20
        p_ens = ((1.0 - w_ref) * p_inv + w_ref * p_ref).astype(np.float32)

        max_p = p_ens.max(axis=1)
        is_ood_conf = max_p < self.ood_conf_thresh

        # Anchor-recentered spherical cosine OOD gate (strictly group-blind, zero disease labels!)
        anchor_mask = max_p >= self.anchor_conf_thresh
        n_anchor = int(anchor_mask.sum())
        if enable_anchor_recenter and n_anchor >= self.min_anchor_cells:
            m_anc = float(np.median(d_cos[anchor_mask]))
            mad_anc = float(max(MAD_SCALE * np.median(np.abs(d_cos[anchor_mask] - m_anc)), self.ref_d_cos_mad))
            tau_cos_query = float(max(self.ref_d_cos_q, m_anc + self.ref_tail_z * mad_anc))
            shift_delta = float(m_anc - self.ref_d_cos_median)
        else:
            tau_cos_query = self.ref_d_cos_q
            shift_delta = 0.0

        is_ood_dist = d_cos > tau_cos_query
        is_ood = is_ood_dist | is_ood_conf

        return {
            "geom_probs": geom_probs,
            "p_ens": p_ens,
            "y_pred": np.argmax(p_ens, axis=1).astype(np.int32),
            "max_p": max_p,
            "d_cos": d_cos,
            "tau_cos_query": tau_cos_query,
            "is_ood_dist": is_ood_dist,
            "is_ood_conf": is_ood_conf,
            "is_ood": is_ood,
            "frac_ood_dist": float(is_ood_dist.mean()),
            "frac_ood_conf": float(is_ood_conf.mean()),
            "frac_ood": float(is_ood.mean()),
            "platform_shift_delta": shift_delta,
            "agree_ref_vs_inv": agree_ref_vs_inv,
            "w_ref_used": w_ref,
            "n_anchor_cells": n_anchor,
        }
