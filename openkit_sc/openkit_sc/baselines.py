#!/usr/bin/env python3
"""
openkit_sc/baselines.py
================================================================================
Community-Standard Single-Cell Ecosystem Comparators (All Strictly Group-Blind):
  1. Scanpy Ingest (`sc.tl.ingest`)
  2. Harmony-Transfer (joint Harmony + kNN)
  3. Official SingleR (`singler` 0.5.0 / BiocPy `libsinglepp`, classic pairwise
     marker selection + C++ iterative fine-tuning on donor-state reference profiles)
  4. Official CellTypist (`celltypist` 1.7.1, `celltypist.train(..., use_SGD=True)`
     + `celltypist.annotate(..., majority_voting=True)` with Leiden over-clustering)
  5. Whole-Cohort Pseudobulk EB DE (unstratified donor-level pseudobulk DE)
  6. Soft-kMeans-Nbhd DE (reference-free donor-harmonized 24-centroid soft Gaussian
     neighborhood approximation plugged into Proposition 2 three-way EB; NOT official
     Bioconductor `miloDE`)
  7. GPU scANVI (`scvi.model.SCANVI` variational autoencoder + latent OOD)
  8. GPU scPoli (`scarches.models.scpoli.scPoli` prototype query surgery)
================================================================================
"""

from __future__ import annotations

import os
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata
import anndata as ad
import scanpy as sc
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors
import harmonypy as hm

from .transfer import labels_to_onehot, select_hvgs_sparse
from .inference import smyth_empirical_bayes_ols, build_donor_design_matrix

warnings.filterwarnings("ignore")


class CommunityTransferSuite:
    """Fits Scanpy Ingest, Harmony-Transfer, SingleR-Spearman, and CellTypist-L2 on the exact same reference."""

    def __init__(self, n_hvgs: int = 1200, n_pcs: int = 30, n_neighbors: int = 15, seed: int = 42):
        self.n_hvgs = int(n_hvgs)
        self.n_pcs = int(n_pcs)
        self.n_neighbors = int(n_neighbors)
        self.seed = int(seed)

    def fit(self, X_ref_log, y_ref: np.ndarray, ref_donors: np.ndarray, K: int):
        self.K = int(K)
        self.present = np.unique(y_ref)
        self.hvg_idx = select_hvgs_sparse(X_ref_log, self.n_hvgs)

        rng = np.random.default_rng(self.seed)
        if len(y_ref) > 16000:
            per_k = max(500, 16000 // len(self.present))
            keep = []
            for k in self.present:
                ik = np.where(y_ref == k)[0]
                if len(ik) > per_k:
                    ik = rng.choice(ik, size=per_k, replace=False)
                keep.append(ik)
            sub = np.sort(np.concatenate(keep))
        else:
            sub = np.arange(len(y_ref))

        Xr = X_ref_log[sub][:, self.hvg_idx]
        Xr_dense = Xr.toarray().astype(np.float32) if sp.issparse(Xr) else np.asarray(Xr, dtype=np.float32)
        self.Xr_dense = Xr_dense
        self.yr = y_ref[sub].astype(np.int32)
        self.dr = ref_donors[sub].astype(str)

        # 1. Scanpy ingest reference
        ad_ref = ad.AnnData(X=Xr_dense.copy())
        ad_ref.obs["state"] = pd.Categorical(self.yr.astype(str))
        ad_ref.var_names = [f"g{i}" for i in range(Xr_dense.shape[1])]
        sc.pp.pca(ad_ref, n_comps=min(self.n_pcs, Xr_dense.shape[1] - 1, Xr_dense.shape[0] - 1), random_state=self.seed)
        sc.pp.neighbors(ad_ref, n_neighbors=self.n_neighbors, random_state=self.seed)
        self.ad_ref = ad_ref

        # 2. SingleR-style Spearman rank-correlation class centroids
        self.C_spearman = np.zeros((self.K, Xr_dense.shape[1]), dtype=np.float32)
        for k in self.present:
            med = np.median(Xr_dense[self.yr == k], axis=0)
            rk = rankdata(med).astype(np.float32)
            rk -= rk.mean()
            self.C_spearman[k] = rk / (np.linalg.norm(rk) + 1e-8)

        # 3. CellTypist-style L2-regularized multinomial logistic on scaled HVGs
        self.ct_mu = Xr_dense.mean(axis=0, keepdims=True)
        self.ct_sd = Xr_dense.std(axis=0, keepdims=True) + 1e-6
        Xr_ct = np.clip((Xr_dense - self.ct_mu) / self.ct_sd, -10.0, 10.0)
        self.clf_celltypist = LogisticRegression(
            C=1.0, max_iter=200, solver="lbfgs", random_state=self.seed
        ).fit(Xr_ct, self.yr)
        return self

    def _query_dense(self, X_q_log) -> np.ndarray:
        Xq = X_q_log[:, self.hvg_idx]
        return Xq.toarray().astype(np.float32) if sp.issparse(Xq) else np.asarray(Xq, dtype=np.float32)

    def predict_scanpy_ingest(self, X_q_log) -> np.ndarray:
        Xq_dense = self._query_dense(X_q_log)
        ad_q = ad.AnnData(X=Xq_dense)
        ad_q.var_names = list(self.ad_ref.var_names)
        sc.tl.ingest(ad_q, self.ad_ref, obs="state", embedding_method="pca")
        return ad_q.obs["state"].astype(int).to_numpy()

    def predict_harmony_transfer(self, X_q_log, q_donors: np.ndarray) -> np.ndarray:
        Xq_dense = self._query_dense(X_q_log)
        X_comb = np.vstack([self.Xr_dense, Xq_dense])
        mu = X_comb.mean(axis=0, keepdims=True)
        sd = X_comb.std(axis=0, keepdims=True) + 1e-6
        X_z = np.clip((X_comb - mu) / sd, -8.0, 8.0)

        n_pc = min(self.n_pcs, X_z.shape[1] - 1, X_z.shape[0] - 1)
        Z = TruncatedSVD(n_components=n_pc, random_state=self.seed).fit_transform(X_z)
        n_r = len(self.yr)
        meta = pd.DataFrame({
            "domain": np.concatenate([np.full(n_r, "ref"), np.full(len(q_donors), "query")]),
            "donor": np.concatenate([np.char.add("R_", self.dr), np.char.add("Q_", q_donors.astype(str))]),
        })
        ho = hm.run_harmony(Z, meta, ["domain", "donor"], max_iter_harmony=10, random_state=self.seed, verbose=False)
        Z_corr = ho.Z_corr.T if ho.Z_corr.shape[0] == n_pc else ho.Z_corr
        knn = KNeighborsClassifier(n_neighbors=self.n_neighbors, weights="distance", n_jobs=-1)
        knn.fit(Z_corr[:n_r], self.yr)
        return knn.predict(Z_corr[n_r:]).astype(np.int32)

    def predict_singler_official(self, X_q_log) -> np.ndarray:
        """
        Official BiocPy SingleR (`singler` / C++ `libsinglepp`): builds donor x state
        reference profiles (min 5 cells, falling back to full state mean if sparse),
        selects pairwise markers (`marker_method='classic'`), and executes iterative
        Spearman fine-tuning (`num_threads=1`).
        """
        import singler

        Xq_dense = self._query_dense(X_q_log)
        genes = [f"g{i}" for i in range(self.Xr_dense.shape[1])]
        ref_cols, ref_labs = [], []
        for k in self.present:
            added = 0
            for d in np.unique(self.dr):
                m = (self.yr == k) & (self.dr == d)
                if m.sum() >= 5:
                    ref_cols.append(self.Xr_dense[m].mean(axis=0))
                    ref_labs.append(str(int(k)))
                    added += 1
            if added == 0:
                ref_cols.append(self.Xr_dense[self.yr == k].mean(axis=0))
                ref_labs.append(str(int(k)))
        ref_mat = np.column_stack(ref_cols).astype(np.float32)
        sr_trained = singler.train_single(
            ref_mat,
            ref_labels=ref_labs,
            ref_features=genes,
            test_features=genes,
            marker_method="classic",
            num_threads=1,
        )
        sr_res = singler.classify_single(Xq_dense.T, sr_trained, num_threads=1)
        return np.array([int(x) for x in sr_res["best"]], dtype=np.int32)

    def predict_celltypist_official(self, X_q_log, majority_voting: bool = True) -> np.ndarray:
        """
        Official CellTypist (`celltypist.train(..., use_SGD=True)` +
        `celltypist.annotate(..., majority_voting=True)` with Leiden over-clustering).
        """
        import celltypist

        Xq_dense = self._query_dense(X_q_log)
        genes = [f"g{i}" for i in range(self.Xr_dense.shape[1])]
        if not hasattr(self, "_ct_official_model"):
            ad_r = ad.AnnData(X=self.Xr_dense.copy())
            ad_r.var_names = genes
            ad_r.obs["label"] = [str(int(x)) for x in self.yr]
            self._ct_official_model = celltypist.train(
                ad_r,
                labels="label",
                check_expression=False,
                use_SGD=True,
                n_jobs=1,
                max_iter=200,
                random_state=self.seed,
            )
        ad_q = ad.AnnData(X=Xq_dense.copy())
        ad_q.var_names = genes
        use_mv = bool(majority_voting and len(Xq_dense) >= 500)
        pred = celltypist.annotate(ad_q, model=self._ct_official_model, majority_voting=use_mv)
        col = "majority_voting" if use_mv else "predicted_labels"
        return pred.predicted_labels[col].astype(int).to_numpy(dtype=np.int32)

    def predict_singler_spearman(self, X_q_log) -> np.ndarray:
        """Lightweight single-pass median Spearman centroid proxy (NOT official SingleR)."""
        Xq_dense = self._query_dense(X_q_log)
        # Fast row-wise ranking in chunks
        N = Xq_dense.shape[0]
        scores = np.full((N, self.K), -1e9, dtype=np.float32)
        C_pres = self.C_spearman[self.present]
        bs = 4096
        for start in range(0, N, bs):
            chunk = Xq_dense[start : start + bs]
            rk = np.apply_along_axis(rankdata, 1, chunk).astype(np.float32)
            rk -= rk.mean(axis=1, keepdims=True)
            rk /= np.maximum(np.linalg.norm(rk, axis=1, keepdims=True), 1e-8)
            scores[start : start + bs, self.present] = rk @ C_pres.T
        return np.argmax(scores, axis=1).astype(np.int32)

    def predict_celltypist_l2(self, X_q_log, majority_voting: bool = True) -> np.ndarray:
        """Lightweight sklearn L2 LogReg + MiniBatchKMeans voting proxy (NOT official CellTypist)."""
        Xq_dense = self._query_dense(X_q_log)
        # Self-scale query HVGs as in CellTypist
        Xq_z = np.clip((Xq_dense - Xq_dense.mean(0, keepdims=True)) / (Xq_dense.std(0, keepdims=True) + 1e-6), -10.0, 10.0)
        y_raw = self.clf_celltypist.predict(Xq_z).astype(np.int32)
        if not majority_voting or len(y_raw) < 500:
            return y_raw
        n_pc = min(20, Xq_z.shape[1] - 1, Xq_z.shape[0] - 1)
        Zq = TruncatedSVD(n_components=n_pc, random_state=self.seed).fit_transform(Xq_z)
        n_over = min(40, max(10, len(y_raw) // 500))
        cl = MiniBatchKMeans(n_clusters=n_over, random_state=self.seed, n_init=3, batch_size=2048).fit_predict(Zq)
        y_mv = y_raw.copy()
        for c in range(n_over):
            m = cl == c
            if m.any():
                vals, cnts = np.unique(y_raw[m], return_counts=True)
                y_mv[m] = vals[np.argmax(cnts)]
        return y_mv


def run_pseudobulk_eb_de(
    X_cp10k,
    donors: np.ndarray,
    is_case: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    pair_ids: np.ndarray | None = None,
) -> dict:
    """
    Standard donor-level Pseudobulk Empirical Bayes DE baseline (`muscat`/`limma`-equivalent
    on all-cell donor pseudobulk without composition/within-state separation).
    Treats every DE gene naively as Within-State DE (composition shift = 0) so benchmarks
    directly quantify false within-state attribution under composition shifts!
    """
    uniq_donors = sorted(np.unique(donors).tolist(), key=lambda x: str(x))
    n_don = len(uniq_donors)
    G = X_cp10k.shape[1]
    e_mat = np.zeros((n_don, G), dtype=np.float64)
    d_case = np.zeros(n_don, dtype=bool)
    d_pair = np.empty(n_don, dtype=object) if pair_ids is not None else None
    d_map = {d: i for i, d in enumerate(uniq_donors)}
    d_idx = np.array([d_map[d] for d in donors], dtype=np.int64)
    for di in range(n_don):
        idx = np.where(d_idx == di)[0]
        d_case[di] = bool(is_case[idx[0]])
        if pair_ids is not None:
            d_pair[di] = str(pair_ids[idx[0]])
        Xd = X_cp10k[idx].astype(np.float64)
        e_mat[di] = np.asarray(Xd.mean(axis=0), dtype=np.float64).ravel() if sp.issparse(Xd) else Xd.mean(axis=0)

    s_pool = e_mat.mean(axis=0) + 0.1
    Y_pb = (e_mat - e_mat.mean(axis=0, keepdims=True)) / s_pool[None, :]
    X_des, _ = build_donor_design_matrix(uniq_donors, d_case, donor_covariates=donor_covariates, donor_pairs=d_pair)
    eb = smyth_empirical_bayes_ols(Y_pb, X_des, coef_idx=1, active_mask=(e_mat.mean(axis=0) > 0.05))
    return {
        "est_total": eb["beta"],
        "est_shift": np.zeros(G, dtype=np.float64),
        "est_within": eb["beta"],
        "est_unident": np.zeros(G, dtype=np.float64),
        "unident_frac": np.zeros(G, dtype=np.float64),
        "score_dom_shift": np.full(G, -10.0, dtype=np.float64),
        "score_dom_within": np.abs(eb["t_mod"]),
        "p_dom_within": eb["p_two"],
        "fdr_dom_within": eb["fdr"],
        "p_dom_shift": np.ones(G, dtype=np.float64),
        "fdr_dom_shift": np.ones(G, dtype=np.float64),
        "n_single_states": 0,
    }


def run_knn_neighborhood_de(
    X_cp10k,
    X_log,
    donors: np.ndarray,
    is_case: np.ndarray,
    donor_covariates: pd.DataFrame | None = None,
    n_neighborhoods: int = 24,
    k_neighbors: int = 80,
    seed: int = 42,
) -> dict:
    """
    Reference-free Soft-kMeans-Nbhd DE approximation (group-blind donor-harmonized
    24-centroid MiniBatchKMeans with soft overlapping Gaussian kernel weights over the
    top-3 nearest centroids, plugged into Proposition 2 three-way EB; NOT official
    Bioconductor `miloDE`).
    """
    from .inference import covariate_adjusted_3way_eb

    N = X_log.shape[0]
    hvg = select_hvgs_sparse(X_log, min(1000, X_log.shape[1]))
    sub = X_log[:, hvg]
    Xd = sub.toarray().astype(np.float32) if sp.issparse(sub) else np.asarray(sub, dtype=np.float32)
    Xd = np.clip((Xd - Xd.mean(0, keepdims=True)) / (Xd.std(0, keepdims=True) + 1e-6), -8.0, 8.0)
    n_pc = min(20, Xd.shape[1] - 1, N - 1)
    Z = TruncatedSVD(n_components=n_pc, random_state=seed).fit_transform(Xd)
    if len(np.unique(donors)) >= 2:
        ho = hm.run_harmony(Z, pd.DataFrame({"donor": donors.astype(str)}), ["donor"], max_iter_harmony=6, random_state=seed, verbose=False)
        Z = ho.Z_corr.T if ho.Z_corr.shape[0] == n_pc else ho.Z_corr

    n_nb = min(int(n_neighborhoods), max(4, N // 300))
    km = MiniBatchKMeans(n_clusters=n_nb, random_state=seed, n_init=3, batch_size=2048).fit(Z)
    centers = km.cluster_centers_
    # Soft overlapping Gaussian kernel weights over top-3 nearest neighborhood centers (zero cell deletion!)
    dists = np.linalg.norm(Z[:, None, :] - centers[None, :, :], axis=2)
    sigma = np.median(np.min(dists, axis=1)) + 1e-4
    top3 = np.argsort(dists, axis=1)[:, :min(3, n_nb)]
    W = np.zeros((N, n_nb), dtype=np.float32)
    rows = np.repeat(np.arange(N), top3.shape[1])
    w_vals = np.exp(-0.5 * (dists[rows, top3.ravel()] / sigma) ** 2)
    W[rows, top3.ravel()] = w_vals
    W /= np.maximum(W.sum(axis=1, keepdims=True), 1e-8)

    return covariate_adjusted_3way_eb(
        X_cp10k, donors, is_case, W, donor_covariates=donor_covariates,
    )


def run_gpu_scanvi_transfer(
    X_ref_counts,
    y_ref: np.ndarray,
    ref_donors: np.ndarray,
    X_q_counts,
    q_donors: np.ndarray,
    K: int,
    hvg_idx: np.ndarray,
    n_ood_clusters: int = 4,
    max_epochs_scvi: int = 45,
    max_epochs_scanvi: int = 25,
    max_epochs_query: int = 25,
    seed: int = 42,
) -> dict:
    """
    Official GPU scANVI (`scvi-tools` SCANVI variational autoencoder reference-to-query
    surgery, strictly group-blind donor batch, ZERO disease labels) on RTX 5090!
    Returns Closed, 1-Bin Unknown, and Multi-Cluster Latent OOD label assignments.
    """
    ext_dir = os.environ.get("OPENKIT_EXT_PATH", "")
    if ext_dir and os.path.isdir(ext_dir) and ext_dir not in os.sys.path:
        os.sys.path.insert(0, ext_dir)
    import torch
    import scvi

    scvi.settings.seed = seed
    torch.manual_seed(seed)

    # Subsample reference cleanly if >18,000 cells
    rng = np.random.default_rng(seed)
    present = np.unique(y_ref)
    if len(y_ref) > 18000:
        per_k = max(500, 18000 // len(present))
        keep = []
        for k in present:
            ik = np.where(y_ref == k)[0]
            if len(ik) > per_k:
                ik = rng.choice(ik, size=per_k, replace=False)
            keep.append(ik)
        sub = np.sort(np.concatenate(keep))
    else:
        sub = np.arange(len(y_ref))

    Xr = X_ref_counts[sub][:, hvg_idx]
    Xq = X_q_counts[:, hvg_idx]
    if sp.issparse(Xr):
        Xr = Xr.tocsr().astype(np.float32)
    else:
        Xr = np.asarray(Xr, dtype=np.float32)
    if sp.issparse(Xq):
        Xq = Xq.tocsr().astype(np.float32)
    else:
        Xq = np.asarray(Xq, dtype=np.float32)

    ad_ref = ad.AnnData(X=Xr)
    ad_ref.var_names = [f"g{i}" for i in range(len(hvg_idx))]
    ad_ref.obs["donor"] = pd.Categorical(np.char.add("R_", ref_donors[sub].astype(str)))
    ad_ref.obs["cell_type"] = pd.Categorical(y_ref[sub].astype(str))

    ad_q = ad.AnnData(X=Xq)
    ad_q.var_names = list(ad_ref.var_names)
    ad_q.obs["donor"] = pd.Categorical(np.char.add("Q_", q_donors.astype(str)))
    ad_q.obs["cell_type"] = "Unknown"

    scvi.model.SCVI.setup_anndata(ad_ref, batch_key="donor")
    vae = scvi.model.SCVI(ad_ref, n_layers=2, n_latent=20, encode_covariates=True, deeply_inject_covariates=False, use_layer_norm="both", use_batch_norm="none")
    vae.train(max_epochs=max_epochs_scvi, enable_progress_bar=False, logger=False, batch_size=512)

    lvae = scvi.model.SCANVI.from_scvi_model(vae, unlabeled_category="Unknown", labels_key="cell_type")
    lvae.train(max_epochs=max_epochs_scanvi, enable_progress_bar=False, logger=False, batch_size=512)

    # Strictly group-blind architectural surgery on query donors
    q_model = scvi.model.SCANVI.load_query_data(ad_q, lvae)
    q_model.train(max_epochs=max_epochs_query, plan_kwargs={"weight_decay": 0.0}, enable_progress_bar=False, logger=False, batch_size=512)

    probs_df = q_model.predict(soft=True)
    Z_ref = lvae.get_latent_representation(ad_ref)
    Z_q = q_model.get_latent_representation(ad_q)

    # Map soft probabilities to 0..K-1
    P_q = np.zeros((len(q_donors), K), dtype=np.float32)
    for col in probs_df.columns:
        if str(col).isdigit():
            P_q[:, int(col)] = probs_df[col].to_numpy(dtype=np.float32)
    y_closed = np.argmax(P_q, axis=1).astype(np.int32)
    max_p = P_q.max(axis=1)

    # Reference-calibrated latent Mahalanobis/Euclidean OOD + low probability (matching scPoli protocol)
    Z_ref_u = Z_ref / np.maximum(np.linalg.norm(Z_ref, axis=1, keepdims=True), 1e-8)
    Z_q_u = Z_q / np.maximum(np.linalg.norm(Z_q, axis=1, keepdims=True), 1e-8)
    C_z = np.zeros((K, Z_ref.shape[1]), dtype=np.float32)
    for k in present:
        v = Z_ref_u[y_ref[sub] == k].mean(axis=0)
        C_z[k] = v / (np.linalg.norm(v) + 1e-8)
    d_ref = 1.0 - np.max(Z_ref_u @ C_z[present].T, axis=1)
    d_q = 1.0 - np.max(Z_q_u @ C_z[present].T, axis=1)
    q98 = float(np.quantile(d_ref, 0.98))
    is_ood = (d_q > q98) | (max_p < 0.55)

    y_1bin = y_closed.copy()
    K_1bin = K + 1 if is_ood.any() else K
    if is_ood.any():
        y_1bin[is_ood] = K

    y_open = y_closed.copy()
    K_open = K
    if is_ood.sum() >= 100:
        nc = min(n_ood_clusters, max(1, int(is_ood.sum() // 200)))
        if nc == 1:
            ood_c = np.zeros(int(is_ood.sum()), dtype=np.int32)
        else:
            ood_c = MiniBatchKMeans(n_clusters=nc, random_state=seed, n_init=5, batch_size=2048).fit_predict(Z_q[is_ood])
        y_open[is_ood] = K + ood_c
        K_open = K + nc

    return {
        "y_closed": y_closed,
        "K_closed": K,
        "y_1bin": y_1bin,
        "K_1bin": K_1bin,
        "y_open": y_open,
        "K_open": K_open,
        "is_ood": is_ood,
        "frac_ood": float(is_ood.mean()),
    }
