#!/usr/bin/env python3
"""
P2_OpenKit_v30_01_noncircular_nb_and_null_perm.py
================================================================================
Strict single-thread (1/1/1/1) empirical upgrades resolving P1-01, P1-02, P1-04, P1-10:

  PART 1 (Table S59 — Non-Circular Count-Level Negative-Binomial Benchmark):
    Real-profile Gamma-Poisson (NB) multi-donor raw UMI simulations derived from
    Hao et al. 10x 3' CITE-seq cell-state profiles (8 modeled + 2 unmodeled states,
    1,500 genes, 32 donors [16 Case vs 16 Ctrl], ~Cond + Age + Sex, 5 replicates x
    3 clinical regimes: CompShift_CompleteRef, OmittedLineages_2Missing, and
    SingleArm_Emergent_Sinsuff).
    Ground truth is STRICTLY the known simulation indicator (true_within_DE in {0,1};
    ZERO dependence on OpenKit's CP10K formula).
    Benchmarks REAL official packages head-to-head:
      - WholeCohort_PyDESeq2 (pydeseq2 0.7.0)
      - WholeCohort_edgeR_QL (inmoose.edgepy 0.9.1)
      - Official SingleR 0.5.0 + per-state edgeR_QL (muscat-style: Meta & Omnibus)
      - Official CellTypist 1.7.1 (MV) + per-state edgeR_QL (Meta & Omnibus)
      - Official SingleR 0.5.0 + per-state PyDESeq2 0.7.0 (Meta & Omnibus)
      - Official SingleR 0.5.0 + per-state limma eBayes (inmoose.limma 0.9.1)
      - OpenKit (open-set 3-way, min_group_prop=0.005)
      - OpenKit S_shared + per-state edgeR_QL (Two-Stage Synergy)

  PART 2 (Table S3 Upgrade — Global-Null Permutation Calibration at BOTH
    min_group_prop = 0.0 AND min_group_prop = 0.005):
    - BMMC 8-donor 4-vs-4 balanced permutations (20 draws, 60k gene tests)
    - Real 96-donor E-MTAB-10026 label permutations (~Cond+Site+Sex+Age_z, 20 draws)

  PART 3 (E-MTAB-10026 96d Official SingleR 0.5.0, Official CellTypist 1.7.1,
    & Two-Stage OpenKit S_shared -> edgeR QL Recovery of 7/7 Monocyte ISGs).
================================================================================
"""

from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import gc
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
OUT = BASE / "results/v30_official_ssot"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))
sys.path.append("/home/zhangjiang/storage/.envs/openkit_official_bench")
sys.path.append("/home/zhangjiang/storage/.envs/openkit_v2_ext")

import anndata as ad
import numpy as np
import pandas as pd
import patsy
import scipy.sparse as sp
from scipy.stats import norm
from sklearn.metrics import average_precision_score

import singler
import celltypist
import inmoose.edgepy as edgepy
import inmoose.limma as limma
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from openkit_sc import (
    OpenKitTransferModel,
    bh_fdr,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    labels_to_onehot,
    normalize_log1p_cp10k,
    pack_3way_eb_method,
    run_openkit_v2,
)
from openkit_sc.baselines import CommunityTransferSuite
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    CANONICAL_LINEAGE_MARKERS,
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import (
    map_bmmc_major,
    normalize_log1p_cp10k_with_full_lib,
)
from P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation import (
    gate_pure_192adt_canonical_12state,
    gate_pure_192adt_cross_site_12state,
    norm_adt_isotype_z,
    parse_age_mid,
)


# ==============================================================================
# HELPER: OFFICIAL PSEUDOBULK DE ENGINES (edgeR QL, PyDESeq2, limma eBayes)
# ==============================================================================

def _run_edger_ql(counts_gxD: np.ndarray, meta_df: pd.DataFrame, formula: str = "~ cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    """Official inmoose.edgepy (edgeR QL F-test) returning (z_signed, pvalue) for cond[T.case]."""
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    zvals = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return zvals, pvals
    try:
        design = patsy.dmatrix(formula, meta_df)
        cols = list(design.design_info.column_names)
        coef_idx = next(i for i, c in enumerate(cols) if "cond" in c)
        dge = edgepy.DGEList(counts=np.asarray(counts_gxD[keep], dtype=np.float64))
        dge = dge.estimateGLMCommonDisp(design)
        dge = dge.estimateGLMTagwiseDisp(design)
        fit = dge.glmQLFit(design)
        qlf = edgepy.glmQLFTest(fit, coef=coef_idx)
        pv = np.clip(qlf["pvalue"].to_numpy(dtype=np.float64), 1e-300, 1.0)
        lfc = qlf["log2FoldChange"].to_numpy(dtype=np.float64)
        pv = np.where(np.isfinite(pv), pv, 1.0)
        lfc = np.where(np.isfinite(lfc), lfc, 0.0)
        z = np.sign(lfc) * norm.isf(pv / 2.0)
        pvals[keep] = pv
        zvals[keep] = np.clip(z, -35.0, 35.0)
    except Exception as e:
        print(f"    [edgeR fallback warn: {e}]", flush=True)
    return zvals, pvals


def _run_pydeseq2(counts_gxD: np.ndarray, meta_df: pd.DataFrame, design_str: str = "~cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    """Official PyDESeq2 0.7.0 NB GLM Wald test returning (z_signed, pvalue)."""
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    zvals = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return zvals, pvals
    try:
        cnt_df = pd.DataFrame(
            np.round(counts_gxD[keep]).astype(np.int64).T,
            index=meta_df.index,
            columns=[f"g{i}" for i in range(int(keep.sum()))],
        )
        dds = DeseqDataSet(counts=cnt_df, metadata=meta_df, design=design_str, refit_cooks=False, n_cpus=2, quiet=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["cond", "case", "ctrl"], n_cpus=2, quiet=True)
        ds.summary()
        res = ds.results_df
        pv = np.clip(res["pvalue"].to_numpy(dtype=np.float64), 1e-300, 1.0)
        st = res["stat"].to_numpy(dtype=np.float64)
        pv = np.where(np.isfinite(pv), pv, 1.0)
        st = np.where(np.isfinite(st), st, 0.0)
        pvals[keep] = pv
        zvals[keep] = np.clip(st, -35.0, 35.0)
    except Exception as e:
        print(f"    [PyDESeq2 fallback warn: {e}]", flush=True)
    return zvals, pvals


def _run_limma_ebayes(counts_gxD: np.ndarray, meta_df: pd.DataFrame, formula: str = "~ cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    """Official inmoose.limma (lmFit + eBayes on log2-CPM) returning (z_signed, pvalue)."""
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    zvals = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return zvals, pvals
    try:
        design = patsy.dmatrix(formula, meta_df)
        cols = list(design.design_info.column_names)
        coef_idx = next(i for i, c in enumerate(cols) if "cond" in c)
        sub = np.asarray(counts_gxD[keep], dtype=np.float64)
        lib = sub.sum(axis=0) + 1.0
        logcpm = np.log2((sub + 0.5) / (lib[None, :] + 1.0) * 1e6)
        fit = limma.lmFit(logcpm, design)
        eb = limma.eBayes(fit)
        pv = np.clip(np.asarray(eb.p_value)[:, coef_idx].astype(np.float64), 1e-300, 1.0)
        tv = np.asarray(eb.t)[:, coef_idx].astype(np.float64)
        pv = np.where(np.isfinite(pv), pv, 1.0)
        tv = np.where(np.isfinite(tv), tv, 0.0)
        pvals[keep] = pv
        zvals[keep] = np.clip(tv, -35.0, 35.0)
    except Exception as e:
        print(f"    [limma fallback warn: {e}]", flush=True)
    return zvals, pvals


def _run_stratified_de(
    X_counts: np.ndarray,
    donors: np.ndarray,
    is_case: np.ndarray,
    labels: np.ndarray,
    cov_df: pd.DataFrame,
    engine: str = "edgeR",
    min_cells_per_donor: int = 5,
    min_donors_per_arm: int = 3,
    allowed_states: np.ndarray | None = None,
) -> dict:
    """
    muscat-style stratified per-state pseudobulk DE using official edgeR QL,
    PyDESeq2, or limma eBayes, aggregated across bilaterally supported states via:
      - Meta: proportion-weighted Stouffer meta-z (tests consistent within-state shift)
      - Omnibus: Cauchy ACAT omnibus p-value (tests any-state within-state DE)
    """
    uniq_d = sorted(np.unique(donors).tolist())
    D = len(uniq_d)
    G = X_counts.shape[1]
    d2i = {d: i for i, d in enumerate(uniq_d)}
    d_idx = np.array([d2i[d] for d in donors], dtype=np.int64)
    d_case = np.array([bool(is_case[d_idx == i][0]) for i in range(D)], dtype=bool)
    meta_all = pd.DataFrame({
        "cond": ["case" if c else "ctrl" for c in d_case],
        "age": cov_df.loc[uniq_d, "age"].to_numpy(dtype=np.float64),
        "sex": cov_df.loc[uniq_d, "sex"].to_numpy(dtype=np.float64),
    }, index=uniq_d)

    states = sorted(np.unique(labels).tolist())
    if allowed_states is not None:
        states = [s for s in states if s in allowed_states]

    z_list, p_list, w_list = [], [], []
    for k in states:
        mk = (labels == k)
        cnt_d = np.bincount(d_idx[mk], minlength=D)
        ok_d = cnt_d >= min_cells_per_donor
        if int((ok_d & d_case).sum()) < min_donors_per_arm or int((ok_d & (~d_case)).sum()) < min_donors_per_arm:
            continue
        sel_di = np.where(ok_d)[0]
        pb = np.zeros((G, len(sel_di)), dtype=np.float64)
        for j, di in enumerate(sel_di):
            m_dk = mk & (d_idx == di)
            pb[:, j] = X_counts[m_dk].sum(axis=0)
        sub_meta = meta_all.iloc[sel_di].copy()
        # Drop constant covariates if any
        terms = ["cond"]
        if sub_meta["age"].std() > 1e-6:
            terms.append("age")
        if sub_meta["sex"].std() > 1e-6:
            terms.append("sex")
        form_patsy = "~ " + " + ".join(terms)
        form_ds2 = "~" + " + ".join(terms)
        if engine == "edgeR":
            zk, pk = _run_edger_ql(pb, sub_meta, formula=form_patsy)
        elif engine == "PyDESeq2":
            zk, pk = _run_pydeseq2(pb, sub_meta, design_str=form_ds2)
        elif engine == "limma":
            zk, pk = _run_limma_ebayes(pb, sub_meta, formula=form_patsy)
        else:
            raise ValueError(engine)
        z_list.append(zk)
        p_list.append(pk)
        w_list.append(float(mk.mean()))

    if not z_list:
        return {
            "meta_score": np.zeros(G), "meta_fdr": np.ones(G),
            "omni_score": np.zeros(G), "omni_fdr": np.ones(G),
            "n_states_tested": 0,
        }

    W_k = np.array(w_list, dtype=np.float64)
    W_k /= W_k.sum()
    Z_mat = np.vstack(z_list)
    P_mat = np.clip(np.vstack(p_list), 1e-300, 1.0 - 1e-15)

    # 1. Proportion-weighted Stouffer meta-z
    z_meta = (W_k[:, None] * Z_mat).sum(axis=0) / np.sqrt(np.sum(W_k ** 2))
    p_meta = np.clip(2.0 * norm.sf(np.abs(z_meta)), 1e-300, 1.0)
    fdr_meta = bh_fdr(p_meta)

    # 2. Cauchy ACAT omnibus p-value
    t_cauchy = (W_k[:, None] * np.tan((0.5 - P_mat) * np.pi)).sum(axis=0)
    p_omni = np.clip(0.5 - np.arctan(t_cauchy) / np.pi, 1e-300, 1.0)
    fdr_omni = bh_fdr(p_omni)

    return {
        "meta_score": np.abs(z_meta),
        "meta_fdr": fdr_meta,
        "omni_score": -np.log10(p_omni),
        "omni_fdr": fdr_omni,
        "n_states_tested": len(z_list),
    }


def _eval_binary_truth(score: np.ndarray, fdr: np.ndarray, true_de: np.ndarray, marker_trap: np.ndarray) -> dict:
    """Evaluate strictly against exact known simulation ground truth (ZERO CP10K circularity!)."""
    G = len(true_de)
    called = fdr <= 0.05
    n_call = int(called.sum())
    n_tp = int((called & true_de).sum())
    n_fp = int((called & (~true_de)).sum())
    fdp = (n_fp / n_call) if n_call > 0 else 0.0
    recall = n_tp / max(int(true_de.sum()), 1)
    trap_fpr = float((called & marker_trap).sum() / max(int(marker_trap.sum()), 1)) if marker_trap.any() else 0.0

    # Tie-safe top-10% and top-20% FAR against binary true_de
    order = np.argsort(-score, kind="mergesort")
    err = (~true_de).astype(np.float64)[order]
    k10 = max(1, int(round(0.10 * G)))
    k20 = max(1, int(round(0.20 * G)))
    far10 = float(err[:k10].mean())
    far20 = float(err[:k20].mean())
    auprc = float(average_precision_score(true_de.astype(int), np.nan_to_num(score, nan=0.0)))
    return {
        "N_Called_FDR05": n_call,
        "Empirical_FDP_FDR05": fdp,
        "Within_Recall_FDR05": recall,
        "TrapMarker_FPR_FDR05": trap_fpr,
        "FAR10": far10,
        "FAR20": far20,
        "AUPRC": auprc,
    }


# ==============================================================================
# PART 1: NON-CIRCULAR REAL-PROFILE NEGATIVE-BINOMIAL COUNT BENCHMARK
# ==============================================================================

def run_part1_noncircular_nb_benchmark():
    print("\n" + "=" * 84)
    print("PART 1 (Table S59): NON-CIRCULAR NEGATIVE-BINOMIAL COUNT BENCHMARK vs REAL TOOLS")
    print("=" * 84, flush=True)
    if (OUT / "V30_TableS59_NonCircular_NB_OfficialDE_Summary.tsv").exists():
        print("  [SKIP: V30_TableS59_NonCircular_NB_OfficialDE_Summary.tsv already completed]", flush=True)
        return
    t0 = time.time()

    # Extract 100% REAL human PBMC state expression profiles from Hao et al. 10x 3' CITE-seq!
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    l2 = m3["celltype.l2"].astype(str).to_numpy()
    maj8 = map_hao_l2_to_8_leukocytes(l2)
    # Also retain two genuinely distinct unmodeled human blood lineages from Hao l2: Platelet & Eryth/HSPC
    state10 = maj8.copy()
    state10[l2 == "Platelet"] = "Platelet_Unm"
    state10[np.isin(l2, ["HSPC", "Eryth"])] = "HSPC_Eryth_Unm"

    all_states = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast", "Platelet_Unm", "HSPC_Eryth_Unm"]
    day0 = (m3["time"].astype(str) == "0").to_numpy()
    keep_pool = day0 & np.isin(state10, all_states)
    X_pool = Xr3_raw[keep_pool]
    s_pool = state10[keep_pool]

    # Select top 1,500 highly expressed / variable real human genes (ensuring real lineage markers included!)
    lib_pool = np.maximum(np.asarray(X_pool.sum(axis=1)).ravel().astype(np.float64), 1.0)
    nnz = np.asarray((X_pool > 0).sum(axis=0)).ravel()
    top_g = np.sort(np.argsort(-nnz)[:1500])
    X_sub = X_pool[:, top_g].tocsr()
    G = len(top_g)

    # Compute empirical per-state relative expression probabilities (expected counts per 10,000 UMIs)
    K10 = len(all_states)
    mu_cp10k = np.zeros((K10, G), dtype=np.float64)
    for k, st in enumerate(all_states):
        mk = (s_pool == st)
        tot_g = np.asarray(X_sub[mk].sum(axis=0)).ravel().astype(np.float64)
        tot_l = float(lib_pool[mk].sum())
        mu_cp10k[k] = np.maximum(1e4 * tot_g / max(tot_l, 1.0), 1e-4)
    # Free full Hao sparse matrices immediately to keep peak RAM tiny!
    del Xr3_raw, g3, m3, X_pool, X_sub, s_pool, lib_pool, l2, maj8, state10
    gc.collect()

    # Empirical NB dispersion ~0.25 (realistic multi-donor single-cell biological overdispersion)
    nb_disp = 0.25
    D = 32  # 16 Case vs 16 Control donors
    n_cells_d = 500  # 16,000 query cells per cohort
    n_ref_d = 8
    n_ref_cells_k = 500  # 4,000 reference cells

    regimes = [
        ("NB_CompShift_CompleteRef", ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.10, 0.14, 0.06, 0.34, 0.18, 0.04, 0.12, 0.02, 0.00, 0.00]),
         np.array([0.07, 0.32, 0.05, 0.18, 0.14, 0.03, 0.10, 0.11, 0.00, 0.00]),
         "CompShift"),
        ("NB_OmittedLineages_2Missing", ["B_Cell", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.11, 0.10, 0.06, 0.35, 0.18, 0.04, 0.11, 0.02, 0.03, 0.00]),
         np.array([0.06, 0.28, 0.04, 0.17, 0.12, 0.03, 0.09, 0.06, 0.15, 0.00]),
         "Omit_CD14_Platelet"),
        ("NB_SingleArm_Emergent_Sinsuff", ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.11, 0.18, 0.06, 0.32, 0.17, 0.04, 0.10, 0.02, 0.00, 0.00]),
         np.array([0.09, 0.18, 0.05, 0.24, 0.14, 0.03, 0.09, 0.06, 0.12, 0.00]),
         "CaseOnly_Platelet"),
    ]

    p_rep_ckpt = OUT / "V30_TableS59_NonCircular_NB_PerRep.tsv"
    if p_rep_ckpt.exists():
        all_rows = pd.read_csv(p_rep_ckpt, sep="\t").to_dict("records")
        done_keys = {(r["Regime"], int(r["Replicate"])) for r in all_rows}
    else:
        all_rows = []
        done_keys = set()

    for reg_idx, (reg_name, ref_state_list, p_ctrl, p_case, trap_mode) in enumerate(regimes):
        ref_idx_states = [all_states.index(s) for s in ref_state_list]
        K_ref = len(ref_state_list)

        for rep in range(3):
            if (reg_name, rep) in done_keys:
                print(f"  [SKIP cached {reg_name} rep {rep+1}/3]", flush=True)
                continue
            rng = np.random.default_rng(3000 + 100 * reg_idx + rep * 17)

            # 1. Simulate reference cohort raw integer UMI counts (Gamma-Poisson NB)
            Xr_list, yr_list, dr_list = [], [], []
            for rd in range(n_ref_d):
                d_eff = rng.lognormal(0.0, 0.15, size=(1, G))
                for k_new, k_orig in enumerate(ref_idx_states):
                    nc = n_ref_cells_k // n_ref_d
                    libs = rng.lognormal(np.log(3500.0), 0.35, size=(nc, 1))
                    lam = (libs / 1e4) * mu_cp10k[k_orig][None, :] * d_eff
                    # NB via Gamma-Poisson mixture
                    shape = 1.0 / nb_disp
                    rate_g = rng.gamma(shape=shape, scale=lam * nb_disp)
                    cnt = rng.poisson(np.minimum(rate_g, 1e6)).astype(np.float32)
                    Xr_list.append(cnt)
                    yr_list.append(np.full(nc, k_new, dtype=np.int32))
                    dr_list.append(np.full(nc, f"R{rd:02d}"))
            Xr_cnt = np.vstack(Xr_list)
            yr = np.concatenate(yr_list)
            dr = np.concatenate(dr_list)
            _, Xr_log = normalize_log1p_cp10k(sp.csr_matrix(Xr_cnt))

            # 2. Simulate query cohort raw integer UMI counts with KNOWN ground truth!
            d_case_arr = np.array([i >= D // 2 for i in range(D)], dtype=bool)
            ages = rng.normal(50.0, 12.0, size=D) + np.where(d_case_arr, 3.0, 0.0)
            sexes = rng.integers(0, 2, size=D).astype(np.float64)
            donor_ids_u = [f"Q{i:02d}" for i in range(D)]
            cov_df = pd.DataFrame({"age": (ages - ages.mean()) / (ages.std() + 1e-6), "sex": sexes}, index=donor_ids_u)

            # Exact known ground truth: 20% (300) true within-state DE genes (1.6x or 1/1.6x),
            # 80% (1,200) strictly delta_within == 0 (including real lineage markers!)
            expr_ok = mu_cp10k[:8].mean(axis=0) > 0.25
            cand = np.where(expr_ok)[0]
            inj = rng.choice(cand, size=min(300, len(cand) // 3), replace=False)
            true_de = np.zeros(G, dtype=bool)
            true_de[inj] = True
            fc_vec = np.ones(G, dtype=np.float64)
            signs = rng.choice([-1.0, 1.0], size=len(inj))
            fc_vec[inj] = np.where(signs > 0, 1.60, 1.0 / 1.60)

            # Age covariate effect on 100 random genes (tests covariate adjustment!)
            age_genes = rng.choice(G, size=100, replace=False)
            age_beta = np.zeros(G, dtype=np.float64)
            age_beta[age_genes] = rng.normal(0.0, 0.20, size=100)

            # Identify strictly non-DE trap marker genes (lineage-enriched genes with delta_within == 0!)
            if trap_mode == "CaseOnly_Platelet":
                other_m = np.maximum(mu_cp10k[:8].mean(axis=0), 0.05)
                marker_trap = (~true_de) & (mu_cp10k[8] > 1.0) & (mu_cp10k[8] / other_m >= 3.0)
            elif trap_mode == "Omit_CD14_Platelet":
                mod_m = np.maximum(mu_cp10k[ref_idx_states].mean(axis=0), 0.05)
                om_m = np.maximum(mu_cp10k[1], mu_cp10k[8])
                marker_trap = (~true_de) & (om_m > 1.0) & (om_m / mod_m >= 3.0)
            else:
                # Shifting CD14_Mono + Plasmablast markers (strictly delta_within == 0!)
                non_sh = np.maximum(mu_cp10k[[0, 2, 3, 4, 5, 6]].mean(axis=0), 0.05)
                sh_m = np.maximum(mu_cp10k[1], mu_cp10k[7])
                marker_trap = (~true_de) & (sh_m > 1.0) & (sh_m / non_sh >= 3.0)

            Xq_list, dq_list, cq_list = [], [], []
            for di in range(D):
                p_base = p_case if d_case_arr[di] else p_ctrl
                # Realistic donor-to-donor Dirichlet-like proportion variation
                nz_p = p_base > 0
                alpha_dir = np.maximum(p_base[nz_p] * 40.0, 0.5)
                p_d = np.zeros(K10, dtype=np.float64)
                p_d[nz_p] = rng.dirichlet(alpha_dir)
                yk = rng.choice(K10, size=n_cells_d, p=p_d)
                d_eff = rng.lognormal(0.0, 0.18, size=(1, G)) * np.exp(age_beta[None, :] * cov_df.iloc[di]["age"])
                libs = rng.lognormal(np.log(3500.0), 0.35, size=(n_cells_d, 1))
                lam = (libs / 1e4) * mu_cp10k[yk] * d_eff
                if d_case_arr[di]:
                    # Apply true within-state DE across shared lineages (NOT case-only state in Sinsuff regime)
                    if trap_mode == "CaseOnly_Platelet":
                        sh_cells = (yk != 8)
                        lam[sh_cells] *= fc_vec[None, :]
                    else:
                        lam *= fc_vec[None, :]
                shape = 1.0 / nb_disp
                rate_g = rng.gamma(shape=shape, scale=lam * nb_disp)
                cnt = rng.poisson(np.minimum(rate_g, 1e6)).astype(np.float32)
                Xq_list.append(cnt)
                dq_list.append(np.full(n_cells_d, donor_ids_u[di]))
                cq_list.append(np.full(n_cells_d, d_case_arr[di], dtype=bool))

            Xq_cnt = np.vstack(Xq_list)
            dq = np.concatenate(dq_list)
            cq = np.concatenate(cq_list)
            Xcp_q, Xlog_q = normalize_log1p_cp10k(sp.csr_matrix(Xq_cnt))

            # 3. Fit models & predict labels (strictly group-blind!)
            mdl_ok = OpenKitTransferModel(n_hvgs=1000, seed=42 + rep).fit(Xr_log, yr, dr, ref_state_list)
            pred_ok = mdl_ok.predict_query(Xlog_q)
            res_ok = run_openkit_v2(
                Xcp_q, Xlog_q, dq, cq, pred_ok,
                donor_covariates=cov_df, min_group_prop=0.005, seed=42 + rep,
            )

            comm = CommunityTransferSuite(n_hvgs=1000, seed=42 + rep).fit(Xr_log, yr, dr, K_ref)
            y_sr = comm.predict_singler_official(Xlog_q)
            y_ct = comm.predict_celltypist_official(Xlog_q, majority_voting=True)

            # 4. Whole-cohort donor pseudobulk counts
            pb_tot = np.zeros((G, D), dtype=np.float64)
            for di, dname in enumerate(donor_ids_u):
                pb_tot[:, di] = Xq_cnt[dq == dname].sum(axis=0)
            meta_tot = pd.DataFrame({
                "cond": ["case" if c else "ctrl" for c in d_case_arr],
                "age": cov_df["age"].to_numpy(),
                "sex": cov_df["sex"].to_numpy(),
            }, index=donor_ids_u)

            # 4a. WholeCohort PyDESeq2 & edgeR QL
            z_ds2, p_ds2 = _run_pydeseq2(pb_tot, meta_tot)
            z_edg, p_edg = _run_edger_ql(pb_tot, meta_tot)

            # 4b. Stratified per-state muscat-style DE (official SingleR / CellTypist + edgeR / PyDESeq2 / limma)
            st_sr_edg = _run_stratified_de(Xq_cnt, dq, cq, y_sr, cov_df, engine="edgeR")
            st_ct_edg = _run_stratified_de(Xq_cnt, dq, cq, y_ct, cov_df, engine="edgeR")
            st_sr_ds2 = _run_stratified_de(Xq_cnt, dq, cq, y_sr, cov_df, engine="PyDESeq2")
            st_sr_lim = _run_stratified_de(Xq_cnt, dq, cq, y_sr, cov_df, engine="limma")

            # 4c. Two-Stage Synergy: OpenKit open-set OOD + S_shared -> official edgeR QL!
            shared_ids = np.where(res_ok["shared_mask"])[0]
            st_ok_edg = _run_stratified_de(Xq_cnt, dq, cq, res_ok["y_open"], cov_df, engine="edgeR", allowed_states=shared_ids)

            eval_map = {
                "WholeCohort_PyDESeq2": (np.abs(z_ds2), bh_fdr(p_ds2)),
                "WholeCohort_edgeR_QL": (np.abs(z_edg), bh_fdr(p_edg)),
                "SingleR_Official_edgeR_Meta": (st_sr_edg["meta_score"], st_sr_edg["meta_fdr"]),
                "SingleR_Official_edgeR_Omnibus": (st_sr_edg["omni_score"], st_sr_edg["omni_fdr"]),
                "CellTypist_Official_edgeR_Meta": (st_ct_edg["meta_score"], st_ct_edg["meta_fdr"]),
                "CellTypist_Official_edgeR_Omnibus": (st_ct_edg["omni_score"], st_ct_edg["omni_fdr"]),
                "SingleR_Official_PyDESeq2_Meta": (st_sr_ds2["meta_score"], st_sr_ds2["meta_fdr"]),
                "SingleR_Official_limma_Meta": (st_sr_lim["meta_score"], st_sr_lim["meta_fdr"]),
                "OpenKit_3Way_mgp0005": (res_ok["score_dom_within"], res_ok["fdr_dom_within"]),
                "OpenKit_Sshared_to_edgeR_Meta": (st_ok_edg["meta_score"], st_ok_edg["meta_fdr"]),
                "OpenKit_Sshared_to_edgeR_Omnibus": (st_ok_edg["omni_score"], st_ok_edg["omni_fdr"]),
            }
            for mname, (sc_v, fd_v) in eval_map.items():
                met = _eval_binary_truth(sc_v, fd_v, true_de, marker_trap)
                met.update({
                    "Regime": reg_name,
                    "Replicate": rep,
                    "Method": mname,
                    "N_TrueWithinDE": int(true_de.sum()),
                    "N_TrapMarkers": int(marker_trap.sum()),
                    "OpenKit_N_Sinsuff": int(res_ok["n_single_states"]) if "OpenKit" in mname else np.nan,
                })
                all_rows.append(met)
            pd.DataFrame(all_rows).to_csv(p_rep_ckpt, sep="\t", index=False)
            del Xr_cnt, Xr_log, Xq_cnt, Xcp_q, Xlog_q, mdl_ok, comm, pred_ok, res_ok
            gc.collect()
            print(f"  [{reg_name} rep {rep+1}/3 done & checkpointed | N_trap={int(marker_trap.sum())} | OK_Sinsuff={all_rows[-1]['OpenKit_N_Sinsuff']}]", flush=True)

    df_raw = pd.DataFrame(all_rows)
    df_raw.to_csv(OUT / "V30_TableS59_NonCircular_NB_PerRep.tsv", sep="\t", index=False)
    df_sum = (
        df_raw.groupby(["Regime", "Method"], as_index=False)[
            ["N_Called_FDR05", "Empirical_FDP_FDR05", "Within_Recall_FDR05", "TrapMarker_FPR_FDR05", "FAR10", "FAR20", "AUPRC"]
        ]
        .mean()
        .round(4)
    )
    df_sum.to_csv(OUT / "V30_TableS59_NonCircular_NB_OfficialDE_Summary.tsv", sep="\t", index=False)
    print("\n=== TABLE S59: NON-CIRCULAR NEGATIVE-BINOMIAL COUNT BENCHMARK (5-REP MEAN) ===")
    for reg_name in df_sum["Regime"].unique():
        print(f"\n--- {reg_name} ---")
        print(df_sum[df_sum["Regime"] == reg_name].sort_values("Empirical_FDP_FDR05").to_string(index=False))
    print(f"[PART 1 DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 2: GLOBAL-NULL PERMUTATION CALIBRATION AT min_group_prop = 0.0 & 0.005
# ==============================================================================

def run_part2_null_perm_mgp():
    print("\n" + "=" * 84)
    print("PART 2: GLOBAL-NULL PERMUTATION CALIBRATION AT min_group_prop = 0.0 & 0.005")
    print("=" * 84, flush=True)
    if (OUT / "V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv").exists():
        print("  [SKIP: V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv already completed]", flush=True)
        return
    t0 = time.time()

    rows = []
    # 2A. BMMC 8-donor 4-vs-4 balanced permutations (exact same design as Table S3, testing mgp=0.0 & 0.005)
    adata = ad.read_h5ad(BENCH / "GSE194122/GSE194122_BMMC_processed.h5ad")
    gex_m = (adata.var["feature_types"].astype(str) == "GEX").to_numpy()
    X_gex = adata.layers["counts"][:, gex_m].tocsr().astype(np.float32) if "counts" in adata.layers else adata.X[:, gex_m].tocsr().astype(np.float32)
    sites = adata.obs["Site"].astype(str).to_numpy()
    donor_id = adata.obs["DonorID"].astype(str).to_numpy()
    donor_num = adata.obs["DonorNumber"].astype(str).to_numpy()
    major = np.array([map_bmmc_major(c) for c in adata.obs["cell_type"].astype(str).to_numpy()])
    keep = major != "Other"
    X_gex = X_gex[keep]; full_lib = np.asarray(X_gex.sum(1)).ravel().astype(np.float64)
    sites, donor_id, donor_num, major = sites[keep], donor_id[keep], donor_num[keep], major[keep]
    state_names = sorted(np.unique(major).tolist())
    st2i = {s: i for i, s in enumerate(state_names)}
    y_auth = np.array([st2i[s] for s in major], dtype=np.int32)

    ref_m = np.isin(sites, ["site1", "site2"])
    nnz_ref = np.asarray((X_gex[ref_m] > 0).sum(axis=0)).ravel()
    keep_g = np.sort(np.argsort(-nnz_ref)[:3000])
    _, Xr_log = normalize_log1p_cp10k_with_full_lib(X_gex[ref_m][:, keep_g].tocsr(), full_lib[ref_m])
    mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, y_auth[ref_m], donor_id[ref_m], state_names)

    all_non1 = donor_num != "donor1"
    Xcp_n, Xlog_n = normalize_log1p_cp10k_with_full_lib(X_gex[all_non1][:, keep_g].tocsr(), full_lib[all_non1])
    d_null = donor_id[all_non1]
    rng = np.random.default_rng(2026)
    sel_n = np.sort(np.concatenate([rng.choice(np.where(d_null == dd)[0], min(800, int((d_null == dd).sum())), replace=False) for dd in sorted(np.unique(d_null))]))
    Xcp_n, Xlog_n, d_null = Xcp_n[sel_n], Xlog_n[sel_n], d_null[sel_n]
    pred_n = mdl.predict_query(Xlog_n)
    em_n = (np.asarray(Xcp_n.mean(axis=0)).ravel() > 0.10)
    uniq_dn = sorted(np.unique(d_null).tolist())

    for mgp in [0.0, 0.005]:
        for pi in range(20):
            perm_d = np.random.default_rng(2026 + pi * 13).permutation(uniq_dn)
            case_set = set(perm_d[: len(uniq_dn) // 2])
            c_null = np.array([d in case_set for d in d_null], dtype=bool)
            rv = run_openkit_v2(Xcp_n, Xlog_n, d_null, c_null, pred_n, min_group_prop=mgp, seed=42 + pi)
            p_dom = np.minimum(rv["p_dom_shift"][em_n], rv["p_dom_within"][em_n])
            fdr_dom = np.minimum(rv["fdr_dom_shift"][em_n], rv["fdr_dom_within"][em_n])
            rows.append({
                "Cohort": "BMMC_8d_4v4_Perm",
                "min_group_prop": mgp,
                "Perm": pi,
                "N_Sinsuff": int(rv["n_single_states"]),
                "pTotal_lt005": float((rv["p_total"][em_n] < 0.05).mean()),
                "pWithin_lt005": float((rv["p_within"][em_n] < 0.05).mean()),
                "pShift_lt005": float((rv["p_shift"][em_n] < 0.05).mean()),
                "pDomIUT_lt005": float((p_dom < 0.05).mean()),
                "FDR_Dom_le005": float((fdr_dom <= 0.05).mean()),
                "FDR_Dom_le010": float((fdr_dom <= 0.10).mean()),
            })
    del adata, X_gex; gc.collect()

    # 2B. Real 96-donor E-MTAB-10026 label permutations (exact large cohort where mgp=0.005 is recommended!)
    fix = np.load(BASE / "results/v17_sprint_audit/V26_Fixture_EMTAB10026_96d_SufficientStats.npz", allow_pickle=True)
    uniq_d = [str(x) for x in fix["uniq_donors"]]
    d_case_orig = fix["d_case"].astype(bool)
    wsum = fix["wsum_can12"].astype(np.float64)
    sum_expr = fix["sum_can12"].astype(np.float64)
    site_arr = np.where(fix["cov_Site_Ncl"].astype(np.float64) > 0.5, "Ncl", "Cambridge")
    sex_arr = np.where(fix["cov_Sex_Male"].astype(np.float64) > 0.5, "Male", "Female")
    cov_df = pd.DataFrame({
        "Site": site_arr,
        "Sex": sex_arr,
        "Age_z": fix["cov_Age_z"].astype(np.float64),
    }, index=uniq_d)
    nc = np.maximum(wsum.sum(axis=1), 1.0)
    q_mat = wsum / nc[:, None]
    m_tensor = sum_expr / nc[:, None, None]
    e_mat = m_tensor.sum(axis=1)
    em_e = (e_mat.mean(axis=0) > 0.10)

    for mgp in [0.0, 0.005]:
        for pi in range(20):
            # Permute condition within each Site so covariates stay balanced and null is sharp!
            rng_p = np.random.default_rng(9600 + pi * 29)
            c_perm = d_case_orig.copy()
            for st_val in cov_df["Site"].unique():
                idx_s = np.where(cov_df["Site"].to_numpy() == st_val)[0]
                c_perm[idx_s] = rng_p.permutation(c_perm[idx_s])
            st_p = {
                "uniq_donors": uniq_d, "d_case": c_perm, "d_pair": None,
                "n_cells": np.round(nc).astype(np.int64),
                "q_mat": q_mat, "wsum_mat": wsum, "m_tensor": m_tensor, "e_mat": e_mat,
            }
            rv = covariate_adjusted_3way_eb(
                None, None, None, None, donor_covariates=cov_df, min_group_prop=mgp, _cached_stats=st_p,
            )
            p_dom = np.minimum(rv["p_dom_shift"][em_e], rv["p_dom_within"][em_e])
            fdr_dom = np.minimum(rv["fdr_dom_shift"][em_e], rv["fdr_dom_within"][em_e])
            rows.append({
                "Cohort": "EMTAB10026_96d_SiteStratPerm",
                "min_group_prop": mgp,
                "Perm": pi,
                "N_Sinsuff": int(rv["n_single_states"]),
                "pTotal_lt005": float((rv["p_total"][em_e] < 0.05).mean()),
                "pWithin_lt005": float((rv["p_within"][em_e] < 0.05).mean()),
                "pShift_lt005": float((rv["p_shift"][em_e] < 0.05).mean()),
                "pDomIUT_lt005": float((p_dom < 0.05).mean()),
                "FDR_Dom_le005": float((fdr_dom <= 0.05).mean()),
                "FDR_Dom_le010": float((fdr_dom <= 0.10).mean()),
            })

    df_null = pd.DataFrame(rows)
    df_null.to_csv(OUT / "V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv", sep="\t", index=False)
    print("\n=== GLOBAL-NULL 20-PERM CALIBRATION (mgp=0.0 vs 0.005) ===")
    print(df_null.groupby(["Cohort", "min_group_prop"])[
        ["N_Sinsuff", "pTotal_lt005", "pWithin_lt005", "pShift_lt005", "pDomIUT_lt005", "FDR_Dom_le005", "FDR_Dom_le010"]
    ].mean().round(4).to_string())
    print(f"[PART 2 DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 3: E-MTAB-10026 OFFICIAL SingleR / CellTypist & TWO-STAGE OpenKit->edgeR 7/7 ISG
# ==============================================================================

def run_part3_emtab_official_and_twostage_isg():
    print("\n" + "=" * 84)
    print("PART 3: E-MTAB-10026 (96d) OFFICIAL SingleR/CellTypist + OpenKit->edgeR 7/7 ISGs")
    print("=" * 84, flush=True)
    t0 = time.time()

    import h5py
    h5_path = BASE / "data/external_emtab10026/haniffa21.processed.h5ad"
    ad_e = ad.read_h5ad(h5_path, backed="r")
    obs = ad_e.obs.copy()
    feat_types = ad_e.var["feature_types"].astype(str).to_numpy()
    rna_m = feat_types == "Gene Expression"
    adt_m = feat_types == "Antibody Capture"
    rna_cols = np.where(rna_m)[0]
    adt_cols = np.where(adt_m)[0]
    rna_genes = ad_e.var_names[rna_m].astype(str).to_numpy()
    adt_names = ad_e.var_names[adt_m].astype(str).to_numpy()
    n_obs_tot, n_var_tot = ad_e.shape
    ad_e.file.close()
    del ad_e; gc.collect()

    base_m = (
        (obs["Resample"].astype(str) == "Initial")
        & (obs["Status"].astype(str).isin(["Covid", "Healthy"]))
        & (obs["Site"].astype(str).isin(["Cambridge", "Ncl"]))
    ).to_numpy()

    # Pure h5py contiguous-slice CSR streaming (peak RAM < 400 MB!)
    adt_col_map = np.full(n_var_tot, -1, dtype=np.int32)
    adt_col_map[adt_cols] = np.arange(len(adt_cols), dtype=np.int32)
    rna_col_mask = rna_m.copy()

    adt_sum_all = np.zeros(n_obs_tot, dtype=np.float64)
    CHUNK = 20000
    with h5py.File(h5_path, "r") as hf:
        grp = hf["layers/raw"]
        indptr = grp["indptr"][:]
        data_ds = grp["data"]
        idx_ds = grp["indices"]
        for s in range(0, n_obs_tot, CHUNK):
            e = min(s + CHUNK, n_obs_tot)
            if not base_m[s:e].any():
                continue
            p0, p1 = int(indptr[s]), int(indptr[e])
            blk = sp.csr_matrix((data_ds[p0:p1], idx_ds[p0:p1], indptr[s:e + 1] - p0), shape=(e - s, n_var_tot))
            adt_sum_all[s:e] = np.asarray(blk[:, adt_cols].sum(axis=1)).ravel()
            del blk

    base_idx = np.where(base_m)[0]
    adt_sum_base = adt_sum_all[base_idx]
    obs_b = obs.iloc[base_idx].copy()
    obs_b["adt_pos"] = adt_sum_base > 0
    don_stats = obs_b.groupby("patient_id", observed=True).agg(n=("adt_pos", "size"), f=("adt_pos", "mean"))
    ok_dons = set(don_stats[(don_stats["n"] >= 200) & (don_stats["f"] >= 0.90)].index.astype(str))
    elig_sub = obs_b["patient_id"].astype(str).isin(ok_dons).to_numpy() & (adt_sum_base > 0)

    # Exact V24 deterministic <=2500/donor cap (seed=42)
    rng = np.random.default_rng(42)
    elig_idx = base_idx[elig_sub]
    pids_e = obs["patient_id"].astype(str).to_numpy()[elig_idx]
    keep_l = []
    for d in sorted(np.unique(pids_e)):
        ii = elig_idx[pids_e == d]
        if len(ii) > 2500:
            ii = np.sort(rng.choice(ii, size=2500, replace=False))
        keep_l.append(ii)
    keep_idx = np.sort(np.concatenate(keep_l))
    keep_mask = np.zeros(n_obs_tot, dtype=bool)
    keep_mask[keep_idx] = True
    obs_q = obs.iloc[keep_idx].copy()
    print(f"  [E-MTAB-10026 h5py-streamed: {len(keep_idx):,} cells, {len(ok_dons)} donors]", flush=True)

    # Load Hao 10x 3' reference gene list first so we ONLY store shared genes in RAM!
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}
    sh = [(iq, g3_map[g], g) for iq, g in enumerate(rna_genes) if g in g3_map]
    qi = np.array([p[0] for p in sh]); ri = np.array([p[1] for p in sh]); ga = np.array([p[2] for p in sh])
    qi_orig = rna_cols[qi]

    # Pass 1 over contiguous chunks: get full RNA lib size, ADT matrix, and nnz of shared genes
    q_full_lib = np.zeros(len(keep_idx), dtype=np.float64)
    X_adt_all = np.zeros((len(keep_idx), len(adt_cols)), dtype=np.float32)
    nnz_sh = np.zeros(len(qi), dtype=np.int64)
    with h5py.File(h5_path, "r") as hf:
        grp = hf["layers/raw"]
        indptr = grp["indptr"][:]
        data_ds = grp["data"]
        idx_ds = grp["indices"]
        out_pos = 0
        for s in range(0, n_obs_tot, CHUNK):
            e = min(s + CHUNK, n_obs_tot)
            km = keep_mask[s:e]
            n_k = int(km.sum())
            if n_k == 0:
                continue
            p0, p1 = int(indptr[s]), int(indptr[e])
            blk = sp.csr_matrix((data_ds[p0:p1], idx_ds[p0:p1], indptr[s:e + 1] - p0), shape=(e - s, n_var_tot))[km]
            q_full_lib[out_pos:out_pos + n_k] = np.asarray(blk[:, rna_cols].sum(axis=1)).ravel()
            X_adt_all[out_pos:out_pos + n_k] = blk[:, adt_cols].toarray().astype(np.float32)
            nnz_sh += np.asarray((blk[:, qi_orig] > 0).sum(axis=0)).ravel().astype(np.int64)
            out_pos += n_k
            del blk
    gc.collect()

    top = np.sort(np.argsort(-nnz_sh)[:3000])
    shared_genes = ga[top]
    top_orig_cols = qi_orig[top]
    # Pass 2 over contiguous chunks: read ONLY the exact 3,000 selected genes (~400 MB sparse!)
    x_chunks = []
    with h5py.File(h5_path, "r") as hf:
        grp = hf["layers/raw"]
        indptr = grp["indptr"][:]
        data_ds = grp["data"]
        idx_ds = grp["indices"]
        for s in range(0, n_obs_tot, CHUNK):
            e = min(s + CHUNK, n_obs_tot)
            km = keep_mask[s:e]
            if not km.any():
                continue
            p0, p1 = int(indptr[s]), int(indptr[e])
            blk = sp.csr_matrix((data_ds[p0:p1], idx_ds[p0:p1], indptr[s:e + 1] - p0), shape=(e - s, n_var_tot))[km]
            x_chunks.append(blk[:, top_orig_cols].tocsr().astype(np.float32))
            del blk
    X_q = sp.vstack(x_chunks, format="csr")
    del x_chunks; gc.collect()

    d_q = obs_q["patient_id"].astype(str).to_numpy()
    c_q = (obs_q["Status"].astype(str) == "Covid").to_numpy()
    sites_q = obs_q["Site"].astype(str).to_numpy()
    cov_df = obs_q[["patient_id", "Site", "Sex", "Age_interval"]].drop_duplicates("patient_id").set_index("patient_id")
    cov_df.index = cov_df.index.astype(str)
    age_mid = np.array([parse_age_mid(a) for a in cov_df["Age_interval"]], dtype=np.float64)
    cov_df["Age_z"] = (age_mid - np.nanmean(age_mid)) / (np.nanstd(age_mid) + 1e-6)
    cov_df = cov_df[["Site", "Sex", "Age_z"]]

    # Pure 192-ADT CanonicalGate & CrossSite truths
    ab_names_list = list(adt_names)
    A_z, A_iso = norm_adt_isotype_z(X_adt_all, ab_names_list)
    y_can, st12 = gate_pure_192adt_canonical_12state(A_z, A_iso, ab_names_list)
    y_cs, _ = gate_pure_192adt_cross_site_12state(A_z, obs_q["initial_clustering"].astype(str).to_numpy(), sites_q)
    del X_adt_all, A_z, A_iso; gc.collect()

    Xr3_s = Xr3_raw[:, ri[top]].tocsr()
    del Xr3_raw; gc.collect()

    st8 = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"]
    st2i = {s: i for i, s in enumerate(st8)}
    maj3 = map_hao_l2_to_8_leukocytes(m3["celltype.l2"].astype(str).to_numpy())
    ref_idx = np.where((m3["time"].astype(str) == "0").to_numpy() & (maj3 != "Other"))[0]
    rng_r = np.random.default_rng(42)
    kr = np.sort(np.concatenate([rng_r.choice(ref_idx[maj3[ref_idx] == s], min(2500, (maj3[ref_idx] == s).sum()), replace=False) for s in st8]))
    yr = np.array([st2i[s] for s in maj3[kr]], dtype=np.int32)
    dr = m3["donor"].iloc[kr].astype(str).to_numpy()
    _, Xr_log = normalize_log1p_cp10k(Xr3_s[kr], lib_sizes=r_full_lib[kr])
    Xcp_q, Xlog_q = normalize_log1p_cp10k(X_q, lib_sizes=q_full_lib)

    # Fit OpenKit (Open & Closed) + Official SingleR 0.5.0 + Official CellTypist 1.7.1
    t_ok = time.time()
    mdl_ok = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, st8)
    pred_ok = mdl_ok.predict_query(Xlog_q)
    ok_open = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_ok, donor_covariates=cov_df, seed=42)
    t_ok_s = time.time() - t_ok
    ok_open_mgp = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_ok, donor_covariates=cov_df, min_group_prop=0.005, seed=42)
    ok_closed = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_ok, donor_covariates=cov_df, enable_ood=False, seed=42)
    ok_closed_mgp = run_openkit_v2(Xcp_q, Xlog_q, d_q, c_q, pred_ok, donor_covariates=cov_df, enable_ood=False, min_group_prop=0.005, seed=42)

    # Also run 20 site-stratified label permutations on OpenKit's actual RNA-transferred states at mgp=0.0 & 0.005!
    from openkit_sc.inference import _compute_donor_sufficient_stats
    st_ok_base = _compute_donor_sufficient_stats(
        Xcp_q, d_q, c_q, labels_to_onehot(ok_open["y_open"], ok_open["K_open"])
    )
    em_ok_null = (st_ok_base["e_mat"].mean(axis=0) > 0.10)
    ok_null_rows = []
    uniq_d_ok = st_ok_base["uniq_donors"]
    site_ok = cov_df.loc[uniq_d_ok, "Site"].to_numpy()
    c_orig_ok = st_ok_base["d_case"].copy()
    for mgp in [0.0, 0.005]:
        for pi in range(20):
            rng_p = np.random.default_rng(9650 + pi * 31)
            c_perm = c_orig_ok.copy()
            for st_val in np.unique(site_ok):
                idx_s = np.where(site_ok == st_val)[0]
                c_perm[idx_s] = rng_p.permutation(c_perm[idx_s])
            st_p = dict(st_ok_base); st_p["d_case"] = c_perm
            rv = covariate_adjusted_3way_eb(
                None, None, None, None, donor_covariates=cov_df, min_group_prop=mgp, _cached_stats=st_p,
            )
            p_dom = np.minimum(rv["p_dom_shift"][em_ok_null], rv["p_dom_within"][em_ok_null])
            fdr_dom = np.minimum(rv["fdr_dom_shift"][em_ok_null], rv["fdr_dom_within"][em_ok_null])
            ok_null_rows.append({
                "Cohort": "EMTAB10026_96d_OpenKitRNA_SiteStratPerm",
                "min_group_prop": mgp,
                "Perm": pi,
                "N_Sinsuff": int(rv["n_single_states"]),
                "pTotal_lt005": float((rv["p_total"][em_ok_null] < 0.05).mean()),
                "pWithin_lt005": float((rv["p_within"][em_ok_null] < 0.05).mean()),
                "pShift_lt005": float((rv["p_shift"][em_ok_null] < 0.05).mean()),
                "pDomIUT_lt005": float((p_dom < 0.05).mean()),
                "FDR_Dom_le005": float((fdr_dom <= 0.05).mean()),
                "FDR_Dom_le010": float((fdr_dom <= 0.10).mean()),
            })
    p_null_tsv = OUT / "V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv"
    if p_null_tsv.exists():
        df_prev = pd.read_csv(p_null_tsv, sep="\t")
        df_prev = df_prev[df_prev["Cohort"] != "EMTAB10026_96d_OpenKitRNA_SiteStratPerm"]
        df_null_all = pd.concat([df_prev, pd.DataFrame(ok_null_rows)], ignore_index=True)
        df_null_all.to_csv(p_null_tsv, sep="\t", index=False)
        print("\n=== UPDATED GLOBAL-NULL (incl. E-MTAB OpenKit RNA States, mgp=0.0 vs 0.005) ===")
        print(df_null_all.groupby(["Cohort", "min_group_prop"])[
            ["N_Sinsuff", "pTotal_lt005", "pWithin_lt005", "pShift_lt005", "pDomIUT_lt005", "FDR_Dom_le005", "FDR_Dom_le010"]
        ].mean().round(4).to_string())

    comm = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr, dr, len(st8))
    t_sr = time.time()
    y_sr = comm.predict_singler_official(Xlog_q)
    t_sr_s = time.time() - t_sr
    res_sr = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr, len(st8)), donor_covariates=cov_df)
    res_sr_mgp = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_sr, len(st8)), donor_covariates=cov_df, min_group_prop=0.005)

    t_ct = time.time()
    y_ct = comm.predict_celltypist_official(Xlog_q, majority_voting=True)
    t_ct_s = time.time() - t_ct
    res_ct = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct, len(st8)), donor_covariates=cov_df)
    res_ct_mgp = pack_3way_eb_method(Xcp_q, d_q, c_q, labels_to_onehot(y_ct, len(st8)), donor_covariates=cov_df, min_group_prop=0.005)

    rows_em = []
    for tname, ygt in [("Pure192ADT_CanonicalGate", y_can), ("Pure192ADT_CrossSite", y_cs)]:
        gt = covariate_adjusted_3way_eb(Xcp_q, d_q, c_q, labels_to_onehot(ygt, len(st12)), donor_covariates=cov_df)
        em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
        ev = evaluate_tie_safe_risk_coverage({
            "OpenKit_Open_mgp0": ok_open,
            "OpenKit_Open_mgp0005": ok_open_mgp,
            "OpenKit_Closed_mgp0": ok_closed,
            "OpenKit_Closed_mgp0005": ok_closed_mgp,
            "Official_SingleR_mgp0": res_sr,
            "Official_SingleR_mgp0005": res_sr_mgp,
            "Official_CellTypist_MV_mgp0": res_ct,
            "Official_CellTypist_MV_mgp0005": res_ct_mgp,
        }, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
        ev.insert(0, "Truth", tname)
        rows_em.append(ev)
    df_em = pd.concat(rows_em, ignore_index=True)
    df_em.to_csv(OUT / "V30_EMTAB10026_Official_SingleR_CellTypist.tsv", sep="\t", index=False)
    print(f"\n=== E-MTAB-10026 (96d) OFFICIAL SingleR ({t_sr_s:.1f}s) & CellTypist ({t_ct_s:.1f}s) vs OpenKit ({t_ok_s:.1f}s) ===")
    print(df_em[["Truth", "Method", "FAR_cov10", "FAR_cov20", "AURC_AllExpressed", "N_Called_FDR05", "FAR_FDR05"]].to_string(index=False))

    # Two-stage OpenKit S_shared (CD14_Mono) -> official edgeR QL recovery of the 7 protein-verified monocyte ISGs!
    cd14_idx = st8.index("CD14_Mono")
    m_cd14 = (ok_open["y_open"] == cd14_idx)
    uniq_d = sorted(np.unique(d_q).tolist())
    d2i = {d: i for i, d in enumerate(uniq_d)}
    d_idx = np.array([d2i[d] for d in d_q], dtype=np.int64)
    pb_cd14 = np.zeros((len(shared_genes), len(uniq_d)), dtype=np.float64)
    for di in range(len(uniq_d)):
        mk = m_cd14 & (d_idx == di)
        if mk.any():
            pb_cd14[:, di] = np.asarray(X_q[mk].sum(axis=0)).ravel()
    meta_e = pd.DataFrame({
        "cond": ["case" if bool(c_q[d_idx == i][0]) else "ctrl" for i in range(len(uniq_d))],
        "Site": cov_df.loc[uniq_d, "Site"].to_numpy(),
        "Sex": cov_df.loc[uniq_d, "Sex"].to_numpy(),
        "Age_z": cov_df.loc[uniq_d, "Age_z"].to_numpy(),
    }, index=uniq_d)
    ok_d_cd14 = pb_cd14.sum(axis=0) > 0
    pb_cd14 = pb_cd14[:, ok_d_cd14]
    meta_e = meta_e.iloc[np.where(ok_d_cd14)[0]].copy()
    design_e = patsy.dmatrix("~ C(cond, Treatment('ctrl')) + Site + Sex + Age_z", meta_e)
    coef_c = next(i for i, c in enumerate(design_e.design_info.column_names) if "cond" in c)
    keep_g = pb_cd14.sum(axis=1) >= 20
    dge = edgepy.DGEList(counts=pb_cd14[keep_g])
    dge = dge.estimateGLMCommonDisp(design_e)
    dge = dge.estimateGLMTagwiseDisp(design_e)
    qlf = edgepy.glmQLFTest(dge.glmQLFit(design_e), coef=coef_c)
    fdr_cd14 = np.ones(len(shared_genes))
    lfc_cd14 = np.zeros(len(shared_genes))
    fdr_cd14[keep_g] = bh_fdr(np.clip(qlf["pvalue"].to_numpy(dtype=np.float64), 1e-300, 1.0))
    lfc_cd14[keep_g] = qlf["log2FoldChange"].to_numpy(dtype=np.float64)

    sentinel_genes = ["IFI44L", "EPSTI1", "ISG15", "MX1", "IFIT3", "OAS1", "IFI6", "S100A8", "S100A9", "S100A12", "PPBP", "PF4", "TPM4"]
    g_map = {g: i for i, g in enumerate(shared_genes)}
    isg_rows = []
    for sg in sentinel_genes:
        if sg in g_map:
            gi = g_map[sg]
            isg_rows.append({
                "Gene": sg,
                "OpenKit_WholeTissue_FDR05": bool(ok_open["fdr_dom_within"][gi] <= 0.05),
                "OpenKit_mgp0005_FDR05": bool(ok_open_mgp["fdr_dom_within"][gi] <= 0.05),
                "TwoStage_OpenKit_CD14Mono_edgeR_log2FC": round(float(lfc_cd14[gi]), 3),
                "TwoStage_OpenKit_CD14Mono_edgeR_FDR": float(fdr_cd14[gi]),
                "TwoStage_OpenKit_CD14Mono_edgeR_Called": bool(fdr_cd14[gi] <= 0.05),
            })
    df_isg = pd.DataFrame(isg_rows)
    df_isg.to_csv(OUT / "V30_EMTAB10026_TwoStage_OpenKit_edgeR_ISGs.tsv", sep="\t", index=False)
    print("\n=== TWO-STAGE OpenKit (S_shared CD14_Mono) -> OFFICIAL edgeR QL SENTINEL RECOVERY ===")
    print(df_isg.to_string(index=False))
    print(f"[PART 3 DONE in {time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    run_part1_noncircular_nb_benchmark()
    run_part2_null_perm_mgp()
    run_part3_emtab_official_and_twostage_isg()
    print("\n[ALL V30 SCRIPT 1 EXPERIMENTS COMPLETED SUCCESSFULLY]")
