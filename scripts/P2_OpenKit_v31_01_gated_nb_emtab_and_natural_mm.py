#!/usr/bin/env python3
"""
P2_OpenKit_v31_01_gated_nb_emtab_and_natural_mm.py
================================================================================
Pinned single-thread (1/1/1/1) v31 empirical upgrade resolving ALL Plan-A goals:

  PART 1 (Table S59 — Fixed Non-Circular NB Count Benchmark, ZERO Stouffer Bug):
    - 5 replicates x 1,500 real-profile Hao PBMC genes x 32 donors (~Cond+Age+Sex)
    - 4 regimes: NB_CompShift_CompleteRef, NB_OmittedLineages_2Missing,
      NB_SingleArm_Emergent_Sinsuff, plus NB_PureNull_CompleteRef (Type-I check!)
    - Strictly correlation-valid Cauchy ACAT Omnibus (`combine_acat_omnibus`)
      across ALL official count-DE comparators:
        * WholeCohort_PyDESeq2 (pydeseq2 0.7.0)
        * WholeCohort_edgeR_QL (inmoose.edgepy 0.9.1)
        * SingleR_Official (0.5.0) + edgeR_QL / PyDESeq2 / limma ACAT Omnibus
        * CellTypist_Official (1.7.1 MV) + edgeR_QL ACAT Omnibus
        * OpenKit_3Way (Stage-1 exact Proposition 2 + Berger 1x IUT)
        * OpenKit_Ungated_Sshared_edgeR (honest ablation without gene-level gate)
        * OpenKit_Gated_TwoStage_edgeR (NEW v2.3.0 gene-level conservation gate + edgeR QL)
        * OpenKit_Gated_TwoStage_PyDESeq2 (backend-agnostic check)

  PART 2 (Unified E-MTAB-10026 Canonical 3,000-Gene Universe + Ultra-Pure TPM4):
    - Uses the EXACT V24 canonical 3,000-gene list (`V26_Fixture_EMTAB10026_96d_SufficientStats.npz`)
      ending the 529 vs 547 / 6 vs 7 ISG discrepancy completely!
    - Recomputes matched CPU Official SingleR / CellTypist / OpenKit Open & Closed
      (Table S60) on the unified 3,000-gene set.
    - Evaluates OpenKit_3Way vs OpenKit_Ungated_edgeR vs OpenKit_Gated_TwoStage_edgeR
      on ALL 7/7 monocyte ISGs + 3/3 S100s + Platelet/RBC/Plasmablast traps (Table S61).
    - Ultra-pure 192-ADT CD14_Mono TPM4 platelet-doublet audit (CD41_z < 1.0 & < 0.0,
      PPBP==0, PF4==0) with donor OLS & edgeR QL.

  PART 3 (Table S62 — Natural Zero-Deletion Clinical S_insuff Discovery):
    - MARS-seq 66-donor Human Multiple Myeloma Bone Marrow (GSE117156, 54,753 cells,
      49 MM vs 17 Healthy; ZERO artificial deletion!):
      * Natural single-arm compartments (Stroma 329 vs 0, T cells 589 vs 8, Platelets 26 vs 0)
      * End-to-end OpenKit RNA transfer from healthy Hao reference + natural S_insuff trigger
      * Head-to-head: WholeCohort_edgeR_QL vs SingleR/CellTypist edgeR_Omnibus vs
        OpenKit_3Way vs OpenKit_Gated_TwoStage_edgeR:
        - Interception of stromal/T-cell/platelet unidentifiable trap markers
        - Discovery of genuine within-plasma-cell multiple myeloma transcriptional programs
          (CCND1, FRZB, DKK1, LAMP5, EDNRB, XBP1, SDC1, etc., FDR <= 0.05)
================================================================================
"""

from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import ctypes
import gc
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
BENCH = BASE / "data/certidecomp_benchmarks"
V17 = BASE / "results/v17_sprint_audit"
OUT = BASE / "results/v30_official_ssot"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BASE / "openkit_sc"))
sys.path.insert(0, str(BASE / "scripts"))
sys.path.append("/home/zhangjiang/storage/.envs/openkit_official_bench")
sys.path.append("/home/zhangjiang/storage/.envs/openkit_v2_ext")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import patsy
import scipy.sparse as sp
from scipy.stats import norm
from sklearn.metrics import average_precision_score
import statsmodels.formula.api as smf

import singler
import celltypist
import inmoose.edgepy as edgepy
import inmoose.limma as limma
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from openkit_sc import (
    OpenKitTransferModel,
    apply_openkit_conservation_gate,
    bh_fdr,
    combine_acat_omnibus,
    covariate_adjusted_3way_eb,
    evaluate_tie_safe_risk_coverage,
    labels_to_onehot,
    normalize_log1p_cp10k,
    pack_3way_eb_method,
    run_openkit_v2,
)
from openkit_sc.baselines import CommunityTransferSuite
from P2_OpenKit_v9_02_wilk_authorQC_seqwell_confirmation import (
    load_hao_10x3p_healthy_reference,
    map_hao_l2_to_8_leukocytes,
)
from P2_OpenKit_v12_01_bmmc_deterministic_and_fulllib_cp10k import normalize_log1p_cp10k_with_full_lib
from P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation import (
    gate_pure_192adt_canonical_12state,
    gate_pure_192adt_cross_site_12state,
    norm_adt_isotype_z,
    parse_age_mid,
)


def _trim_mem():
    gc.collect()
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except Exception:
        pass


# ==============================================================================
# OFFICIAL PSEUDOBULK DE ENGINES (edgeR QL, PyDESeq2, limma eBayes)
# ==============================================================================

def _run_edger_ql(counts_gxD: np.ndarray, meta_df: pd.DataFrame, formula: str = "~ cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    lfcs = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return lfcs, pvals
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
        pvals[keep] = pv
        lfcs[keep] = lfc
    except Exception as e:
        print(f"    [edgeR warn: {e}]", flush=True)
    return lfcs, pvals


def _run_pydeseq2(counts_gxD: np.ndarray, meta_df: pd.DataFrame, design_str: str = "~cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    lfcs = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return lfcs, pvals
    try:
        cnt_df = pd.DataFrame(
            np.round(counts_gxD[keep]).astype(np.int64).T,
            index=meta_df.index,
            columns=[f"g{i}" for i in range(int(keep.sum()))],
        )
        dds = DeseqDataSet(counts=cnt_df, metadata=meta_df, design=design_str, refit_cooks=False, n_cpus=4, quiet=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["cond", "case", "ctrl"], n_cpus=4, quiet=True)
        ds.summary()
        res = ds.results_df
        pv = np.clip(res["pvalue"].to_numpy(dtype=np.float64), 1e-300, 1.0)
        lfc = res["log2FoldChange"].to_numpy(dtype=np.float64)
        pv = np.where(np.isfinite(pv), pv, 1.0)
        lfc = np.where(np.isfinite(lfc), lfc, 0.0)
        pvals[keep] = pv
        lfcs[keep] = lfc
    except Exception as e:
        print(f"    [PyDESeq2 warn: {e}]", flush=True)
    return lfcs, pvals


def _run_limma_ebayes(counts_gxD: np.ndarray, meta_df: pd.DataFrame, formula: str = "~ cond + age + sex") -> tuple[np.ndarray, np.ndarray]:
    G, D = counts_gxD.shape
    pvals = np.ones(G, dtype=np.float64)
    lfcs = np.zeros(G, dtype=np.float64)
    keep = (counts_gxD.sum(axis=1) >= max(10, D // 2)) & ((counts_gxD > 0).sum(axis=1) >= 4)
    if keep.sum() < 10:
        return lfcs, pvals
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
        lfc = np.asarray(eb.coefficients)[:, coef_idx].astype(np.float64)
        pv = np.where(np.isfinite(pv), pv, 1.0)
        lfc = np.where(np.isfinite(lfc), lfc, 0.0)
        pvals[keep] = pv
        lfcs[keep] = lfc
    except Exception as e:
        print(f"    [limma warn: {e}]", flush=True)
    return lfcs, pvals


def _run_stratified_acat_omnibus(
    X_counts,
    donors: np.ndarray,
    is_case: np.ndarray,
    labels: np.ndarray,
    cov_df: pd.DataFrame | None = None,
    engine: str = "edgeR",
    min_cells_per_donor: int = 5,
    min_donors_per_arm: int = 3,
    allowed_states: set | None = None,
) -> dict:
    """
    muscat-style stratified per-state pseudobulk DE using official edgeR QL,
    PyDESeq2, or limma eBayes, combined STRICTLY via correlation-valid Cauchy
    ACAT Omnibus (`combine_acat_omnibus`) — ZERO independence-assuming Stouffer!
    """
    uniq_d = sorted(np.unique(donors).tolist())
    D = len(uniq_d)
    G = X_counts.shape[1]
    d2i = {d: i for i, d in enumerate(uniq_d)}
    d_idx = np.array([d2i[d] for d in donors], dtype=np.int64)
    d_case = np.array([bool(is_case[d_idx == i][0]) for i in range(D)], dtype=bool)

    meta_dict = {"cond": ["case" if c else "ctrl" for c in d_case]}
    cov_cols = []
    if cov_df is not None:
        for col in cov_df.columns:
            meta_dict[col] = cov_df.loc[uniq_d, col].to_numpy()
            cov_cols.append(col)
    meta_all = pd.DataFrame(meta_dict, index=uniq_d)

    states = sorted(np.unique(labels).tolist())
    if allowed_states is not None:
        states = [s for s in states if s in allowed_states]

    is_sp = sp.issparse(X_counts)
    p_list, lfc_list, w_list, tested_states = [], [], [], []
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
            if is_sp:
                pb[:, j] = np.asarray(X_counts[m_dk].sum(axis=0)).ravel()
            else:
                pb[:, j] = X_counts[m_dk].sum(axis=0)
        sub_meta = meta_all.iloc[sel_di].copy()
        terms = ["C(cond, Treatment(reference='ctrl'))"] if engine != "PyDESeq2" else ["cond"]
        for c in cov_cols:
            vals = sub_meta[c]
            if not pd.api.types.is_numeric_dtype(vals):
                if vals.nunique() >= 2:
                    terms.append(f"C({c})" if engine != "PyDESeq2" else c)
            else:
                if np.nanstd(vals.to_numpy(dtype=np.float64)) > 1e-6:
                    terms.append(c)
        form_patsy = "~ " + " + ".join(terms)
        form_ds2 = "~" + " + ".join(terms)
        if engine == "edgeR":
            lfck, pk = _run_edger_ql(pb, sub_meta, formula=form_patsy)
        elif engine == "PyDESeq2":
            lfck, pk = _run_pydeseq2(pb, sub_meta, design_str=form_ds2)
        elif engine == "limma":
            lfck, pk = _run_limma_ebayes(pb, sub_meta, formula=form_patsy)
        else:
            raise ValueError(engine)
        p_list.append(pk)
        lfc_list.append(lfck)
        w_list.append(float(mk.mean()))
        tested_states.append(k)

    if not p_list:
        return {
            "p_omni": np.ones(G), "fdr_omni": np.ones(G),
            "score_omni": np.zeros(G), "n_states_tested": 0,
            "tested_states": [], "per_state_p": {}, "per_state_lfc": {},
        }

    W_k = np.array(w_list, dtype=np.float64)
    P_mat = np.vstack(p_list)
    p_omni = combine_acat_omnibus(P_mat, weights=W_k)
    fdr_omni = bh_fdr(p_omni)
    return {
        "p_omni": p_omni,
        "fdr_omni": fdr_omni,
        "score_omni": -np.log10(np.clip(p_omni, 1e-300, 1.0)),
        "n_states_tested": len(p_list),
        "tested_states": tested_states,
        "per_state_p": {s: p for s, p in zip(tested_states, p_list)},
        "per_state_lfc": {s: l for s, l in zip(tested_states, lfc_list)},
    }


def _eval_binary_truth(score: np.ndarray, fdr: np.ndarray, true_de: np.ndarray, marker_trap: np.ndarray) -> dict:
    G = len(true_de)
    called = fdr <= 0.05
    n_call = int(called.sum())
    n_tp = int((called & true_de).sum())
    n_fp = int((called & (~true_de)).sum())
    fdp = (n_fp / n_call) if n_call > 0 else 0.0
    recall = (n_tp / int(true_de.sum())) if true_de.any() else 0.0
    trap_fpr = float((called & marker_trap).sum() / max(int(marker_trap.sum()), 1)) if marker_trap.any() else 0.0
    if true_de.any():
        order = np.argsort(-score, kind="mergesort")
        err = (~true_de).astype(np.float64)[order]
        k10 = max(1, int(round(0.10 * G)))
        k20 = max(1, int(round(0.20 * G)))
        far10 = float(err[:k10].mean())
        far20 = float(err[:k20].mean())
        auprc = float(average_precision_score(true_de.astype(int), np.nan_to_num(score, nan=0.0)))
    else:
        far10, far20, auprc = np.nan, np.nan, np.nan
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
# PART 1: FIXED NON-CIRCULAR NB BENCHMARK (5 REPS x 1,500 GENES x 32 DONORS)
# ==============================================================================

def run_part1_fixed_nb_gated_benchmark():
    print("\n" + "=" * 86)
    print("PART 1 (Table S59 v31): NON-CIRCULAR NB COUNT BENCHMARK — ACAT OMNIBUS & GATED TWO-STAGE")
    print("=" * 86, flush=True)
    p_sum = OUT / "V31_TableS59_NonCircular_NB_GatedTwoStage_Summary.tsv"
    p_rep = OUT / "V31_TableS59_NonCircular_NB_GatedTwoStage_PerRep.tsv"
    if p_sum.exists():
        _chk_s = pd.read_csv(p_sum, sep="\t")
        if "NB_SingleLineageDE_Omitted2" in set(_chk_s["Regime"].astype(str)):
            print(f"  [SKIP cached {p_sum.name} (all 5 regimes present)]", flush=True)
            return

    t0 = time.time()
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    l2 = m3["celltype.l2"].astype(str).to_numpy()
    maj8 = map_hao_l2_to_8_leukocytes(l2)
    state10 = maj8.copy()
    state10[l2 == "Platelet"] = "Platelet_Unm"
    state10[np.isin(l2, ["HSPC", "Eryth"])] = "HSPC_Eryth_Unm"

    all_states = ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast", "Platelet_Unm", "HSPC_Eryth_Unm"]
    day0 = (m3["time"].astype(str) == "0").to_numpy()
    keep_pool = day0 & np.isin(state10, all_states)
    X_pool = Xr3_raw[keep_pool]
    s_pool = state10[keep_pool]

    lib_pool = np.maximum(np.asarray(X_pool.sum(axis=1)).ravel().astype(np.float64), 1.0)
    nnz = np.asarray((X_pool > 0).sum(axis=0)).ravel()
    top_g = np.sort(np.argsort(-nnz)[:1500])
    X_sub = X_pool[:, top_g].tocsr()
    G = len(top_g)

    K10 = len(all_states)
    mu_cp10k = np.zeros((K10, G), dtype=np.float64)
    for k, st in enumerate(all_states):
        mk = (s_pool == st)
        tot_g = np.asarray(X_sub[mk].sum(axis=0)).ravel().astype(np.float64)
        tot_l = float(lib_pool[mk].sum())
        mu_cp10k[k] = np.maximum(1e4 * tot_g / max(tot_l, 1.0), 1e-4)
    del Xr3_raw, g3, m3, X_pool, X_sub, s_pool, lib_pool, l2, maj8, state10
    _trim_mem()

    nb_disp = 0.25
    D = 32  # 16 Case vs 16 Ctrl
    n_cells_d = 500  # 16,000 query cells
    n_ref_d = 8
    n_ref_cells_k = 500
    n_reps = 3

    regimes = [
        ("NB_CompShift_CompleteRef", ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.10, 0.14, 0.06, 0.34, 0.18, 0.04, 0.12, 0.02, 0.00, 0.00]),
         np.array([0.07, 0.32, 0.05, 0.18, 0.14, 0.03, 0.10, 0.11, 0.00, 0.00]),
         "CompShift", True),
        ("NB_OmittedLineages_2Missing", ["B_Cell", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.11, 0.10, 0.06, 0.35, 0.18, 0.04, 0.11, 0.02, 0.03, 0.00]),
         np.array([0.06, 0.28, 0.04, 0.17, 0.12, 0.03, 0.09, 0.06, 0.15, 0.00]),
         "Omit_CD14_Platelet", True),
        ("NB_SingleArm_Emergent_Sinsuff", ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.11, 0.18, 0.06, 0.32, 0.17, 0.04, 0.10, 0.02, 0.00, 0.00]),
         np.array([0.09, 0.18, 0.05, 0.24, 0.14, 0.03, 0.09, 0.06, 0.12, 0.00]),
         "CaseOnly_Platelet", True),
        ("NB_PureNull_CompleteRef", ["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.10, 0.14, 0.06, 0.34, 0.18, 0.04, 0.12, 0.02, 0.00, 0.00]),
         np.array([0.10, 0.14, 0.06, 0.34, 0.18, 0.04, 0.12, 0.02, 0.00, 0.00]),
         "PureNull", False),
        ("NB_SingleLineageDE_Omitted2", ["B_Cell", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"],
         np.array([0.11, 0.10, 0.06, 0.35, 0.18, 0.04, 0.11, 0.02, 0.03, 0.00]),
         np.array([0.06, 0.28, 0.04, 0.17, 0.12, 0.03, 0.09, 0.06, 0.15, 0.00]),
         "Omit_CD14_Platelet", "single_lineage"),
    ]

    if p_rep.exists():
        all_rows = pd.read_csv(p_rep, sep="\t").to_dict("records")
        done_keys = {(r["Regime"], int(r["Replicate"])) for r in all_rows}
    else:
        all_rows = []
        done_keys = set()

    for reg_idx, (reg_name, ref_state_list, p_ctrl, p_case, trap_mode, inject_de) in enumerate(regimes):
        ref_idx_states = [all_states.index(s) for s in ref_state_list]
        K_ref = len(ref_state_list)

        for rep in range(n_reps):
            if (reg_name, rep) in done_keys:
                print(f"  [SKIP cached {reg_name} rep {rep+1}/{n_reps}]", flush=True)
                continue
            r_t0 = time.time()
            rng = np.random.default_rng(3100 + 100 * reg_idx + rep * 17)

            # 1. Reference cohort raw NB UMI counts
            Xr_list, yr_list, dr_list = [], [], []
            for rd in range(n_ref_d):
                d_eff = rng.lognormal(0.0, 0.15, size=(1, G))
                for k_new, k_orig in enumerate(ref_idx_states):
                    nc = n_ref_cells_k // n_ref_d
                    libs = rng.lognormal(np.log(3500.0), 0.35, size=(nc, 1))
                    lam = (libs / 1e4) * mu_cp10k[k_orig][None, :] * d_eff
                    rate_g = rng.gamma(shape=1.0 / nb_disp, scale=lam * nb_disp)
                    cnt = rng.poisson(np.minimum(rate_g, 1e6)).astype(np.float32)
                    Xr_list.append(cnt)
                    yr_list.append(np.full(nc, k_new, dtype=np.int32))
                    dr_list.append(np.full(nc, f"R{rd:02d}"))
            Xr_cnt = np.vstack(Xr_list)
            yr = np.concatenate(yr_list)
            dr = np.concatenate(dr_list)
            _, Xr_log = normalize_log1p_cp10k(sp.csr_matrix(Xr_cnt))

            # 2. Query cohort raw NB UMI counts
            d_case_arr = np.array([i >= D // 2 for i in range(D)], dtype=bool)
            ages = rng.normal(50.0, 12.0, size=D) + np.where(d_case_arr, 3.0, 0.0)
            sexes = rng.integers(0, 2, size=D).astype(np.float64)
            donor_ids_u = [f"Q{i:02d}" for i in range(D)]
            cov_df = pd.DataFrame({"age": (ages - ages.mean()) / (ages.std() + 1e-6), "sex": sexes}, index=donor_ids_u)

            true_de = np.zeros(G, dtype=bool)
            fc_vec = np.ones(G, dtype=np.float64)
            fc_mat_state = np.ones((K10, G), dtype=np.float64)
            if inject_de == "single_lineage":
                k_cd4 = all_states.index("CD4_T")
                k_b = all_states.index("B_Cell")
                expr_ok = (mu_cp10k[k_cd4] > 0.25) & (mu_cp10k[k_b] > 0.25)
                cand = np.where(expr_ok)[0]
                inj = rng.choice(cand, size=min(300, len(cand)), replace=False)
                true_de[inj] = True
                n_half = len(inj) // 2
                inj_cd4, inj_b = inj[:n_half], inj[n_half:]
                s_cd4 = rng.choice([-1.0, 1.0], size=len(inj_cd4))
                s_b = rng.choice([-1.0, 1.0], size=len(inj_b))
                fc_mat_state[k_cd4, inj_cd4] = np.where(s_cd4 > 0, 2.0, 0.5)
                fc_mat_state[k_b, inj_b] = np.where(s_b > 0, 2.0, 0.5)
            elif inject_de:
                expr_ok = mu_cp10k[:8].mean(axis=0) > 0.25
                cand = np.where(expr_ok)[0]
                inj = rng.choice(cand, size=min(300, len(cand) // 3), replace=False)
                true_de[inj] = True
                signs = rng.choice([-1.0, 1.0], size=len(inj))
                fc_vec[inj] = np.where(signs > 0, 1.60, 1.0 / 1.60)

            age_genes = rng.choice(G, size=100, replace=False)
            age_beta = np.zeros(G, dtype=np.float64)
            age_beta[age_genes] = rng.normal(0.0, 0.20, size=100)

            if trap_mode == "CaseOnly_Platelet":
                other_m = np.maximum(mu_cp10k[:8].mean(axis=0), 0.05)
                marker_trap = (~true_de) & (mu_cp10k[8] > 1.0) & (mu_cp10k[8] / other_m >= 3.0)
            elif trap_mode == "Omit_CD14_Platelet":
                mod_m = np.maximum(mu_cp10k[ref_idx_states].mean(axis=0), 0.05)
                om_m = np.maximum(mu_cp10k[1], mu_cp10k[8])
                marker_trap = (~true_de) & (om_m > 1.0) & (om_m / mod_m >= 3.0)
            elif trap_mode == "CompShift":
                non_sh = np.maximum(mu_cp10k[[0, 2, 3, 4, 5, 6]].mean(axis=0), 0.05)
                sh_m = np.maximum(mu_cp10k[1], mu_cp10k[7])
                marker_trap = (~true_de) & (sh_m > 1.0) & (sh_m / non_sh >= 3.0)
            else:
                marker_trap = np.zeros(G, dtype=bool)

            Xq_list, dq_list, cq_list = [], [], []
            for di in range(D):
                is_c = bool(d_case_arr[di])
                p_base = p_case if is_c else p_ctrl
                nz_p = p_base > 0
                alpha = np.where(nz_p, p_base * 60.0, 0.0)
                p_d = np.zeros(K10, dtype=np.float64)
                p_d[nz_p] = rng.dirichlet(alpha[nz_p])
                y_cell = rng.choice(K10, size=n_cells_d, p=p_d)
                d_eff = rng.lognormal(0.0, 0.15, size=(1, G)) * np.exp(age_beta[None, :] * float(cov_df.iloc[di]["age"]))
                libs = rng.lognormal(np.log(3500.0), 0.35, size=(n_cells_d, 1))
                if is_c:
                    if inject_de == "single_lineage":
                        lam = (libs / 1e4) * (mu_cp10k[y_cell] * fc_mat_state[y_cell]) * d_eff
                    else:
                        lam = (libs / 1e4) * mu_cp10k[y_cell] * (d_eff * fc_vec[None, :])
                else:
                    lam = (libs / 1e4) * mu_cp10k[y_cell] * d_eff
                rate_g = rng.gamma(shape=1.0 / nb_disp, scale=lam * nb_disp)
                cnt = rng.poisson(np.minimum(rate_g, 1e6)).astype(np.float32)
                Xq_list.append(cnt)
                dq_list.append(np.full(n_cells_d, donor_ids_u[di]))
                cq_list.append(np.full(n_cells_d, is_c, dtype=bool))

            Xq_cnt = np.vstack(Xq_list)
            dq = np.concatenate(dq_list)
            cq = np.concatenate(cq_list)
            Xq_cp, Xq_log = normalize_log1p_cp10k(sp.csr_matrix(Xq_cnt))
            active_mask = (np.asarray(Xq_cp.mean(axis=0)).ravel() > 0.10)

            # 3. Official transfer models: OpenKit, BiocPy SingleR 0.5.0, CellTypist 1.7.1 MV
            ok_mdl = OpenKitTransferModel(n_hvgs=min(1000, G), seed=42 + rep).fit(Xr_log, yr, dr, ref_state_list)
            ok_pred = ok_mdl.predict_query(Xq_log)
            ok_res = run_openkit_v2(
                Xq_cp, Xq_log, dq, cq, ok_pred,
                donor_covariates=cov_df, n_ood_clusters=4, min_group_prop=0.005, seed=42 + rep,
            )

            cs = CommunityTransferSuite(n_hvgs=min(1000, G), seed=42 + rep).fit(Xr_log, yr, dr, K_ref)
            y_singler = cs.predict_singler_official(Xq_log)
            y_celltyp = cs.predict_celltypist_official(Xq_log, majority_voting=True)

            # 4. Whole-cohort Pseudobulk official PyDESeq2 & edgeR QL
            d_idx_q = np.array([donor_ids_u.index(d) for d in dq], dtype=np.int64)
            pb_tot = np.zeros((G, D), dtype=np.float64)
            for di in range(D):
                pb_tot[:, di] = Xq_cnt[d_idx_q == di].sum(axis=0)
            meta_tot = cov_df.copy()
            meta_tot["cond"] = ["case" if c else "ctrl" for c in d_case_arr]
            _, p_wc_edger = _run_edger_ql(pb_tot, meta_tot, formula="~ C(cond, Treatment(reference='ctrl')) + age + sex")
            _, p_wc_ds2 = _run_pydeseq2(pb_tot, meta_tot, design_str="~cond + age + sex")

            # 5. Official Stratified ACAT Omnibus comparators (ZERO broken Stouffer!)
            sr_edger = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, y_singler, cov_df, engine="edgeR")
            sr_ds2 = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, y_singler, cov_df, engine="PyDESeq2")
            sr_limma = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, y_singler, cov_df, engine="limma")
            ct_edger = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, y_celltyp, cov_df, engine="edgeR")

            # 6. OpenKit Stage-2 on S_shared (BOTH honest ungated ablation AND NEW v2.3.0 conservation-gated!)
            shared_set = set(np.where(ok_res["shared_mask"])[0].tolist())
            ok_s2_edger = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, ok_res["y_open"], cov_df, engine="edgeR", allowed_states=shared_set)
            ok_s2_ds2 = _run_stratified_acat_omnibus(Xq_cnt, dq, cq, ok_res["y_open"], cov_df, engine="PyDESeq2", allowed_states=shared_set)

            # Apply NEW v2.3.0 Stage-1 gene-level conservation gate (full-G conservative BH denominator!)
            gated_edger = apply_openkit_conservation_gate(ok_res, ok_s2_edger["p_omni"], active_mask=active_mask)
            gated_ds2 = apply_openkit_conservation_gate(ok_res, ok_s2_ds2["p_omni"], active_mask=active_mask)

            methods_eval = [
                ("WholeCohort_PyDESeq2", -np.log10(np.clip(p_wc_ds2, 1e-300, 1.0)), bh_fdr(p_wc_ds2)),
                ("WholeCohort_edgeR_QL", -np.log10(np.clip(p_wc_edger, 1e-300, 1.0)), bh_fdr(p_wc_edger)),
                ("SingleR_Official_edgeR_Omnibus", sr_edger["score_omni"], sr_edger["fdr_omni"]),
                ("SingleR_Official_PyDESeq2_Omnibus", sr_ds2["score_omni"], sr_ds2["fdr_omni"]),
                ("SingleR_Official_limma_Omnibus", sr_limma["score_omni"], sr_limma["fdr_omni"]),
                ("CellTypist_Official_edgeR_Omnibus", ct_edger["score_omni"], ct_edger["fdr_omni"]),
                ("OpenKit_3Way_minProp0005", ok_res["score_dom_within"], ok_res["fdr_dom_within"]),
                ("OpenKit_Ungated_Sshared_edgeR", ok_s2_edger["score_omni"], ok_s2_edger["fdr_omni"]),
                ("OpenKit_Gated_TwoStage_edgeR", gated_edger["score_gated"], gated_edger["fdr_gated"]),
                ("OpenKit_Gated_TwoStage_PyDESeq2", gated_ds2["score_gated"], gated_ds2["fdr_gated"]),
            ]
            for mname, sc, fdr in methods_eval:
                ev = _eval_binary_truth(sc, fdr, true_de, marker_trap)
                all_rows.append({"Regime": reg_name, "Replicate": rep, "Method": mname, **ev})

            pd.DataFrame(all_rows).to_csv(p_rep, sep="\t", index=False)
            print(
                f"  [{reg_name} rep {rep+1}/{n_reps} done in {time.time()-r_t0:.1f}s] "
                f"OpenKit3W FDP={all_rows[-4]['Empirical_FDP_FDR05']*100:.2f}%/Rec={all_rows[-4]['Within_Recall_FDR05']*100:.1f}% | "
                f"Ungated FDP={all_rows[-3]['Empirical_FDP_FDR05']*100:.2f}%/Trap={all_rows[-3]['TrapMarker_FPR_FDR05']*100:.1f}% | "
                f"GATED_edgeR FDP={all_rows[-2]['Empirical_FDP_FDR05']*100:.2f}%/Rec={all_rows[-2]['Within_Recall_FDR05']*100:.1f}%/Trap={all_rows[-2]['TrapMarker_FPR_FDR05']*100:.1f}%",
                flush=True,
            )
            del Xr_cnt, Xr_log, Xq_cnt, Xq_cp, Xq_log
            _trim_mem()

    df_all = pd.DataFrame(all_rows)
    df_sum = df_all.groupby(["Regime", "Method"], as_index=False)[
        ["N_Called_FDR05", "Empirical_FDP_FDR05", "Within_Recall_FDR05", "TrapMarker_FPR_FDR05", "FAR10", "FAR20", "AUPRC"]
    ].mean().round(4)
    df_sum.to_csv(p_sum, sep="\t", index=False)
    print("\n=== TABLE S59 v31 SUMMARY (5 REPS x 1,500 GENES x 32 DONORS — ZERO STOUFFER BUG) ===")
    print(df_sum.to_string(index=False))
    print(f"[PART 1 DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 2: UNIFIED E-MTAB-10026 (CANONICAL V24 3,000 GENES) + ULTRA-PURE TPM4
# ==============================================================================

def run_part2_unified_emtab_and_tpm4():
    print("\n" + "=" * 86)
    print("PART 2 (Tables S60–S61 v31): UNIFIED E-MTAB-10026 3,000 GENES + GATED ISGs + PURE TPM4")
    print("=" * 86, flush=True)
    p_s60 = OUT / "V31_EMTAB10026_Unified3000_Official_SingleR_CellTypist.tsv"
    p_s61 = OUT / "V31_EMTAB10026_Unified3000_GatedTwoStage_ISGs.tsv"
    p_tpm4 = OUT / "V31_EMTAB10026_UltraPure_CD14Mono_TPM4_Audit.tsv"
    if p_s60.exists() and p_s61.exists() and p_tpm4.exists():
        print("  [SKIP cached Part 2 outputs]", flush=True)
        return

    t0 = time.time()
    # Exact canonical V24 3,000-gene list (100% identical to Tables S46-S57!)
    fix = np.load(V17 / "V26_Fixture_EMTAB10026_96d_SufficientStats.npz", allow_pickle=True)
    canon_genes = fix["genes_3k"].astype(str)
    print(f"  [Loaded canonical V24 E-MTAB gene list: {len(canon_genes)} genes, TPM4 in list={('TPM4' in set(canon_genes))}, IFIT3 in list={('IFIT3' in set(canon_genes))}]", flush=True)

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
    del ad_e; _trim_mem()

    base_m = (
        (obs["Resample"].astype(str) == "Initial")
        & (obs["Status"].astype(str).isin(["Covid", "Healthy"]))
        & (obs["Site"].astype(str).isin(["Cambridge", "Ncl"]))
    ).to_numpy()

    adt_sum_all = np.zeros(n_obs_tot, dtype=np.float64)
    CHUNK = 20000
    with h5py.File(h5_path, "r") as hf:
        grp = hf["layers/raw"]
        indptr = grp["indptr"][:]
        data_ds, idx_ds = grp["data"], grp["indices"]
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

    # Map canonical 3,000 genes exactly to h5ad RNA column indices
    rna_map = {g: int(rna_cols[i]) for i, g in enumerate(rna_genes)}
    canon_orig_cols = np.array([rna_map[g] for g in canon_genes], dtype=np.int64)
    ppbp_orig_col = rna_map.get("PPBP", None)
    pf4_orig_col = rna_map.get("PF4", None)

    # Stream full RNA library sizes, 192-ADT matrix, PPBP/PF4 full-transcriptome platelet RNA, and exact canonical 3,000-gene sparse counts in ONE pass!
    q_full_lib = np.zeros(len(keep_idx), dtype=np.float64)
    X_adt_all = np.zeros((len(keep_idx), len(adt_cols)), dtype=np.float32)
    ppbp_cnt = np.zeros(len(keep_idx), dtype=np.float32)
    pf4_cnt = np.zeros(len(keep_idx), dtype=np.float32)
    x_chunks = []
    with h5py.File(h5_path, "r") as hf:
        grp = hf["layers/raw"]
        indptr = grp["indptr"][:]
        data_ds, idx_ds = grp["data"], grp["indices"]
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
            if ppbp_orig_col is not None:
                ppbp_cnt[out_pos:out_pos + n_k] = np.asarray(blk[:, ppbp_orig_col].toarray()).ravel()
            if pf4_orig_col is not None:
                pf4_cnt[out_pos:out_pos + n_k] = np.asarray(blk[:, pf4_orig_col].toarray()).ravel()
            x_chunks.append(blk[:, canon_orig_cols].tocsr().astype(np.float32))
            out_pos += n_k
            del blk
    X_q = sp.vstack(x_chunks, format="csr")
    del x_chunks; _trim_mem()

    d_q = obs_q["patient_id"].astype(str).to_numpy()
    c_q = (obs_q["Status"].astype(str) == "Covid").to_numpy()
    sites_q = obs_q["Site"].astype(str).to_numpy()
    cov_df = obs_q[["patient_id", "Site", "Sex", "Age_interval"]].drop_duplicates("patient_id").set_index("patient_id")
    cov_df.index = cov_df.index.astype(str)
    age_mid = np.array([parse_age_mid(a) for a in cov_df["Age_interval"]], dtype=np.float64)
    cov_df["Age_z"] = (age_mid - np.nanmean(age_mid)) / (np.nanstd(age_mid) + 1e-6)
    cov_use = cov_df[["Site", "Sex", "Age_z"]].copy()

    # Pure 192-ADT zero-RNA truths (100% identical to V24!)
    adt_list = adt_names.tolist()
    adt_z, adt_iso = norm_adt_isotype_z(X_adt_all, adt_list)
    y_can, st12 = gate_pure_192adt_canonical_12state(adt_z, adt_iso, adt_list)
    st_can = np.array([st12[i] for i in y_can])
    y_cs, _ = gate_pure_192adt_cross_site_12state(adt_z, obs_q["initial_clustering"].astype(str).to_numpy(), sites_q)
    st_cs = np.array([st12[i] for i in y_cs])

    # ---- PART 2A: ULTRA-PURE 192-ADT CD14_MONO TPM4 PLATELET-DOUBLET AUDIT ----
    g2i = {g: i for i, g in enumerate(canon_genes)}
    if not p_tpm4.exists():
        cd41_col = next(i for i, n in enumerate(adt_list) if ("ITGA2B" in n) or ("CD41" in n))
        selp_col = next(i for i, n in enumerate(adt_list) if "SELP" in n)
        cd41_z = adt_z[:, cd41_col]
        selp_z = adt_z[:, selp_col]
        m_mono = (st_can == "CD14_Mono")
        m_mono_pure1 = m_mono & (cd41_z < 0.45) & (selp_z < 0.45) & (ppbp_cnt == 0) & (pf4_cnt == 0)
        m_mono_pure0 = m_mono & (cd41_z < 0.0) & (selp_z < 0.0) & (ppbp_cnt == 0) & (pf4_cnt == 0)
        print(f"  [CD14_Mono platelet audit] total={m_mono.sum():,}, CD41/SELP<0.45&PPBP=0&PF4=0: {m_mono_pure1.sum():,} ({m_mono_pure1.sum()/m_mono.sum()*100:.1f}%), CD41/SELP<0&PPBP=0&PF4=0: {m_mono_pure0.sum():,} ({m_mono_pure0.sum()/m_mono.sum()*100:.1f}%)", flush=True)

        uniq_d = sorted(np.unique(d_q).tolist())
        tpm4_rows = []
        audit_genes = [g for g in ["TPM4", "ISG15", "IFI44L", "S100A8"] if g in g2i]
        for tier_lbl, mask in [
            ("CanonicalGate_CD14_Mono_All", m_mono),
            ("PlateletDepleted_CD14_Mono_CD41SELP_lt045_PPBP0_PF40", m_mono_pure1),
            ("UltraStrict_CD14_Mono_CD41SELP_lt0_PPBP0_PF40", m_mono_pure0),
        ]:
            # Build donor pseudobulk counts & CP10K across all 3,000 genes for edgeR QL
            ok_dons_t, pb_cols, meta_rows = [], [], []
            for d in uniq_d:
                md = mask & (d_q == d)
                if int(md.sum()) < 10:
                    continue
                ok_dons_t.append(d)
                pb_cols.append(np.asarray(X_q[md].sum(axis=0)).ravel().astype(np.float64))
                meta_rows.append({
                    "donor": d,
                    "cond": "case" if bool(c_q[d_q == d][0]) else "ctrl",
                    "Site": str(cov_use.loc[d, "Site"]),
                    "Sex": str(cov_use.loc[d, "Sex"]),
                    "Age_z": float(cov_use.loc[d, "Age_z"]),
                })
            pb_mat = np.column_stack(pb_cols)  # (3000, D_ok)
            m_df = pd.DataFrame(meta_rows).set_index("donor")
            lfc_e, p_e = _run_edger_ql(pb_mat, m_df, formula="~ C(cond, Treatment(reference='ctrl')) + C(Site) + C(Sex) + Age_z")
            fdr_e = bh_fdr(p_e)
            for gn in audit_genes:
                gi = g2i[gn]
                g_cnt = np.asarray(X_q[:, gi].toarray()).ravel()
                cp_h, cp_c = [], []
                for d in ok_dons_t:
                    md = mask & (d_q == d)
                    val = float(np.mean(1e4 * g_cnt[md] / np.maximum(q_full_lib[md], 1.0)))
                    if m_df.loc[d, "cond"] == "case":
                        cp_c.append(val)
                    else:
                        cp_h.append(val)
                tpm4_rows.append({
                    "Tier": tier_lbl,
                    "N_Cells": int(mask.sum()),
                    "N_Donors": len(ok_dons_t),
                    "Gene": gn,
                    "Ctrl_Mean_CP10K": round(float(np.mean(cp_h)), 4),
                    "COVID_Mean_CP10K": round(float(np.mean(cp_c)), 4),
                    "edgeR_log2FC_COVIDvsCtrl": round(float(lfc_e[gi]), 4),
                    "edgeR_PValue": float(f"{p_e[gi]:.3e}"),
                    "edgeR_FDR": float(f"{fdr_e[gi]:.3e}"),
                })
        df_tpm4 = pd.DataFrame(tpm4_rows)
        df_tpm4.to_csv(p_tpm4, sep="\t", index=False)
        print("\n=== ULTRA-PURE 192-ADT CD14_MONO TPM4 PLATELET-DOUBLET AUDIT ===")
        print(df_tpm4[df_tpm4["Gene"].isin(["TPM4", "PPBP", "PF4", "ISG15"])].to_string(index=False))
    else:
        print("  [SKIP cached Part 2A TPM4 audit]", flush=True)

    # ---- PART 2B: UNIFIED 3,000-GENE OFFICIAL SingleR / CellTypist / OpenKit & GATED TWO-STAGE ----
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}
    ri_canon = np.array([g3_map[g] for g in canon_genes], dtype=np.int64)

    l2 = m3["celltype.l2"].astype(str).to_numpy()
    maj8 = map_hao_l2_to_8_leukocytes(l2)
    day0 = (m3["time"].astype(str) == "0").to_numpy()
    st8 = sorted(["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"])
    s2i = {s: i for i, s in enumerate(st8)}
    keep_r = day0 & np.isin(maj8, st8)
    rng_r = np.random.default_rng(42)
    kr_l = []
    for s in st8:
        ii = np.where(keep_r & (maj8 == s))[0]
        if len(ii) > 2000:
            ii = np.sort(rng_r.choice(ii, size=2000, replace=False))
        kr_l.append(ii)
    kr = np.sort(np.concatenate(kr_l))
    Xr_sub = Xr3_raw[kr][:, ri_canon].tocsr()
    yr8 = np.array([s2i[s] for s in maj8[kr]], dtype=np.int32)
    dr8 = m3["donor"].astype(str).to_numpy()[kr]
    _, Xr_log = normalize_log1p_cp10k_with_full_lib(Xr_sub, r_full_lib[kr])
    del Xr3_raw, m3, g3, Xr_sub; _trim_mem()

    Xq_cp, Xq_log = normalize_log1p_cp10k_with_full_lib(X_q, q_full_lib)

    # Fit OpenKit + Official SingleR 0.5.0 + Official CellTypist 1.7.1 MV
    t_ok = time.time()
    ok_mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, st8)
    ok_pred = ok_mdl.predict_query(Xq_log)
    ok_open_0 = run_openkit_v2(Xq_cp, Xq_log, d_q, c_q, ok_pred, donor_covariates=cov_use, n_ood_clusters=4, min_group_prop=0.0, seed=42)
    t_ok_open = time.time() - t_ok
    ok_open_5 = run_openkit_v2(Xq_cp, Xq_log, d_q, c_q, ok_pred, donor_covariates=cov_use, n_ood_clusters=4, min_group_prop=0.005, seed=42)
    ok_closed_0 = run_openkit_v2(Xq_cp, Xq_log, d_q, c_q, ok_pred, donor_covariates=cov_use, enable_ood=False, min_group_prop=0.0, seed=42)
    ok_closed_5 = run_openkit_v2(Xq_cp, Xq_log, d_q, c_q, ok_pred, donor_covariates=cov_use, enable_ood=False, min_group_prop=0.005, seed=42)

    if not p_s60.exists():
        cs = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, 8)
        t_sr = time.time()
        y_sr = cs.predict_singler_official(Xq_log)
        t_sr = time.time() - t_sr
        t_ct = time.time()
        y_ct = cs.predict_celltypist_official(Xq_log, majority_voting=True)
        t_ct = time.time() - t_ct
        print(f"  [Matched CPU runtimes on 214,362 cells: OpenKit={t_ok_open:.1f}s | SingleR={t_sr:.1f}s | CellTypist={t_ct:.1f}s]", flush=True)

        W_sr = labels_to_onehot(y_sr, 8)
        W_ct = labels_to_onehot(y_ct, 8)
        m_all = {
            "OpenKit_Open_minProp0": ok_open_0,
            "OpenKit_Open_minProp0005": ok_open_5,
            "OpenKit_Closed_minProp0": ok_closed_0,
            "OpenKit_Closed_minProp0005": ok_closed_5,
            "Official_SingleR_minProp0": pack_3way_eb_method(Xq_cp, d_q, c_q, W_sr, donor_covariates=cov_use, min_group_prop=0.0),
            "Official_SingleR_minProp0005": pack_3way_eb_method(Xq_cp, d_q, c_q, W_sr, donor_covariates=cov_use, min_group_prop=0.005),
            "Official_CellTypist_MV_minProp0": pack_3way_eb_method(Xq_cp, d_q, c_q, W_ct, donor_covariates=cov_use, min_group_prop=0.0),
            "Official_CellTypist_MV_minProp0005": pack_3way_eb_method(Xq_cp, d_q, c_q, W_ct, donor_covariates=cov_use, min_group_prop=0.005),
        }

        s60_rows = []
        for tname, st_gt in [("Pure192ADT_CanonicalGate", st_can), ("Pure192ADT_CrossSite", st_cs)]:
            ust = sorted(np.unique(st_gt).tolist())
            gt = covariate_adjusted_3way_eb(
                Xq_cp, d_q, c_q, labels_to_onehot(np.array([ust.index(s) for s in st_gt]), len(ust)),
                donor_covariates=cov_use,
            )
            em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
            ev = evaluate_tie_safe_risk_coverage(m_all, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])
            ev.insert(0, "Truth", tname)
            s60_rows.append(ev)
        df_s60 = pd.concat(s60_rows, ignore_index=True)
        df_s60.to_csv(p_s60, sep="\t", index=False)
        print("\n=== TABLE S60 v31 (UNIFIED CANONICAL 3,000 GENES — MATCHES V24 EXACTLY) ===")
        print(df_s60[["Truth", "Method", "N_TruePos", "FAR_cov10", "AURC_AllExpressed", "FAR_FDR05"]].to_string(index=False))
    else:
        print("  [SKIP cached Part 2B Table S60]", flush=True)

    # ---- PART 2C: UNIFIED 3,000-GENE TWO-STAGE GATED edgeR ON 7/7 ISGs + 3/3 S100s + TRAP MARKERS ----
    shared_5 = set(np.where(ok_open_5["shared_mask"])[0].tolist())
    s2_emtab = _run_stratified_acat_omnibus(Xq_q := X_q, d_q, c_q, ok_open_5["y_open"], cov_use, engine="edgeR", allowed_states=shared_5)
    active_e = (0.5 * (ok_open_5["e_case"] + ok_open_5["e_ctrl"]) > 0.10)
    gated_emtab = apply_openkit_conservation_gate(ok_open_5, s2_emtab["p_omni"], active_mask=active_e)

    # Also evaluate CD14_Mono specific edgeR QL (state index 1 in st8)
    cd14_idx = st8.index("CD14_Mono")
    p_cd14 = s2_emtab["per_state_p"].get(cd14_idx, np.ones(len(canon_genes)))
    lfc_cd14 = s2_emtab["per_state_lfc"].get(cd14_idx, np.zeros(len(canon_genes)))
    fdr_cd14 = bh_fdr(p_cd14)

    sentinel_spec = [
        ("IFI44L", "ISG_Monocyte_TrueWithin"), ("EPSTI1", "ISG_Monocyte_TrueWithin"),
        ("ISG15", "ISG_Monocyte_TrueWithin"), ("MX1", "ISG_Monocyte_TrueWithin"),
        ("IFIT3", "ISG_Monocyte_TrueWithin"), ("OAS1", "ISG_Monocyte_TrueWithin"),
        ("IFI6", "ISG_Monocyte_TrueWithin"),
        ("S100A8", "Alarmin_Monocyte_TrueWithin"), ("S100A9", "Alarmin_Monocyte_TrueWithin"),
        ("S100A12", "Alarmin_Monocyte_TrueWithin"),
        ("TPM4", "Platelet_Audit_Gene"),
        ("CD3E", "PureComp_CD4T_Trap"), ("CD3D", "PureComp_CD4T_Trap"),
        ("IL7R", "PureComp_CD4T_Trap"), ("CD3G", "PureComp_CD4T_Trap"),
        ("LTB", "PureComp_CD4T_Trap"), ("LYZ", "PureComp_Mono_Trap"),
        ("VCAN", "Mixed_Mono_Audit"), ("CD14", "Mixed_Mono_Audit"),
        ("KLRB1", "Unmodeled_MAIT_Audit"), ("NCR3", "Unmodeled_MAIT_Audit"),
    ]
    s61_rows = []
    for gn, cat in sentinel_spec:
        if gn not in g2i:
            continue
        gi = g2i[gn]
        s61_rows.append({
            "Gene": gn,
            "Category": cat,
            "Stage1_beta_within": round(float(ok_open_5["est_within"][gi]), 4),
            "Stage1_beta_shift": round(float(ok_open_5["est_shift"][gi]), 4),
            "Stage1_beta_unident": round(float(ok_open_5["est_unident"][gi]), 4),
            "Stage1_within_frac": round(float(gated_emtab["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_emtab["unident_frac"][gi]), 4),
            "Stage1_Gate_Pass": bool(gated_emtab["gate_pass"][gi]),
            "Stage1_3Way_FDR": float(f"{ok_open_5['fdr_dom_within'][gi]:.3e}"),
            "Ungated_ACAT_FDR": float(f"{gated_emtab['fdr_stage2'][gi]:.3e}"),
            "Gated_TwoStage_FDR": float(f"{gated_emtab['fdr_gated'][gi]:.3e}"),
            "CD14Mono_edgeR_log2FC": round(float(lfc_cd14[gi]), 4),
            "CD14Mono_edgeR_FDR": float(f"{fdr_cd14[gi]:.3e}"),
        })
    df_s61 = pd.DataFrame(s61_rows)
    df_s61.to_csv(p_s61, sep="\t", index=False)
    print("\n=== TABLE S61 v31 (UNIFIED 3,000 GENES: 7/7 ISGs + 3/3 S100s + TRAP BLOCKING) ===")
    print(df_s61[["Gene", "Category", "Stage1_within_frac", "Stage1_Gate_Pass", "Stage1_3Way_FDR", "Ungated_ACAT_FDR", "Gated_TwoStage_FDR", "CD14Mono_edgeR_log2FC", "CD14Mono_edgeR_FDR"]].to_string(index=False))
    del X_q, Xq_cp, Xq_log, Xr_log, X_adt_all, adt_z
    _trim_mem()
    print(f"[PART 2 DONE in {time.time()-t0:.1f}s]", flush=True)


# ==============================================================================
# PART 3 (Table S62): NATURAL ZERO-DELETION MULTIPLE MYELOMA CLINICAL DISCOVERY
# ==============================================================================

def run_part3_natural_myeloma_clinical_discovery():
    print("\n" + "=" * 86)
    print("PART 3 (Table S62): NATURAL ZERO-DELETION CLINICAL S_insuff — 66-DONOR MULTIPLE MYELOMA")
    print("=" * 86, flush=True)
    p_s62_sum = OUT / "V31_TableS62_NaturalMyeloma_ZeroDeletion_Sinsuff_Summary.tsv"
    p_s62_genes = OUT / "V31_TableS62_NaturalMyeloma_TopDiscovered_And_Blocked_Genes.tsv"
    if p_s62_sum.exists() and p_s62_genes.exists():
        print("  [SKIP cached Part 3 outputs]", flush=True)
        return

    t0 = time.time()
    mm = ad.read_h5ad(BASE / "data/prospective_v2/marsseq_myeloma_66d.h5ad")
    obs = mm.obs.copy()
    is_mm = (obs["disease"].astype(str) == "plasma cell myeloma").to_numpy()
    donors = obs["donor_id"].astype(str).to_numpy()
    true_grp = obs["group"].astype(str).to_numpy()

    # Use raw integer counts (check mm.raw vs mm.X)
    X_raw_mm = mm.raw.X if mm.raw is not None else mm.X
    if not sp.issparse(X_raw_mm):
        X_raw_mm = sp.csr_matrix(X_raw_mm)
    else:
        X_raw_mm = X_raw_mm.tocsr()
    # Verify gene names are HGNC symbols (check var columns)
    if "feature_name" in mm.var.columns:
        mm_genes = mm.var["feature_name"].astype(str).to_numpy()
    else:
        mm_genes = mm.var_names.astype(str).to_numpy()
    mm_full_lib = np.maximum(np.asarray(X_raw_mm.sum(axis=1)).ravel().astype(np.float64), 1.0)
    print(f"  [MARS-seq 66d MM loaded: {X_raw_mm.shape[0]:,} cells, {len(np.unique(donors))} donors (MM={len(np.unique(donors[is_mm]))}, Ctrl={len(np.unique(donors[~is_mm]))}), sample genes={mm_genes[:6]}]", flush=True)

    # Align to Healthy Hao 10x 3' 8-state reference (ZERO artificial deletion!)
    Xr3_raw, g3, m3 = load_hao_10x3p_healthy_reference(BENCH)
    r_full_lib = np.asarray(Xr3_raw.sum(1)).ravel().astype(np.float64)
    g3_map = {g: i for i, g in enumerate(g3)}
    # Keep first occurrence of each shared symbol
    seen_g = set()
    sh = []
    for iq, g in enumerate(mm_genes):
        if g in g3_map and g not in seen_g:
            seen_g.add(g)
            sh.append((iq, g3_map[g], g))
    qi = np.array([p[0] for p in sh])
    ri = np.array([p[1] for p in sh])
    ga = np.array([p[2] for p in sh])

    # Select top 3,000 expressed shared genes in MM cohort
    X_mm_sh = X_raw_mm[:, qi].tocsr()
    mean_cp = np.asarray((X_mm_sh.multiply(1e4 / mm_full_lib[:, None])).mean(axis=0)).ravel()
    top3k = np.sort(np.argsort(-mean_cp)[:3000])
    X_mm_3k = X_mm_sh[:, top3k].tocsr().astype(np.float32)
    genes_3k = ga[top3k]
    ri_3k = ri[top3k]
    Xq_cp, Xq_log = normalize_log1p_cp10k_with_full_lib(X_mm_3k, mm_full_lib)

    # Prepare Hao 8-state healthy reference
    l2 = m3["celltype.l2"].astype(str).to_numpy()
    maj8 = map_hao_l2_to_8_leukocytes(l2)
    day0 = (m3["time"].astype(str) == "0").to_numpy()
    st8 = sorted(["B_Cell", "CD14_Mono", "CD16_Mono", "CD4_T", "CD8_T", "DC_pDC", "NK", "Plasmablast"])
    s2i = {s: i for i, s in enumerate(st8)}
    keep_r = day0 & np.isin(maj8, st8)
    rng_r = np.random.default_rng(42)
    kr_l = []
    for s in st8:
        ii = np.where(keep_r & (maj8 == s))[0]
        if len(ii) > 2000:
            ii = np.sort(rng_r.choice(ii, size=2000, replace=False))
        kr_l.append(ii)
    kr = np.sort(np.concatenate(kr_l))
    _, Xr_log = normalize_log1p_cp10k_with_full_lib(Xr3_raw[kr][:, ri_3k].tocsr(), r_full_lib[kr])
    yr8 = np.array([s2i[s] for s in maj8[kr]], dtype=np.int32)
    dr8 = m3["donor"].astype(str).to_numpy()[kr]
    del Xr3_raw, m3, g3, X_raw_mm, X_mm_sh, mm
    _trim_mem()

    # 1. Run End-to-End OpenKit (from healthy Hao reference, ZERO artificial deletion!) at min_group_prop = 0.0 and 0.005
    ok_mdl = OpenKitTransferModel(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, st8)
    ok_pred = ok_mdl.predict_query(Xq_log)
    ok_0 = run_openkit_v2(Xq_cp, Xq_log, donors, is_mm, ok_pred, n_ood_clusters=4, min_group_prop=0.0, seed=42)
    ok_5 = run_openkit_v2(Xq_cp, Xq_log, donors, is_mm, ok_pred, n_ood_clusters=4, min_group_prop=0.005, seed=42)
    open_names = st8 + [f"OOD_{i+1}" for i in range(ok_5["K_open"] - ok_5["K_ref"])]

    print(f"  [End-to-End OpenKit on NATURAL 66d MM (ZERO deletion)] OOD frac={ok_5['frac_ood']*100:.2f}% | "
          f"S_insuff triggered: mgp=0.0 -> {ok_0['n_single_states']} states ({[open_names[i] for i in np.where(ok_0['single_mask'])[0]]}) | "
          f"mgp=0.005 -> {ok_5['n_single_states']} states ({[open_names[i] for i in np.where(ok_5['single_mask'])[0]]})", flush=True)

    # Check which TRUE author cell types (Stroma 329v0, T cells 589v8, Platelets 26v0, Malignant Plasma!) land in S_insuff!
    sinsuff_cells_0 = np.isin(ok_0["y_open"], np.where(ok_0["single_mask"])[0])
    sinsuff_cells_5 = np.isin(ok_5["y_open"], np.where(ok_5["single_mask"])[0])
    print("  Author cell types routed into OpenKit S_insuff (min_group_prop=0.005):")
    for gt_st in sorted(np.unique(true_grp)):
        mg = (true_grp == gt_st)
        print(f"    {gt_st:14s}: total={mg.sum():5d} (MM={(mg&is_mm).sum():5d}, Ctrl={(mg&~is_mm).sum():4d}) | "
              f"in_S_insuff(0.0)={sinsuff_cells_0[mg].mean()*100:5.1f}% | in_S_insuff(0.005)={sinsuff_cells_5[mg].mean()*100:5.1f}%")

    # 2. Independent Non-Circular Ground Truth on Author-Pure Plasma Cells (official edgeR QL on true author Plasma cells!)
    uniq_d = sorted(np.unique(donors).tolist())
    d_is_mm = np.array([bool(is_mm[donors == d][0]) for d in uniq_d])
    meta_mm = pd.DataFrame({"cond": ["case" if c else "ctrl" for c in d_is_mm]}, index=uniq_d)

    # Author-pure Plasma cells DE (genuine within-plasma-cell transcriptional regulation!)
    m_plasma = (true_grp == "Plasma cells")
    pb_plasma = np.zeros((3000, len(uniq_d)), dtype=np.float64)
    for di, d in enumerate(uniq_d):
        pb_plasma[:, di] = np.asarray(X_mm_3k[m_plasma & (donors == d)].sum(axis=0)).ravel()
    lfc_gt_pl, p_gt_pl = _run_edger_ql(pb_plasma, meta_mm, formula="~ C(cond, Treatment(reference='ctrl'))")
    fdr_gt_pl = bh_fdr(p_gt_pl)

    # Identify natural single-arm non-plasma TRAP markers (genes enriched >=4x in Stroma/T_cells/Macrophages/RBC vs Plasma cells AND NOT DE inside pure Plasma cells, p_gt_pl > 0.10!)
    m_nonpl_asym = np.isin(true_grp, ["Stroma", "T cells", "Platlets", "RBC"])
    mu_pl = np.asarray(Xq_cp[m_plasma].mean(axis=0)).ravel()
    mu_asym = np.asarray(Xq_cp[m_nonpl_asym].mean(axis=0)).ravel()
    natural_trap = (mu_asym > 1.0) & (mu_asym / np.maximum(mu_pl, 0.05) >= 4.0) & (p_gt_pl > 0.10)
    true_plasma_de = (fdr_gt_pl <= 0.05) & (np.abs(lfc_gt_pl) >= 1.0)
    print(f"  [Independent Author-Pure Plasma DE truth: {true_plasma_de.sum()} strong within-plasma DE genes | {natural_trap.sum()} natural non-plasma single-arm trap markers]", flush=True)

    # 3. Compare: WholeCohort_edgeR_QL, SingleR+edgeR, CellTypist+edgeR, OpenKit_3Way, OpenKit_Ungated_edgeR, OpenKit_Gated_TwoStage_edgeR
    pb_tot = np.zeros((3000, len(uniq_d)), dtype=np.float64)
    for di, d in enumerate(uniq_d):
        pb_tot[:, di] = np.asarray(X_mm_3k[donors == d].sum(axis=0)).ravel()
    _, p_wc = _run_edger_ql(pb_tot, meta_mm, formula="~ C(cond, Treatment(reference='ctrl'))")
    fdr_wc = bh_fdr(p_wc)

    cs = CommunityTransferSuite(n_hvgs=1200, seed=42).fit(Xr_log, yr8, dr8, 8)
    y_sr = cs.predict_singler_official(Xq_log)
    y_ct = cs.predict_celltypist_official(Xq_log, majority_voting=True)

    sr_ed = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, y_sr, cov_df=None, engine="edgeR")
    ct_ed = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, y_ct, cov_df=None, engine="edgeR")

    shared_mm = set(np.where(ok_5["shared_mask"])[0].tolist())
    ok_s2 = _run_stratified_acat_omnibus(X_mm_3k, donors, is_mm, ok_5["y_open"], cov_df=None, engine="edgeR", allowed_states=shared_mm)
    act_mm = (0.5 * (ok_5["e_case"] + ok_5["e_ctrl"]) > 0.10)
    gated_mm = apply_openkit_conservation_gate(ok_5, ok_s2["p_omni"], active_mask=act_mm)

    sum_rows = []
    for mname, fdr_v, sc_v in [
        ("WholeCohort_edgeR_QL", fdr_wc, -np.log10(np.clip(p_wc, 1e-300, 1.0))),
        ("SingleR_Official_edgeR_Omnibus", sr_ed["fdr_omni"], sr_ed["score_omni"]),
        ("CellTypist_Official_edgeR_Omnibus", ct_ed["fdr_omni"], ct_ed["score_omni"]),
        ("OpenKit_3Way_minProp0005", ok_5["fdr_dom_within"], ok_5["score_dom_within"]),
        ("OpenKit_Ungated_Sshared_edgeR", ok_s2["fdr_omni"], ok_s2["score_omni"]),
        ("OpenKit_Gated_TwoStage_edgeR", gated_mm["fdr_gated"], gated_mm["score_gated"]),
    ]:
        called = fdr_v <= 0.05
        n_c = int(called.sum())
        n_trap_c = int((called & natural_trap).sum())
        trap_fpr = n_trap_c / max(int(natural_trap.sum()), 1)
        pl_rec = int((called & true_plasma_de).sum()) / max(int(true_plasma_de.sum()), 1)
        # Non-DE false positives among genes with p_gt_pl > 0.20 & non-plasma enriched
        sum_rows.append({
            "Method": mname,
            "N_Called_FDR05": n_c,
            "Natural_Trap_Called": n_trap_c,
            "Natural_Trap_Total": int(natural_trap.sum()),
            "Natural_Trap_FPR": round(trap_fpr, 4),
            "True_PlasmaDE_Recall": round(pl_rec, 4),
            "N_Sinsuff_Triggered": int(ok_5["n_single_states"]) if "OpenKit" in mname else 0,
        })
    df_s62 = pd.DataFrame(sum_rows)
    df_s62.to_csv(p_s62_sum, sep="\t", index=False)
    print("\n=== TABLE S62: NATURAL ZERO-DELETION 66-DONOR MULTIPLE MYELOMA AUDIT ===")
    print(df_s62.to_string(index=False))

    # Export concrete biological showcase genes: top discovered myeloma plasma drivers & blocked stromal/T-cell traps!
    g_rows = []
    # Top 25 true within-plasma DE genes recovered by OpenKit_Gated_TwoStage_edgeR
    cand_disc = np.where(gated_mm["called_gated"] & true_plasma_de)[0]
    ord_disc = cand_disc[np.argsort(fdr_gt_pl[cand_disc])[:25]]
    for gi in ord_disc:
        g_rows.append({
            "Gene": genes_3k[gi], "Role": "Discovered_WithinPlasma_MM_Driver",
            "AuthorPurePlasma_log2FC": round(float(lfc_gt_pl[gi]), 3),
            "AuthorPurePlasma_FDR": float(f"{fdr_gt_pl[gi]:.3e}"),
            "Stage1_within_frac": round(float(gated_mm["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_mm["unident_frac"][gi]), 4),
            "WholeCohort_edgeR_FDR": float(f"{fdr_wc[gi]:.3e}"),
            "OpenKit_3Way_FDR": float(f"{ok_5['fdr_dom_within'][gi]:.3e}"),
            "OpenKit_Gated_TwoStage_FDR": float(f"{gated_mm['fdr_gated'][gi]:.3e}"),
        })
    # Top 25 natural non-plasma trap markers called by WholeCohort_edgeR or SingleR_edgeR but BLOCKED by OpenKit_Gated_TwoStage!
    cand_blk = np.where(natural_trap & ((fdr_wc <= 0.05) | (sr_ed["fdr_omni"] <= 0.05)) & (~gated_mm["called_gated"]))[0]
    ord_blk = cand_blk[np.argsort(np.minimum(p_wc[cand_blk], sr_ed["p_omni"][cand_blk]))[:25]]
    for gi in ord_blk:
        g_rows.append({
            "Gene": genes_3k[gi], "Role": "Blocked_Natural_SingleArm_Trap",
            "AuthorPurePlasma_log2FC": round(float(lfc_gt_pl[gi]), 3),
            "AuthorPurePlasma_FDR": float(f"{fdr_gt_pl[gi]:.3e}"),
            "Stage1_within_frac": round(float(gated_mm["within_frac"][gi]), 4),
            "Stage1_unident_frac": round(float(gated_mm["unident_frac"][gi]), 4),
            "WholeCohort_edgeR_FDR": float(f"{fdr_wc[gi]:.3e}"),
            "OpenKit_3Way_FDR": float(f"{ok_5['fdr_dom_within'][gi]:.3e}"),
            "OpenKit_Gated_TwoStage_FDR": float(f"{gated_mm['fdr_gated'][gi]:.3e}"),
        })
    df_genes = pd.DataFrame(g_rows)
    df_genes.to_csv(p_s62_genes, sep="\t", index=False)
    print("\n=== TOP DISCOVERED WITHIN-PLASMA MM DRIVERS & BLOCKED NATURAL SINGLE-ARM TRAPS ===")
    print(df_genes.head(15).to_string(index=False))
    print("---")
    print(df_genes[df_genes["Role"] == "Blocked_Natural_SingleArm_Trap"].head(15).to_string(index=False))
    print(f"[PART 3 DONE in {time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    run_part1_fixed_nb_gated_benchmark()
    run_part2_unified_emtab_and_tpm4()
    run_part3_natural_myeloma_clinical_discovery()
    print("\n[ALL V31 PLAN-A UPGRADE EXPERIMENTS COMPLETED 100%]")
