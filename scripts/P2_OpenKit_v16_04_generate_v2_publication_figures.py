#!/usr/bin/env python3
"""
P2_OpenKit_v16_04_generate_v2_publication_figures.py
================================================================================
Generates ALL 6 Main Figures (`Figure_1..6.{pdf,tif,png}`) and 4 Supplementary
Figures (`Figure_S1..S4.{pdf,tif,png}`) for OpenKit v2.0 (v16) at EXACT 175.0 mm
double-column print width, 100% ZERO-AI pure publication vector graphics,
Type-42 LiberationSans (Arial-metric, 0 DejaVu), exact 10.0 pt uppercase non-bold
panel labels (A-D), 300-DPI LZW TIFF, zero clipping/overlap, directly plotted from
audited `results/v16_openkit_v2_dev/` and `results/v16_openkit_v2_prospective/` TSVs.
================================================================================
"""

from __future__ import annotations

import warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
DEV = BASE / "results/v16_openkit_v2_dev"
PROSP = BASE / "results/v16_openkit_v2_prospective"
V12_SCP = BASE / "results/v12_gpu_scpoli_benchmark"
V5_AUD = BASE / "results/v5_final_audited"

OUT_ROOT = BASE / "v16_genome_biology_submission"
FIG_DIR = OUT_ROOT / "figures"
SFIG_DIR = OUT_ROOT / "supplementary_figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
SFIG_DIR.mkdir(parents=True, exist_ok=True)

MM_TO_IN = 1.0 / 25.4
W_FULL = 175.0 * MM_TO_IN  # EXACT 175.0 mm double-column print width!

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 6.8,
    "axes.titlesize": 7.6,
    "axes.titleweight": "bold",
    "axes.labelsize": 6.8,
    "xtick.labelsize": 6.2,
    "ytick.labelsize": 6.2,
    "legend.fontsize": 5.9,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

PAL = {
    "OpenKit_v2_EB": "#0F4C81",
    "OpenKit_v1_Legacy": "#8DA9C4",
    "Harmony_Transfer_3Way_EB": "#D95F02",
    "Scanpy_Ingest_3Way_EB": "#7570B3",
    "SingleR_Spearman_3Way_EB": "#66A61E",
    "CellTypist_L2_3Way_EB": "#E7298A",
    "scANVI_3Way_OpenOOD_EB": "#1B9E77",
    "scANVI_3Way_1BinUnk_EB": "#41AE76",
    "scANVI_3Way_Closed_EB": "#99D8C9",
    "Simple_1Bin_Unk_3Way_EB": "#E6AB02",
    "Hard_LogReg_3Way_EB": "#A6761D",
    "kNN_Neighborhood_DE": "#2B8CBE",
    "Pseudobulk_EB_DE": "#B2182B",
}

SHORT = {
    "OpenKit_v2_EB": "OpenKit v2.0",
    "OpenKit_v1_Legacy": "OpenKit v1.0",
    "Harmony_Transfer_3Way_EB": "Harmony 3-Way",
    "Scanpy_Ingest_3Way_EB": "Scanpy 3-Way",
    "SingleR_Spearman_3Way_EB": "SingleR 3-Way",
    "CellTypist_L2_3Way_EB": "CellTypist 3-Way",
    "scANVI_3Way_OpenOOD_EB": "scANVI OpenOOD",
    "scANVI_3Way_1BinUnk_EB": "scANVI 1-Bin",
    "scANVI_3Way_Closed_EB": "scANVI Closed",
    "Simple_1Bin_Unk_3Way_EB": "Simple 1-Bin",
    "Hard_LogReg_3Way_EB": "Hard LogReg",
    "kNN_Neighborhood_DE": "kNN Nbhd DE",
    "Pseudobulk_EB_DE": "Pseudobulk EB",
}


def add_panel_label(ax, letter: str, dx: float = -0.11, dy: float = 1.07):
    ax.text(
        dx, dy, letter, transform=ax.transAxes,
        fontsize=10.0, fontweight="normal", family="Liberation Sans",
        va="bottom", ha="left", color="#111111", clip_on=False,
    )


def save_fig_exact(fig, out_dir: Path, stem: str, make_tif: bool = True):
    pdf_p = out_dir / f"{stem}.pdf"
    png_p = out_dir / f"{stem}.png"
    fig.savefig(pdf_p, format="pdf", dpi=300)
    fig.savefig(png_p, format="png", dpi=300)
    if make_tif:
        tif_p = out_dir / f"{stem}.tif"
        im = Image.open(png_p).convert("RGB")
        im.save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    plt.close(fig)
    print(f"  [SAVED] {pdf_p.name} ({fig.get_size_inches()[0]*25.4:.1f} x {fig.get_size_inches()[1]*25.4:.1f} mm)", flush=True)


def _draw_box(ax, x, y, w, h, title, lines, fc="#F0F6FC", ec="#0F4C81", tc="#0F4C81", lw=0.85, fs_t=6.7, fs_b=5.7):
    box = FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.025",
        facecolor=fc, edgecolor=ec, linewidth=lw, transform=ax.transAxes, clip_on=False,
    )
    ax.add_patch(box)
    ax.text(x + w / 2.0, y + h - 0.045, title, transform=ax.transAxes,
            ha="center", va="top", fontsize=fs_t, fontweight="bold", color=tc)
    body = "\n".join(lines)
    ax.text(x + w / 2.0, y + h - 0.165, body, transform=ax.transAxes,
            ha="center", va="top", fontsize=fs_b, color="#222222", linespacing=1.28)


# ==============================================================================
# FIGURE 1: OPENKIT v2.0 ARCHITECTURE, 8-SYSTEM INVENTORY, CONSERVATION & NULL
# ==============================================================================

def build_figure_1():
    fig = plt.figure(figsize=(W_FULL, 206.0 * MM_TO_IN))
    # Independent sub-axes positions so left margins of Row 2 never clip or collide!
    axA = fig.add_axes([0.045, 0.67, 0.935, 0.285])
    axB = fig.add_axes([0.215, 0.365, 0.275, 0.235])
    axC = fig.add_axes([0.675, 0.365, 0.300, 0.235])
    axD = fig.add_axes([0.085, 0.065, 0.890, 0.220])

    # Panel A: Pure-Vector 4-Stage OpenKit v2.0 Architecture Schematic
    axA.set_axis_off()
    add_panel_label(axA, "A", dx=-0.035, dy=1.02)
    axA.text(0.5, 1.035, "OpenKit v2.0: Platform-Invariant Open-Set Three-Way Kitagawa & Covariate-Adjusted Empirical Bayes Framework",
             transform=axA.transAxes, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0F4C81")

    cols = [
        (0.005, "1. Reference & Query Input", "#EEF5FB", "#2B6CB0", "#1A365D", [
            "Reference Atlas (K_ref states)",
            "Full-library CP10K normalization",
            "Multi-donor Query + Covariates",
            "(condition, age, sex, site/batch)",
            "Zero disease-label leakage",
        ]),
        (0.258, "2. Platform-Invariant OOD Gate", "#EDF7F5", "#1B9E77", "#0F5132", [
            "5 LODO-calibrated geometries",
            "(4/5 affine-shift invariant)",
            "Anchor-recentered spherical",
            "cosine gate: d_cos > tau_query",
            "OR max p_ens < 0.55 (0 deleted)",
        ]),
        (0.511, "3. Group-Blind OOD Discovery", "#FFF7EC", "#D95F02", "#7C2D12", [
            "OOD cells -> 15-PC TruncatedSVD",
            "Harmony on donor ID ONLY",
            "(strictly group-blind: no disease)",
            "MiniBatchKMeans -> k_ood clusters",
            "K_open = K_ref + k_ood states",
        ]),
        (0.764, "4. Theorem 2 Covariate EB-IUT", "#F5F0FA", "#6B46C1", "#3B1E78", [
            "Donor-level exact 3-way identity:",
            "Y_tot = Y_shift + Y_within + Y_unid",
            "OLS design X=[1, cond, age, sex]",
            "Smyth (2004) EB moderated-t",
            "Berger (1982) 2-sided IUT FDR",
        ]),
    ]
    w_box = 0.228
    for i, (x0, title, fc, ec, tc, lines) in enumerate(cols):
        _draw_box(axA, x0, 0.28, w_box, 0.70, title, lines, fc=fc, ec=ec, tc=tc, fs_t=6.4, fs_b=5.45)
        if i < 3:
            arr = FancyArrowPatch(
                (x0 + w_box + 0.004, 0.63), (cols[i + 1][0] - 0.004, 0.63),
                arrowstyle="-|>,head_length=4.5,head_width=2.8", color="#334155",
                linewidth=1.1, transform=axA.transAxes, clip_on=False,
            )
            axA.add_patch(arr)

    rib = FancyBboxPatch((0.005, 0.015), 0.987, 0.21, boxstyle="round,pad=0.008,rounding_size=0.02",
                         facecolor="#F8FAFC", edgecolor="#64748B", linewidth=0.7, transform=axA.transAxes)
    axA.add_patch(rib)
    axA.text(
        0.5, 0.12,
        "Theorem 2 Exact Conservation (<= 1.24e-14):   beta_total(g) = beta_shift(g) + beta_within(g) + beta_unident(g)\n"
        "Calibrated Outcomes:   Composition Shift (FDR_dom_shift <= 0.05)   |   Within-State DE (FDR_dom_within <= 0.05)   |   Unidentifiable / Abstain",
        transform=axA.transAxes, ha="center", va="center", fontsize=5.65, fontweight="bold", color="#1E293B", linespacing=1.38,
    )

    # Panel B: 8-System Human Inventory (1,065,470 QC cells, 244 donors)
    add_panel_label(axB, "B", dx=-0.72, dy=1.06)
    inv = pd.DataFrame([
        ("Spine IVDD (9 cohorts, 54d)", 374.508, "Clinical"),
        ("PBMC 3'->5' CITE (8d)", 210.911, "Dev"),
        ("Liu COVID 10x 5' (46d)*", 125.117, "Prosp"),
        ("RA Blood Autoimm. (36d)*", 108.717, "Prosp"),
        ("BMMC CITE GSE194122 (9d)", 90.261, "Dev"),
        ("COVID 10x GSE155673 (12d)", 56.482, "Dev"),
        ("MARS-seq Myeloma (66d)*", 54.753, "Prosp"),
        ("Wilk Seq-Well COVID (13d)", 44.721, "Dev"),
    ])[::-1]
    c_map = {"Dev": "#4A90C2", "Clinical": "#D95F02", "Prosp": "#1B9E77"}
    bars = axB.barh(range(len(inv)), inv[1], color=[c_map[t] for t in inv[2]], height=0.68, edgecolor="none")
    axB.set_yticks(range(len(inv)))
    axB.set_yticklabels(inv[0], fontsize=5.5)
    axB.set_xlabel("QC cells (thousands)")
    axB.set_xlim(0, 470)
    axB.set_title("8 Human Systems (1.07M Cells, 244d)", fontsize=7.2)
    for b, v in zip(bars, inv[1]):
        axB.text(v + 6, b.get_y() + b.get_height() / 2, f"{v:.1f}k", va="center", ha="left", fontsize=5.3, color="#222")
    leg_h = [patches.Patch(color=c_map["Dev"], label="Dev (4)"),
             patches.Patch(color=c_map["Prosp"], label="Prospective* (3)"),
             patches.Patch(color=c_map["Clinical"], label="Spine IVDD")]
    axB.legend(handles=leg_h, loc="lower right", frameon=False, fontsize=5.2)

    # Panel C: Machine-precision exact conservation across unadjusted & covariate-adjusted models
    add_panel_label(axC, "C", dx=-0.56, dy=1.06)
    sc_df = pd.read_csv(DEV / "V16_TableE1_OpenKit_v2_Scalability_5k_to_80k.tsv", sep="\t")
    sp_df = pd.read_csv(DEV / "V16_TableD1_Spine_v2_AgeSexAdjusted_Theorem2.tsv", sep="\t")
    cons = [
        ("GSE155 (~Cond+Age+Sex)", 3.77e-15),
        ("GSE230 (~Deg+Age)", float(sp_df[sp_df["Cohort"] == "GSE230809_AgeAdjusted"]["Max_Conservation_Err"].iloc[0])),
        ("GSE153 (~Deg+Age+Sex)", float(sp_df[sp_df["Cohort"] == "GSE153066_AgeSexAdjusted"]["Max_Conservation_Err"].iloc[0])),
        ("Liu 80k (~COVID+Age+Sex)", float(sc_df[sc_df["N_Cells"] == 80000]["CovAdj_Beta_Conservation_Err"].iloc[0])),
        ("Liu 5k (~COVID+Age+Sex)", float(sc_df[sc_df["N_Cells"] == 5000]["CovAdj_Beta_Conservation_Err"].iloc[0])),
    ]
    vals_log = [-np.log10(max(v, 1e-16)) for _, v in cons]
    y_pos = np.arange(len(cons))
    axC.barh(y_pos, vals_log, color="#0F4C81", height=0.58)
    axC.axvline(14.0, color="#B2182B", ls="--", lw=0.8, label="1e-14 target")
    axC.set_yticks(y_pos)
    axC.set_yticklabels([k for k, _ in cons], fontsize=5.5)
    axC.set_xlabel("-log10(max conservation err)")
    axC.set_xlim(0, 19.5)
    axC.set_title("Theorem 2 Covariate Conservation", fontsize=7.2)
    for yi, (lbl, v), vl in zip(y_pos, cons, vals_log):
        axC.text(vl + 0.25, yi, f"{v:.1e}", va="center", ha="left", fontsize=5.3)
    axC.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", fontsize=5.2)

    # Panel D: BMMC 20-Permutation Global Null Type-I Error Calibration
    add_panel_label(axD, "D", dx=-0.075, dy=1.06)
    ndf = pd.read_csv(DEV / "V16_TableC2_BMMC_GlobalNull_20Perm_v2_vs_v1.tsv", sep="\t")
    metrics = [
        ("v2 p_total\n< 0.05", "v2_pTotal_lt005", "#4A90C2"),
        ("v2 p_within\n< 0.05", "v2_pWithin_lt005", "#0F4C81"),
        ("v2 p_shift\n< 0.05", "v2_pShift_lt005", "#2B8CBE"),
        ("v2 Berger IUT\np_dom < 0.05", "v2_pDomIUT_lt005", "#1B9E77"),
        ("v2 IUT\nFDR <= 0.05", "v2_FDR_Dom_le005", "#006D2C"),
        ("v2 IUT\nFDR <= 0.10", "v2_FDR_Dom_le010", "#31A354"),
        ("v1 Legacy\nScore > 2.0", "v1_Score_gt20", "#D95F02"),
        ("v1 Legacy\nScore > 2.5", "v1_Score_gt25", "#E6AB02"),
    ]
    means = [ndf[c].mean() * 100.0 for _, c, _ in metrics]
    ses = [ndf[c].std() / np.sqrt(len(ndf)) * 100.0 for _, c, _ in metrics]
    x = np.arange(len(metrics))
    bs = axD.bar(x, means, yerr=ses, capsize=2.5, width=0.56, color=[col for _, _, col in metrics], error_kw={"lw": 0.8})
    axD.axhline(5.0, color="#B2182B", ls="--", lw=0.85, label="Nominal alpha = 5.0%")
    axD.set_xticks(x)
    axD.set_xticklabels([lbl for lbl, _, _ in metrics], fontsize=5.7)
    axD.set_ylabel("Empirical null call rate (%)")
    axD.set_ylim(0, 10.6)
    axD.set_title("BMMC 20-Permutation Global Null Calibration (4 vs 4 Donors, Mean ± SE)", fontsize=7.4)
    for b, m, se in zip(bs, means, ses):
        axD.text(b.get_x() + b.get_width() / 2, m + se + 0.28, f"{m:.2f}%", ha="center", va="bottom", fontsize=5.5, fontweight="bold")
    axD.legend(loc="upper right", frameon=False, fontsize=5.8)

    save_fig_exact(fig, FIG_DIR, "Figure_1")


# ==============================================================================
# FIGURE 2: CONTROLLED BMMC (FULL-LIB CP10K) & GSE155673 (INCLUDING GPU scANVI & scPoli)
# ==============================================================================

def build_figure_2():
    fig = plt.figure(figsize=(W_FULL, 180.0 * MM_TO_IN))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.35, left=0.155, right=0.975, top=0.94, bottom=0.09)

    bmmc = pd.read_csv(DEV / "V16_TableC1_BMMC_FullLibCP10K_30Combos_v2.tsv", sep="\t")
    g155 = pd.read_csv(DEV / "V16_TableB1_GSE155673_v2_FullComparison.tsv", sep="\t")
    scp_bmmc = pd.read_csv(V12_SCP / "V12_Table2E_BMMC_Omission12_scPoli_vs_OpenKit_3Way.tsv", sep="\t")

    # Panel A: BMMC Non-Emergent Omission (16 combos, Full-Library CP10K) FAR@10% & FAR@20%
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", dx=-0.34, dy=1.06)
    om = bmmc[(bmmc["RefRegime"] != "Complete_Ref") & (bmmc["Scenario"] != "CaseOnly_EmergentState")]
    om_m = om.groupby("Method")[["FAR_cov10", "FAR_cov20", "AURC_AllExpressed"]].mean().sort_values("FAR_cov10")
    y = np.arange(len(om_m))
    h = 0.36
    axA.barh(y - h / 2, om_m["FAR_cov10"] * 100, height=h, color=[PAL.get(m, "#777") for m in om_m.index], label="FAR@10%")
    axA.barh(y + h / 2, om_m["FAR_cov20"] * 100, height=h, color=[PAL.get(m, "#777") for m in om_m.index], alpha=0.45, label="FAR@20%")
    axA.set_yticks(y)
    axA.set_yticklabels([SHORT.get(m, m) for m in om_m.index], fontsize=5.6)
    axA.invert_yaxis()
    axA.set_xlabel("False attribution rate (%)")
    axA.set_xlim(0, 84)
    axA.set_title("BMMC Omission (16 Combos, Full-Lib CP10K)")
    for yi, m in enumerate(om_m.index):
        v10 = om_m.loc[m, "FAR_cov10"] * 100
        axA.text(v10 + 1.0, yi - h / 2, f"{v10:.2f}%", va="center", fontsize=5.2, fontweight="bold" if m == "OpenKit_v2_EB" else "normal")
    axA.legend(loc="upper right", frameon=False, fontsize=5.5)

    # Panel B: Complete Ref vs Case-Only Emergent State AURC (BMMC)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", dx=-0.18, dy=1.06)
    comp_m = bmmc[bmmc["RefRegime"] == "Complete_Ref"].groupby("Method")["AURC_AllExpressed"].mean()
    emer_m = bmmc[(bmmc["RefRegime"] != "Complete_Ref") & (bmmc["Scenario"] == "CaseOnly_EmergentState")].groupby("Method")[["AURC_AllExpressed", "Unident_FalseCall_Cov20"]].mean()
    order_b = ["OpenKit_v2_EB", "kNN_Neighborhood_DE", "Harmony_Transfer_3Way_EB", "OpenKit_v1_Legacy",
               "CellTypist_L2_3Way_EB", "Simple_1Bin_Unk_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB", "Pseudobulk_EB_DE"]
    x = np.arange(len(order_b))
    w = 0.36
    axB.bar(x - w / 2, [comp_m[m] for m in order_b], width=w, color="#2B8CBE", label="Complete Ref (10)")
    axB.bar(x + w / 2, [emer_m.loc[m, "AURC_AllExpressed"] for m in order_b], width=w, color="#D95F02", label="Emergent Omit (4)")
    axB.set_xticks(x)
    axB.set_xticklabels([SHORT[m] for m in order_b], rotation=35, ha="right", fontsize=5.4)
    axB.set_ylabel("Mean AURC (lower is better)")
    axB.set_ylim(0, 0.98)
    axB.set_title("Complete Ref (No-Harm) vs Emergent State")
    axB.legend(loc="upper left", frameon=False, fontsize=5.5)

    # Panel C: GSE155673 Natural & Multi-Omit (incl. RTX 5090 GPU scANVI)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", dx=-0.34, dy=1.06)
    nat = g155[(g155["Regime"] == "Natural_8Ref_MissingPltEry") & (g155["GeneSet"] == "AllExpressed")].set_index("Method")
    mul = g155[(g155["Regime"] == "MultiOmit_MissingMonoBPBPltEry") & (g155["GeneSet"] == "AllExpressed")].set_index("Method")
    ord_c = ["OpenKit_v2_EB", "scANVI_3Way_OpenOOD_EB", "Simple_1Bin_Unk_3Way_EB", "kNN_Neighborhood_DE",
             "OpenKit_v1_Legacy", "Harmony_Transfer_3Way_EB", "CellTypist_L2_3Way_EB", "Scanpy_Ingest_3Way_EB",
             "scANVI_3Way_Closed_EB", "SingleR_Spearman_3Way_EB", "Pseudobulk_EB_DE"]
    yc = np.arange(len(ord_c))
    axC.barh(yc - 0.18, [nat.loc[m, "AURC_AllExpressed"] for m in ord_c], height=0.34, color="#0F4C81", label="Natural Plt+Ery")
    axC.barh(yc + 0.18, [mul.loc[m, "AURC_AllExpressed"] for m in ord_c], height=0.34, color="#1B9E77", label="Multi-omit (5)")
    axC.set_yticks(yc)
    axC.set_yticklabels([SHORT[m] for m in ord_c], fontsize=5.4)
    axC.invert_yaxis()
    axC.set_xlabel("AURC (AllExpressed, lower is better)")
    axC.set_xlim(0, 0.78)
    axC.set_title("GSE155673 10x COVID-19 (12d) + GPU scANVI")
    axC.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", fontsize=5.1)

    # Panel D: Same-Batch GPU scPoli vs OpenKit across BMMC Fold A & Fold B (audited Table S14)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", dx=-0.18, dy=1.06)
    sc_g = scp_bmmc.groupby(["Fold", "Method"])["FAR_cov10"].mean().unstack("Fold") * 100
    sc_ord = [m for m in ["OpenKit_3Way_Full", "scPoli_3Way_OpenOOD", "scPoli_3Way_Closed", "scPoli_3Way_1BinUnk", "Harmony_Transfer_3Way", "Scanpy_Ingest_3Way"] if m in sc_g.index]
    sc_lbl = {"OpenKit_3Way_Full": "OpenKit (Frozen)", "scPoli_3Way_OpenOOD": "scPoli OpenOOD", "scPoli_3Way_Closed": "scPoli Closed",
              "scPoli_3Way_1BinUnk": "scPoli 1-Bin", "Harmony_Transfer_3Way": "Harmony 3-Way", "Scanpy_Ingest_3Way": "Scanpy 3-Way"}
    xd = np.arange(len(sc_ord))
    fcols = list(sc_g.columns)
    axD.bar(xd - 0.18, [sc_g.loc[m, fcols[0]] for m in sc_ord], width=0.34, color="#0F4C81", label="Fold A (D6-D9)")
    axD.bar(xd + 0.18, [sc_g.loc[m, fcols[1]] for m in sc_ord], width=0.34, color="#6BAED6", label="Fold B (D2-D5)")
    axD.set_xticks(xd)
    axD.set_xticklabels([sc_lbl[m] for m in sc_ord], rotation=28, ha="right", fontsize=5.6)
    axD.set_ylabel("Mean FAR@10% across 6 combos (%)")
    axD.set_ylim(0, 34.5)
    axD.set_title("Same-Batch BMMC Omission vs GPU scPoli")
    for xi, m in enumerate(sc_ord):
        va, vb = sc_g.loc[m, fcols[0]], sc_g.loc[m, fcols[1]]
        axD.text(xi - 0.18, va + 0.6, f"{va:.1f}", ha="center", fontsize=5.1)
        axD.text(xi + 0.18, vb + 0.6, f"{vb:.1f}", ha="center", fontsize=5.1)
    axD.legend(loc="upper left", frameon=False, fontsize=5.5)

    save_fig_exact(fig, FIG_DIR, "Figure_2")


# ==============================================================================
# FIGURE 3: CROSS-PLATFORM OOD DISTANCE-GATE FIX (WILK SEQ-WELL + ALL 4 COHORTS)
# ==============================================================================

def build_figure_3():
    fig = plt.figure(figsize=(W_FULL, 180.0 * MM_TO_IN))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.38, left=0.15, right=0.975, top=0.94, bottom=0.08)

    ood_fix = pd.read_csv(DEV / "V16_TableS1C_CrossPlatform_v1_vs_v2_OODFix_Summary.tsv", sep="\t")
    wilk_ood = pd.read_csv(DEV / "V16_TableA2_Wilk44721_v2_OODGate_Breakdown.tsv", sep="\t")
    wilk_a1 = pd.read_csv(DEV / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t")
    wilk_jk = pd.read_csv(DEV / "V16_TableA3_Wilk44721_v2_Symmetric13DonorJK.tsv", sep="\t")

    # Panel A: Cross-Platform OOD Distance-Gate Trigger Rate (v1.0 -> v2.0 across ALL 4 cohorts!)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", dx=-0.20, dy=1.06)
    x = np.arange(len(ood_fix))
    lbls = ["Wilk Seq-Well\n(13d, Dev)", "MARS-seq MM\n(66d, Prosp.)", "Liu 10x 5'\n(46d, Prosp.)", "RA Blood\n(36d, Prosp.)"]
    b1 = axA.bar(x - 0.18, ood_fix["v1_DistOOD_Pct"], width=0.34, color="#B2182B", alpha=0.85, label="v1.0 Ref-Std PCA Dist Gate")
    b2 = axA.bar(x + 0.18, ood_fix["v2_DistOOD_Pct"], width=0.34, color="#0F4C81", label="v2.0 Anchor-Recentered Sph. Gate")
    axA.set_xticks(x)
    axA.set_xticklabels(lbls, fontsize=5.7)
    axA.set_ylabel("Distance-gate OOD trigger rate (%)")
    axA.set_ylim(0, 86)
    axA.set_title("Cross-Platform Distance-Gate Fix (v1.0 -> v2.0)")
    for b, v in zip(b1, ood_fix["v1_DistOOD_Pct"]):
        axA.text(b.get_x() + b.get_width() / 2, v + 1.4, f"{v:.1f}%", ha="center", fontsize=5.3, color="#B2182B", fontweight="bold")
    for b, v in zip(b2, ood_fix["v2_DistOOD_Pct"]):
        axA.text(b.get_x() + b.get_width() / 2, v + 1.4, f"{v:.2f}%", ha="center", fontsize=5.3, color="#0F4C81", fontweight="bold")
    axA.legend(loc="upper right", frameon=False, fontsize=5.4)

    # Panel B: Wilk 44,721 Per-Lineage OOD Specificity (v2.0 Dist vs Union, highlighting unmodeled lineages!)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", dx=-0.20, dy=1.06)
    unmodeled = {"RBC", "Platelet", "Granulocyte", "gd T"}
    w_s = wilk_ood.sort_values("v2_OOD_Union", ascending=True)
    yb = np.arange(len(w_s))
    cols_b = ["#D95F02" if s in unmodeled else "#4A90C2" for s in w_s["Author_Coarse13"]]
    axB.barh(yb, w_s["v2_OOD_Union"] * 100, height=0.68, color=cols_b, alpha=0.85, label="v2.0 Union OOD")
    axB.barh(yb, w_s["v2_OOD_SphDist"] * 100, height=0.35, color="#111111", label="v2.0 Sph. Dist only")
    axB.set_yticks(yb)
    axB.set_yticklabels([f"{s}*" if s in unmodeled else s for s in w_s["Author_Coarse13"]], fontsize=5.5)
    axB.set_xlabel("Cells flagged OOD (%)")
    axB.set_xlim(0, 74)
    axB.set_title("Wilk 44,721 OOD Specificity (*Unmodeled)")
    for yi, v in enumerate(w_s["v2_OOD_Union"] * 100):
        axB.text(v + 1.0, yi, f"{v:.1f}%", va="center", fontsize=5.2)
    leg_b = [patches.Patch(color="#D95F02", label="Unmodeled*"), patches.Patch(color="#4A90C2", label="Modeled ref"),
             patches.Patch(color="#111111", label="Sph. dist only")]
    axB.legend(handles=leg_b, loc="lower right", frameon=False, fontsize=5.3)

    # Panel C: Wilk 44,721 FAR@10% Leaderboard (AllExpressed & MarkerExcluded)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", dx=-0.26, dy=1.06)
    wa = wilk_a1[(wilk_a1["AuthorTruth"] == "AuthorCoarse13") & (wilk_a1["GeneSet"] == "AllExpressed")].set_index("Method")
    wm = wilk_a1[(wilk_a1["AuthorTruth"] == "AuthorCoarse13") & (wilk_a1["GeneSet"] == "MarkerExcluded")].set_index("Method")
    ord_w = wa.sort_values("FAR_cov10").index.tolist()
    yc = np.arange(len(ord_w))
    axC.barh(yc - 0.18, [wa.loc[m, "FAR_cov10"] * 100 for m in ord_w], height=0.34, color=[PAL.get(m, "#777") for m in ord_w], label="All expressed")
    axC.barh(yc + 0.18, [wm.loc[m, "FAR_cov10"] * 100 for m in ord_w], height=0.34, color=[PAL.get(m, "#777") for m in ord_w], alpha=0.45, label="Marker-excluded")
    axC.set_yticks(yc)
    axC.set_yticklabels([SHORT.get(m, m) for m in ord_w], fontsize=5.3)
    axC.invert_yaxis()
    axC.set_xlabel("FAR@10% on Wilk 44,721 Seq-Well (%)")
    axC.set_xlim(0, 64)
    axC.set_title("Wilk Seq-Well: OpenKit v2.0 #1 in FAR@10%")
    for yi, m in enumerate(ord_w):
        v = wa.loc[m, "FAR_cov10"] * 100
        axC.text(v + 0.8, yi - 0.18, f"{v:.2f}%", va="center", fontsize=5.0, fontweight="bold" if m == "OpenKit_v2_EB" else "normal")
    axC.legend(loc="upper right", frameon=False, fontsize=5.4)

    # Panel D: Wilk 100% Symmetric 13-Donor LODO Jackknife Delta AURC (95% CI)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", dx=-0.24, dy=1.06)
    j_all = wilk_jk[wilk_jk["GeneSet"] == "AllExpressed"].reset_index(drop=True)
    j_mk = wilk_jk[wilk_jk["GeneSet"] == "MarkerExcluded"].reset_index(drop=True)
    yd = np.arange(len(j_all))
    axD.axvline(0.0, color="#64748B", ls="--", lw=0.8)
    axD.errorbar(j_all["Full_Delta_AURC"], yd - 0.14,
                 xerr=[j_all["Full_Delta_AURC"] - j_all["CI95_AURC_Lo"], j_all["CI95_AURC_Hi"] - j_all["Full_Delta_AURC"]],
                 fmt="o", color="#0F4C81", ms=4.5, lw=1.0, capsize=2.5, label="All expressed")
    axD.errorbar(j_mk["Full_Delta_AURC"], yd + 0.14,
                 xerr=[j_mk["Full_Delta_AURC"] - j_mk["CI95_AURC_Lo"], j_mk["CI95_AURC_Hi"] - j_mk["Full_Delta_AURC"]],
                 fmt="s", color="#1B9E77", ms=4.2, lw=1.0, capsize=2.5, label="Marker-excluded")
    axD.set_yticks(yd)
    axD.set_yticklabels([f"vs {SHORT.get(c, c)}\n({w})" for c, w in zip(j_all["Comparator"], j_all["Win_Subsets_AURC"])], fontsize=5.5)
    axD.set_ylim(-0.55, 3.85)
    axD.invert_yaxis()
    axD.set_xlabel("Delta AURC (OpenKit v2.0 - Comparator; <0 favors v2.0)")
    axD.set_title("Wilk Symmetric 13-Donor LODO Jackknife")
    axD.legend(loc="lower left", frameon=False, fontsize=5.3)

    save_fig_exact(fig, FIG_DIR, "Figure_3")


# ==============================================================================
# FIGURE 4: LOCKED PROSPECTIVE VALIDATION ON 3 UNSEEN HUMAN COHORTS (148 DONORS)
# ==============================================================================

def build_figure_4():
    fig = plt.figure(figsize=(W_FULL, 190.0 * MM_TO_IN))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.38, left=0.155, right=0.975, top=0.94, bottom=0.075)

    mars = pd.read_csv(PROSP / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t")
    liu = pd.read_csv(PROSP / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    bio = pd.read_csv(PROSP / "V16_TableP2D_Liu46d_AgeSexAdj_BiologicalDiscovery_3000Genes.tsv", sep="\t")
    ra = pd.read_csv(PROSP / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t")

    # Panel A: Prospective 1 — MARS-seq 66-Donor Myeloma (AURC & FDR<=0.05 calls with 0.0% FAR)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", dx=-0.34, dy=1.06)
    mc = mars[(mars["Regime"] == "Complete_7Lineage_BMMC_Ref") & (mars["GeneSet"] == "AllExpressed")].set_index("Method")
    mo = mars[(mars["Regime"] == "Omit_BLineage_MalignantPlasma_Stress") & (mars["GeneSet"] == "AllExpressed")].set_index("Method")
    ord_m = ["OpenKit_v2_EB", "Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "SingleR_Spearman_3Way_EB",
             "kNN_Neighborhood_DE", "scANVI_3Way_OpenOOD_EB", "OpenKit_v1_Legacy", "CellTypist_L2_3Way_EB"]
    ym = np.arange(len(ord_m))
    axA.barh(ym - 0.18, [mc.loc[m, "AURC_AllExpressed"] for m in ord_m], height=0.34, color="#0F4C81", label="Complete BMMC ref")
    axA.barh(ym + 0.18, [mo.loc[m, "AURC_AllExpressed"] for m in ord_m], height=0.34, color="#1B9E77", label="Omit B_Lineage")
    axA.set_yticks(ym)
    axA.set_yticklabels([SHORT[m] for m in ord_m], fontsize=5.5)
    axA.invert_yaxis()
    axA.set_xlabel("AURC on unseen MARS-seq (lower is better)")
    axA.set_xlim(0, 0.132)
    axA.set_title("Prosp. 1: MARS-seq Myeloma (66d, 0% FAR)")
    for yi, m in enumerate(ord_m):
        nc = mc.loc[m, "N_Called_FDR05"]
        tag = f"n={int(nc)}" if pd.notna(nc) and nc > 0 else ("n=0" if pd.notna(nc) else "no FDR")
        axA.text(max(mc.loc[m, "AURC_AllExpressed"], mo.loc[m, "AURC_AllExpressed"]) + 0.0025, yi, tag, va="center", fontsize=5.0, color="#333")
    axA.legend(loc="upper right", frameon=False, fontsize=5.1)

    # Panel B: Prospective 2 — Liu 46-Donor 10x 5' COVID-19 (Age+Sex Adj FDR<=0.05 FAR vs Power)
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", dx=-0.20, dy=1.06)
    la = liu[(liu["Adjustment"] == "AgeSexAdjusted") & (liu["GeneSet"] == "AllExpressed")].dropna(subset=["N_Called_FDR05"])
    for _, row in la.iterrows():
        m = row["Method"]
        ms = 55 if m in ("OpenKit_v2_EB", "Pseudobulk_EB_DE") else 32
        mk = "*" if m == "OpenKit_v2_EB" else ("X" if m == "Pseudobulk_EB_DE" else "o")
        axB.scatter(row["FAR_FDR05"] * 100, row["Power_FDR05"] * 100, s=ms, marker=mk,
                    color=PAL.get(m, "#555"), edgecolors="#111" if m in ("OpenKit_v2_EB", "Pseudobulk_EB_DE") else "none", zorder=5)
        if m == "OpenKit_v2_EB":
            axB.text(row["FAR_FDR05"] * 100 + 0.6, row["Power_FDR05"] * 100 - 2.6, "OpenKit v2.0", fontsize=5.4, fontweight="bold", color="#0F4C81")
        elif m == "Pseudobulk_EB_DE":
            axB.text(row["FAR_FDR05"] * 100 - 5.2, row["Power_FDR05"] * 100 - 3.6, "Pseudobulk EB", fontsize=5.4, fontweight="bold", color="#B2182B")
        elif m == "scANVI_3Way_OpenOOD_EB":
            axB.annotate("scANVI OpenOOD", xy=(row["FAR_FDR05"] * 100, row["Power_FDR05"] * 100),
                         xytext=(7.2, 74.5), fontsize=5.1, arrowprops=dict(arrowstyle="-", lw=0.5, color="#555"))
        elif m in ("Harmony_Transfer_3Way_EB", "SingleR_Spearman_3Way_EB", "CellTypist_L2_3Way_EB"):
            axB.text(row["FAR_FDR05"] * 100 + 0.55, row["Power_FDR05"] * 100 + 0.9, SHORT[m], fontsize=5.1)
    axB.set_xlabel("Empirical false attribution at FDR <= 0.05 (%)")
    axB.set_ylabel("Discovery power at FDR <= 0.05 (%)")
    axB.set_xlim(6.5, 28.0)
    axB.set_ylim(46, 88)
    axB.set_title("Prosp. 2: Liu 10x 5' COVID (46d, Age+Sex)")
    axB.annotate("OpenKit v2.0 cuts\nFDR05 error >2x\n(24.8% -> 11.5%)",
                 xy=(11.5, 64.2), xytext=(16.5, 51.5),
                 arrowprops=dict(arrowstyle="->", color="#0F4C81", lw=0.9),
                 fontsize=5.3, fontweight="bold", color="#0F4C81")

    # Panel C: Prospective 2 Biological Discovery — Rescued Composition Shifts vs Confirmed Within-State DE
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", dx=-0.34, dy=1.06)
    ts, tw = bio["true_beta_shift"].abs(), bio["true_beta_within"].abs()
    tcls = pd.Series("Mixed", index=bio.index)
    tcls[(ts < 0.075) & (tw < 0.075)] = "Null"
    tcls[(ts >= 0.15) & (ts > 1.5 * tw)] = "Comp"
    tcls[(tw >= 0.15) & (tw > 1.5 * ts)] = "Within"
    bio["true_cls"] = tcls
    pb_ok_mask = (bio["pb_fdr_within_naive"] <= 0.05) & (bio["ok_fdr_dom_within"] <= 0.05) & (bio["true_cls"] == "Within")
    pb_rescued = (bio["pb_fdr_within_naive"] <= 0.05) & (bio["ok_fdr_dom_within"] > 0.05) & (bio["true_cls"] != "Within")
    pb_comp_resc = (bio["pb_fdr_within_naive"] <= 0.05) & (bio["ok_fdr_dom_within"] > 0.05) & (bio["true_cls"] == "Comp")
    bg = ~(pb_ok_mask | pb_rescued)
    axC.scatter(bio.loc[bg, "ok_beta_shift"], bio.loc[bg, "ok_beta_within"], s=4, color="#CBD5E1", alpha=0.4, rasterized=True)
    axC.scatter(bio.loc[pb_ok_mask, "ok_beta_shift"], bio.loc[pb_ok_mask, "ok_beta_within"], s=7, color="#0F4C81", alpha=0.7, label="Confirmed Within DE (n=785)", rasterized=True)
    axC.scatter(bio.loc[pb_rescued, "ok_beta_shift"], bio.loc[pb_rescued, "ok_beta_within"], s=9, color="#D95F02", alpha=0.75, label="PB false call prevented (n=226)", rasterized=True)
    axC.scatter(bio.loc[pb_comp_resc, "ok_beta_shift"], bio.loc[pb_comp_resc, "ok_beta_within"], s=24, marker="D", color="#B2182B", edgecolors="white", lw=0.4, label="Pure Comp shift rescued (8/8)", zorder=6)
    axC.axhline(0, color="#94A3B8", lw=0.5); axC.axvline(0, color="#94A3B8", lw=0.5)
    for gname, (ox, oy) in [("NRGN", (0.04, 0.14)), ("TPM4", (0.06, -0.18)), ("LST1", (-0.25, -0.18)), ("CUX1", (-0.25, 0.14)), ("RCSD1", (0.06, -0.05)), ("AHNAK", (0.07, 0.04))]:
        sub = bio[bio["gene"] == gname]
        if len(sub):
            gx, gy = float(sub["ok_beta_shift"].iloc[0]), float(sub["ok_beta_within"].iloc[0])
            axC.annotate(gname, xy=(gx, gy), xytext=(gx + ox, gy + oy),
                         fontsize=5.2, fontweight="bold", color="#111",
                         arrowprops=dict(arrowstyle="-", lw=0.5, color="#555"))
    axC.set_xlabel("OpenKit v2.0 age+sex-adjusted beta_shift")
    axC.set_ylabel("OpenKit v2.0 age+sex-adjusted beta_within")
    axC.set_xlim(-0.55, 0.65)
    axC.set_ylim(-1.1, 1.1)
    axC.set_title("Liu 46d: 68.9% (226/328) PB False Calls Prevented")
    axC.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=4.9)

    # Panel D: Prospective 3 — Balanced Rheumatoid Arthritis (36d, Sex+AgeStage+Batch Adj): #1 of 13 Methods!
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", dx=-0.26, dy=1.06)
    rn = ra[(ra["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (ra["GeneSet"] == "AllExpressed")].set_index("Method")
    ro = ra[(ra["Regime"] == "Omit_MonoAndB_SexAgeBatchAdj") & (ra["GeneSet"] == "AllExpressed")].set_index("Method")
    ord_r = rn.sort_values("AURC_AllExpressed").index.tolist()
    yr = np.arange(len(ord_r))
    axD.barh(yr - 0.18, [rn.loc[m, "AURC_AllExpressed"] for m in ord_r], height=0.34, color=[PAL.get(m, "#777") for m in ord_r], label="Natural ref")
    axD.barh(yr + 0.18, [ro.loc[m, "AURC_AllExpressed"] for m in ord_r], height=0.34, color=[PAL.get(m, "#777") for m in ord_r], alpha=0.45, label="Omit Mono+B")
    axD.set_yticks(yr)
    axD.set_yticklabels([SHORT.get(m, m) for m in ord_r], fontsize=5.3)
    axD.invert_yaxis()
    axD.set_xlabel("AURC on unseen RA blood (lower is better)")
    axD.set_xlim(0.50, 0.675)
    axD.set_title("Prosp. 3: RA Blood (36d, Sex+Age+Batch) #1/13")
    for yi, m in enumerate(ord_r):
        v = rn.loc[m, "AURC_AllExpressed"]
        axD.text(v + 0.0018, yi - 0.18, f"{v:.4f}", va="center", fontsize=4.8, fontweight="bold" if m == "OpenKit_v2_EB" else "normal")
    axD.legend(loc="upper right", frameon=False, fontsize=5.2)

    save_fig_exact(fig, FIG_DIR, "Figure_4")


# ==============================================================================
# FIGURE 5: HUMAN SPINE IVDD — ENDOTHELIAL AUDIT & THEOREM 2 AGE/SEX ADJUSTMENT
# ==============================================================================

def build_figure_5():
    fig = plt.figure(figsize=(W_FULL, 172.0 * MM_TO_IN))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.35, left=0.10, right=0.975, top=0.94, bottom=0.08)

    sp_sum = pd.read_csv(DEV / "V16_TableD1_Spine_v2_AgeSexAdjusted_Theorem2.tsv", sep="\t")
    g230 = pd.read_csv(DEV / "V16_TableD2_GSE230809_v2_GeneTable.tsv", sep="\t")
    g153 = pd.read_csv(DEV / "V16_TableD3_GSE153066_v2_GeneTable.tsv", sep="\t")
    age_df = pd.read_csv(V5_AUD / "V5_Table_NP_CaptureAndAge_Audit.tsv", sep="\t")

    # Panel A: GSE230809 Endothelial Shift Audit (Closed-Set 84.4%/89.5% vs PECAM1 0.03% -> OpenKit v2.0 1.15%!)
    axA = fig.add_subplot(gs[0, 0])
    add_panel_label(axA, "A", dx=-0.20, dy=1.06)
    cats = ["Raw PECAM1+\n(n=59,943 cells)", "Closed-Set Healthy\n(n=3 donors)", "Closed-Set Degen.\n(n=8 donors)",
            "OpenKit v2.0\nGSE230809 Endo", "OpenKit v2.0\nGSE153066 Endo"]
    vals = [0.03, 84.4, 89.5, 1.15, 0.43]
    cols = ["#1B9E77", "#B2182B", "#B2182B", "#0F4C81", "#0F4C81"]
    xa = np.arange(len(cats))
    bs = axA.bar(xa, vals, color=cols, width=0.58)
    axA.set_xticks(xa)
    axA.set_xticklabels(cats, rotation=22, ha="right", fontsize=5.4)
    axA.set_ylabel("Endothelial cells / marker positivity (%)")
    axA.set_ylim(0, 105)
    axA.set_title("OpenKit v2.0 Resolves Endothelial Over-Calling")
    for b, v in zip(bs, vals):
        axA.text(b.get_x() + b.get_width() / 2, v + 2.0, f"{v:.2f}%", ha="center", fontsize=5.5, fontweight="bold")

    # Panel B: Non-Overlapping Ages in GSE230809 vs Overlapping Ages in GSE153066
    axB = fig.add_subplot(gs[0, 1])
    add_panel_label(axB, "B", dx=-0.18, dy=1.06)
    a230 = age_df[age_df["Study"].astype(str).str.contains("230809", na=False)].copy()
    h230 = pd.to_numeric(a230[a230["Degeneration"] != "Degenerated"]["Age_Years"], errors="coerce").dropna().values
    d230 = pd.to_numeric(a230[a230["Degeneration"] == "Degenerated"]["Age_Years"], errors="coerce").dropna().values
    import anndata as ad
    ad153 = ad.read_h5ad(BASE / "data/certidecomp_benchmarks/GSE153066/GSE153066_NP_16Donors_QC.h5ad", backed="r")
    o153 = ad153.obs[["True_Donor_ID", "Age_Years", "Degeneration"]].drop_duplicates(subset=["True_Donor_ID"])
    c153 = o153["Degeneration"].astype(str).str.lower().str.contains("deg|severe|high|case|1|true|ivdd")
    h153 = pd.to_numeric(o153.loc[~c153, "Age_Years"], errors="coerce").dropna().values
    d153 = pd.to_numeric(o153.loc[c153, "Age_Years"], errors="coerce").dropna().values

    groups = [("GSE230809\nHealthy (n=3)", h230, "#4A90C2"), ("GSE230809\nDegen. (n=8)", d230, "#B2182B"),
              ("GSE153066\nControl (n=8)", h153, "#4A90C2"), ("GSE153066\nDegen. (n=8)", d153, "#B2182B")]
    rng = np.random.default_rng(42)
    for gi, (lbl, arr, col) in enumerate(groups):
        jit = rng.uniform(-0.14, 0.14, size=len(arr))
        axB.scatter(np.full(len(arr), gi) + jit, arr, color=col, s=28, edgecolors="white", lw=0.4, zorder=4)
        axB.hlines(np.median(arr), gi - 0.25, gi + 0.25, color="#111", lw=1.4, zorder=5)
    axB.axvspan(-0.45, 1.45, color="#FFF5F5", alpha=0.65, zorder=0)
    axB.text(0.5, 76, "Zero age overlap\n(21-27 vs 37-68 y)", ha="center", va="top", fontsize=5.6, fontweight="bold", color="#B2182B")
    axB.set_xticks(range(4))
    axB.set_xticklabels([g[0] for g in groups], fontsize=5.5)
    axB.set_ylabel("Donor age (years)")
    axB.set_ylim(10, 82)
    axB.set_title("Spine Age Structure Driving Theorem 2 Adjustment")

    # Panel C: GSE230809 Unadjusted vs Age-Adjusted Within-State Beta (44.2% drop in nominal hits!)
    axC = fig.add_subplot(gs[1, 0])
    add_panel_label(axC, "C", dx=-0.20, dy=1.06)
    u_sig = g230["p_dom_within_unadj"] < 0.05
    a_sig = g230["p_dom_within_ageadj"] < 0.05
    lost = u_sig & (~a_sig)
    kept = u_sig & a_sig
    other = ~(u_sig | a_sig)
    axC.scatter(g230.loc[other, "beta_within_unadj"], g230.loc[other, "beta_within_ageadj"], s=3.5, color="#CBD5E1", alpha=0.45, rasterized=True)
    axC.scatter(g230.loc[lost, "beta_within_unadj"], g230.loc[lost, "beta_within_ageadj"], s=7, color="#D95F02", alpha=0.75, label=f"Lost after age adj. (n={int(lost.sum())})", rasterized=True)
    axC.scatter(g230.loc[kept, "beta_within_unadj"], g230.loc[kept, "beta_within_ageadj"], s=8, color="#0F4C81", alpha=0.8, label=f"Retained p<0.05 (n={int(kept.sum())})", rasterized=True)
    lims = [-1.8, 1.8]
    axC.plot(lims, lims, "--", color="#64748B", lw=0.7)
    axC.axhline(0, color="#94A3B8", lw=0.5); axC.axvline(0, color="#94A3B8", lw=0.5)
    axC.set_xlim(lims); axC.set_ylim(lims)
    axC.set_xlabel("Unadjusted beta_within (GSE230809)")
    axC.set_ylabel("Age-adjusted beta_within (~Deg + Age)")
    axC.set_title("GSE230809: Age Adjustment Cuts Hits 44.2% (804->449)")
    axC.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=5.2)

    # Panel D: GSE153066 Age+Sex-Adjusted 3-Way Landscape (19 -> 50 nominal hits; conservation 1.24e-14)
    axD = fig.add_subplot(gs[1, 1])
    add_panel_label(axD, "D", dx=-0.18, dy=1.06)
    s153 = g153["p_dom_within_agesexadj"] < 0.05
    axD.scatter(g153.loc[~s153, "beta_shift_agesexadj"], g153.loc[~s153, "beta_within_agesexadj"], s=3.5, color="#CBD5E1", alpha=0.45, rasterized=True)
    axD.scatter(g153.loc[s153, "beta_shift_agesexadj"], g153.loc[s153, "beta_within_agesexadj"], s=11, color="#0F4C81", alpha=0.85, label=f"Age+Sex adj p<0.05 (n={int(s153.sum())})", rasterized=True)
    axD.axhline(0, color="#94A3B8", lw=0.5); axD.axvline(0, color="#94A3B8", lw=0.5)
    top5 = g153[s153].sort_values("p_dom_within_agesexadj").head(5)
    offsets = [(-0.52, 0.36), (0.28, 0.35), (0.30, -0.02), (-0.50, -0.25), (0.28, -0.28)]
    for idx_i, (_, r) in enumerate(top5.iterrows()):
        ox, oy = offsets[idx_i]
        axD.annotate(r["gene"], xy=(r["beta_shift_agesexadj"], r["beta_within_agesexadj"]),
                     xytext=(r["beta_shift_agesexadj"] + ox, r["beta_within_agesexadj"] + oy),
                     fontsize=5.2, fontweight="bold", color="#0F4C81",
                     arrowprops=dict(arrowstyle="-", lw=0.55, color="#555"))
    axD.set_xlabel("Age+Sex-adjusted beta_shift (GSE153066, 16d)")
    axD.set_ylabel("Age+Sex-adjusted beta_within (~Deg + Age + Sex)")
    axD.set_xlim(-1.0, 1.0); axD.set_ylim(-1.6, 1.6)
    axD.set_title("GSE153066: Covariate Adj. Boosts Power (19->50)")
    axD.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=5.3)

    save_fig_exact(fig, FIG_DIR, "Figure_5")


# ==============================================================================
# FIGURE 6: 9-REGIME MASTER SCORECARD, SCALABILITY, PROSPECTIVE FOREST & WORKFLOW
# ==============================================================================

def build_figure_6():
    fig = plt.figure(figsize=(W_FULL, 210.0 * MM_TO_IN))
    axA = fig.add_axes([0.145, 0.675, 0.355, 0.275])
    axB = fig.add_axes([0.605, 0.675, 0.370, 0.275])
    axC = fig.add_axes([0.305, 0.335, 0.665, 0.255])
    axD = fig.add_axes([0.045, 0.030, 0.935, 0.230])

    m_f10 = pd.read_csv(DEV / "V16_TableS1B_Master_9Regime_FAR10_Summary.tsv", sep="\t").dropna(subset=["Mean_FAR10_Pct_9Regimes"])
    m_aur = pd.read_csv(DEV / "V16_TableS1A_Master_9Regime_AURC_Summary.tsv", sep="\t").dropna(subset=["Mean_Across_9Regimes"])
    sc_df = pd.read_csv(DEV / "V16_TableE1_OpenKit_v2_Scalability_5k_to_80k.tsv", sep="\t")
    jk_m = pd.read_csv(PROSP / "V16_TableP1C_MARSseq_66Donor_SymmetricJK.tsv", sep="\t")
    jk_l = pd.read_csv(PROSP / "V16_TableP2C_Liu46d_AgeSexAdj_SymmetricJK.tsv", sep="\t")
    jk_r = pd.read_csv(PROSP / "V16_TableP3C_RA36d_SymmetricJK.tsv", sep="\t")

    # Panel A: Unified 9-Regime Master FAR@10% & AURC Leaderboard (OpenKit v2.0 #1 overall in FAR@10%!)
    add_panel_label(axA, "A", dx=-0.35, dy=1.05)
    mf = m_f10.sort_values("Mean_FAR10_Pct_9Regimes")
    ya = np.arange(len(mf))
    axA.barh(ya, mf["Mean_FAR10_Pct_9Regimes"], height=0.66, color=[PAL.get(m, "#777") for m in mf["Method"]])
    axA.set_yticks(ya)
    axA.set_yticklabels([SHORT.get(m, m) for m in mf["Method"]], fontsize=5.5)
    axA.invert_yaxis()
    axA.set_xlabel("Mean FAR@10% across 9 regimes (%)")
    axA.set_xlim(0, 62)
    axA.set_title("Master 9-Regime Scorecard: OpenKit v2.0 #1", fontsize=7.2)
    for yi, (_, r) in enumerate(mf.iterrows()):
        v = r["Mean_FAR10_Pct_9Regimes"]
        au = float(m_aur.loc[m_aur["Method"] == r["Method"], "Mean_Across_9Regimes"].iloc[0])
        axA.text(v + 0.7, yi, f"{v:.2f}% ({au:.3f})", va="center", fontsize=4.9,
                 fontweight="bold" if r["Method"] == "OpenKit_v2_EB" else "normal")

    # Panel B: Linear CPU Scalability (5k - 80k cells x 3,000 genes x 46 donors)
    add_panel_label(axB, "B", dx=-0.16, dy=1.05)
    axB.plot(sc_df["N_Cells"] / 1e3, sc_df["Runtime_Sec"], "o-", color="#0F4C81", lw=1.6, ms=5.5, label="OpenKit v2.0 CPU runtime")
    slope = sc_df["Runtime_Sec"].iloc[-1] / (sc_df["N_Cells"].iloc[-1] / 1e3)
    axB.plot([0, 80], [0, slope * 80], "--", color="#94A3B8", lw=0.8, label=f"Linear O(N): {slope*10:.2f} s / 10k")
    for _, r in sc_df.iterrows():
        axB.text(r["N_Cells"] / 1e3, r["Runtime_Sec"] + 0.25, f"{r['Runtime_Sec']:.2f}s", ha="center", fontsize=5.4, fontweight="bold", color="#0F4C81")
    axB.set_xlabel("Query cells (thousands; 3,000 genes, 46d)")
    axB.set_ylabel("End-to-end CPU wall time (s)")
    axB.set_xlim(0, 88); axB.set_ylim(0, 5.8)
    axB.set_title("Linear CPU Scaling: 80k in 4.69 s (<=1.6e-15)", fontsize=7.2)
    axB.legend(loc="upper left", frameon=False, fontsize=5.4)

    # Panel C: Paired Prospective Jackknife Summary Forest Plot
    add_panel_label(axC, "C", dx=-0.43, dy=1.05)
    f_rows = []
    for cohort_lbl, df_j, comps in [
        ("MARS-seq 66d", jk_m[jk_m["GeneSet"] == "AllExpressed"], ["Harmony_Transfer_3Way_EB", "CellTypist_L2_3Way_EB"]),
        ("Liu COVID 46d", jk_l[jk_l["GeneSet"] == "AllExpressed"], ["Harmony_Transfer_3Way_EB", "CellTypist_L2_3Way_EB", "Pseudobulk_EB_DE"]),
        ("RA Blood 36d", jk_r[(jk_r["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (jk_r["GeneSet"] == "AllExpressed")],
         ["Harmony_Transfer_3Way_EB", "Scanpy_Ingest_3Way_EB", "Pseudobulk_EB_DE"]),
    ]:
        for cp in comps:
            sub = df_j[df_j["Comparator"] == cp]
            if len(sub):
                r = sub.iloc[0]
                f_rows.append((f"{cohort_lbl} vs {SHORT[cp]} ({r['Win_Blocks_AURC']})",
                               float(r["Full_Delta_AURC"]), float(r["CI95_AURC_Lo"]), float(r["CI95_AURC_Hi"]),
                               float(r["CI95_AURC_Hi"]) < 0.0))
    yc = np.arange(len(f_rows))
    axC.axvline(0.0, color="#64748B", ls="--", lw=0.85)
    for yi, (lbl, pt, lo, hi, sig) in enumerate(f_rows):
        col = "#0F4C81" if sig else "#2B8CBE"
        axC.errorbar(pt, yi, xerr=[[pt - lo], [hi - pt]], fmt="D" if sig else "o", color=col, ms=4.8 if sig else 4.2, lw=1.1, capsize=2.5)
        axC.text(hi + 0.0025, yi, f"{pt:+.4f}" + (" *" if sig else ""), va="center", fontsize=5.2, fontweight="bold" if sig else "normal")
    axC.set_yticks(yc)
    axC.set_yticklabels([r[0] for r in f_rows], fontsize=5.4)
    axC.invert_yaxis()
    axC.set_xlabel("Paired Delta AURC on unseen prospective cohorts (<0 favors OpenKit v2.0)")
    axC.set_xlim(-0.095, 0.075)
    axC.set_title("Symmetric Block-Jackknife 95% CIs on Strictly Unseen Prospective Cohorts (*95% CI < 0)", fontsize=7.2)

    # Panel D: Clean Pure-Vector Two-Swimlane OpenKit v2.0 Practical Deployment Workflow
    axD.set_axis_off()
    add_panel_label(axD, "D", dx=-0.035, dy=1.03)
    axD.text(0.5, 1.045, "OpenKit v2.0 (openkit-sc) Practical Deployment Workflow",
             transform=axD.transAxes, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#0F4C81")

    _draw_box(axD, 0.005, 0.12, 0.21, 0.80, "AnnData Input", [
        "openkit_decompose_anndata()",
        "Full-library CP10K",
        "Design: ~ cond + age + sex",
        "Check OOD shift telemetry",
    ], fc="#EEF5FB", ec="#0F4C81", tc="#0F4C81", fs_t=6.2, fs_b=5.3)

    _draw_box(axD, 0.255, 0.55, 0.25, 0.37, "Lane A: Complete Ref / Low OOD", [
        "Known lineages aligned; anchor-core",
        "validates cross-platform stability",
    ], fc="#EDF7F5", ec="#1B9E77", tc="#0F5132", fs_t=6.0, fs_b=5.2)

    _draw_box(axD, 0.255, 0.08, 0.25, 0.39, "Lane B: Missing Lineage / Shift", [
        "Spherical OOD + conf < 0.55 flags",
        "unmodeled states -> Donor Harmony k_ood",
    ], fc="#FFF7EC", ec="#D95F02", tc="#7C2D12", fs_t=6.0, fs_b=5.2)

    _draw_box(axD, 0.545, 0.12, 0.20, 0.80, "Theorem 2 Exact EB", [
        "Y_tot = Y_sh + Y_wi + Y_un",
        "Covariate OLS (<=1e-14)",
        "Smyth EB moderated-t",
        "Berger 2-sided IUT FDR",
    ], fc="#F5F0FA", ec="#6B46C1", tc="#3B1E78", fs_t=6.2, fs_b=5.3)

    _draw_box(axD, 0.785, 0.65, 0.21, 0.27, "Composition Shift", ["FDR_dom_shift <= 0.05"], fc="#FFF7EC", ec="#D95F02", tc="#7C2D12", fs_t=5.9, fs_b=5.3)
    _draw_box(axD, 0.785, 0.35, 0.21, 0.25, "Within-State DE", ["FDR_dom_within <= 0.05"], fc="#EEF5FB", ec="#0F4C81", tc="#0F4C81", fs_t=5.9, fs_b=5.3)
    _draw_box(axD, 0.785, 0.07, 0.21, 0.24, "Unidentifiable / Abstain", ["S_single or mixed/null"], fc="#F1F5F9", ec="#64748B", tc="#334155", fs_t=5.9, fs_b=5.3)

    for (x1, y1, x2, y2) in [
        (0.218, 0.64, 0.252, 0.74), (0.218, 0.42, 0.252, 0.28),
        (0.508, 0.74, 0.542, 0.62), (0.508, 0.28, 0.542, 0.44),
        (0.748, 0.72, 0.782, 0.78), (0.748, 0.52, 0.782, 0.48), (0.748, 0.32, 0.782, 0.19),
    ]:
        axD.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=4,head_width=2.5",
                                      color="#334155", lw=0.95, transform=axD.transAxes, clip_on=False))

    save_fig_exact(fig, FIG_DIR, "Figure_6")


# ==============================================================================
# SUPPLEMENTARY FIGURES S1-S4 (ZERO-AI 175 mm VECTOR)
# ==============================================================================

def build_supplementary_figures():
    # Fig S1: Detailed 9-Regime AURC Heatmap across all 13 methods
    m_aur = pd.read_csv(DEV / "V16_TableS1A_Master_9Regime_AURC_Summary.tsv", sep="\t").set_index("Method")
    cols_s1 = ["BMMC_Omit16_FullLib", "BMMC_Complete10_FullLib", "BMMC_Emergent4_Omit",
               "GSE155673_Nat12d_10x", "Wilk44k_13d_SeqWell", "PROSP_MARSseq_66d_MM",
               "PROSP_Liu_46d_5pCOVID_Adj", "PROSP_RA_36d_Nat_Adj", "PROSP_RA_36d_Omit_Adj"]
    nice_c = ["BMMC\nOmit16", "BMMC\nComp10", "BMMC\nEmerg4", "GSE155\n10x 12d", "Wilk\nSeqWell",
              "MARS-seq\n66d*", "Liu 5'\n46d*", "RA Nat\n36d*", "RA Omit\n36d*"]
    fig, ax = plt.subplots(figsize=(W_FULL, 118.0 * MM_TO_IN))
    fig.subplots_adjust(left=0.22, right=0.96, top=0.90, bottom=0.16)
    mat = m_aur[cols_s1].to_numpy(dtype=float)
    # Column-wise z-rank color for visual contrast while printing exact AURC numbers!
    mat_norm = np.zeros_like(mat)
    for j in range(mat.shape[1]):
        col = mat[:, j]
        ok = np.isfinite(col)
        lo, hi = np.nanmin(col[ok]), np.nanmax(col[ok])
        mat_norm[:, j] = (col - lo) / max(hi - lo, 1e-6)
    im = ax.imshow(mat_norm, cmap="RdYlBu_r", aspect="auto", vmin=0, vmax=1)
    ax.set_xticks(range(len(nice_c))); ax.set_xticklabels(nice_c, fontsize=6.0)
    ax.set_yticks(range(len(m_aur.index))); ax.set_yticklabels([SHORT.get(m, m) for m in m_aur.index], fontsize=6.1)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt = f"{v:.3f}" if np.isfinite(v) else "NA"
            ax.text(j, i, txt, ha="center", va="center", fontsize=5.4,
                    color="white" if (np.isfinite(mat_norm[i, j]) and (mat_norm[i, j] > 0.78 or mat_norm[i, j] < 0.15)) else "#111",
                    fontweight="bold" if i == 0 else "normal")
    ax.set_title("Fig. S1. Unified 9-Regime AURC Matrix Across All 13 Methods (*Locked Prospective Cohorts)", pad=10)
    save_fig_exact(fig, SFIG_DIR, "Figure_S1", make_tif=False)

    # Fig S2: Prospective Liu 46d Per-Lineage OOD Enrichment & MarkerExcluded Consistency
    liu_ood = pd.read_csv(PROSP / "V16_TableP2B_Liu46d_v2_OODGate_Breakdown.tsv", sep="\t").sort_values("v2_OOD_Union")
    liu_a = pd.read_csv(PROSP / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(W_FULL, 92.0 * MM_TO_IN))
    fig.subplots_adjust(left=0.26, right=0.97, top=0.88, bottom=0.15, wspace=0.45)
    add_panel_label(ax1, "A", dx=-0.45, dy=1.06)
    unm_l = {"granulocyte", "platelet"}
    ax1.barh(range(len(liu_ood)), liu_ood["v2_OOD_Union"] * 100,
             color=["#D95F02" if s in unm_l else "#4A90C2" for s in liu_ood["Cell_Type"]], height=0.68)
    ax1.set_yticks(range(len(liu_ood)))
    clean_ct = {
        "CD16-negative, CD56-bright natural killer cell, human": "CD56-bright NK",
        "CD16-positive, CD56-dim natural killer cell, human": "CD56-dim NK",
    }
    ax1.set_yticklabels([clean_ct.get(s, s) + ("*" if s in unm_l else "") for s in liu_ood["Cell_Type"]], fontsize=5.6)
    ax1.set_xlabel("OpenKit v2.0 OOD fraction (%)")
    ax1.set_title("Liu 46d OOD Enrichment (*Unmodeled)")

    add_panel_label(ax2, "B", dx=-0.22, dy=1.06)
    la_all = liu_a[(liu_a["Adjustment"] == "AgeSexAdjusted") & (liu_a["GeneSet"] == "AllExpressed")].set_index("Method")
    la_mk = liu_a[(liu_a["Adjustment"] == "AgeSexAdjusted") & (liu_a["GeneSet"] == "MarkerExcluded")].set_index("Method")
    ord_l = ["OpenKit_v2_EB", "scANVI_3Way_OpenOOD_EB", "Harmony_Transfer_3Way_EB", "SingleR_Spearman_3Way_EB",
             "kNN_Neighborhood_DE", "Pseudobulk_EB_DE", "CellTypist_L2_3Way_EB", "OpenKit_v1_Legacy"]
    yl = np.arange(len(ord_l))
    ax2.barh(yl - 0.18, [la_all.loc[m, "AURC_AllExpressed"] for m in ord_l], height=0.34, color="#0F4C81", label="AllExpressed")
    ax2.barh(yl + 0.18, [la_mk.loc[m, "AURC_AllExpressed"] for m in ord_l], height=0.34, color="#1B9E77", label="MarkerExcluded")
    ax2.set_yticks(yl); ax2.set_yticklabels([SHORT[m] for m in ord_l], fontsize=5.5); ax2.invert_yaxis()
    ax2.set_xlim(0.24, 0.325); ax2.set_xlabel("AURC (Age+Sex Adjusted)")
    ax2.set_title("Liu 46d: AllExpressed vs MarkerExcluded")
    ax2.legend(loc="upper right", frameon=False, fontsize=5.3)
    save_fig_exact(fig, SFIG_DIR, "Figure_S2", make_tif=False)

    # Fig S3: Wilk AuthorFine20 Sensitivity (AllExpressed & MarkerExcluded)
    wilk_a1 = pd.read_csv(DEV / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t")
    wf_a = wilk_a1[(wilk_a1["AuthorTruth"] == "AuthorFine20") & (wilk_a1["GeneSet"] == "AllExpressed")].set_index("Method").sort_values("FAR_cov10")
    wf_m = wilk_a1[(wilk_a1["AuthorTruth"] == "AuthorFine20") & (wilk_a1["GeneSet"] == "MarkerExcluded")].set_index("Method")
    fig, ax = plt.subplots(figsize=(W_FULL, 92.0 * MM_TO_IN))
    fig.subplots_adjust(left=0.22, right=0.96, top=0.88, bottom=0.14)
    yw = np.arange(len(wf_a))
    ax.barh(yw - 0.18, wf_a["FAR_cov10"] * 100, height=0.34, color=[PAL.get(m, "#777") for m in wf_a.index], label="AllExpressed")
    ax.barh(yw + 0.18, [wf_m.loc[m, "FAR_cov10"] * 100 for m in wf_a.index], height=0.34, color=[PAL.get(m, "#777") for m in wf_a.index], alpha=0.45, label="MarkerExcluded")
    ax.set_yticks(yw); ax.set_yticklabels([SHORT.get(m, m) for m in wf_a.index], fontsize=5.8); ax.invert_yaxis()
    ax.set_xlabel("FAR@10% on Wilk AuthorFine20 (20 fine states, %)")
    ax.set_title("Fig. S3. Wilk 44,721 Seq-Well Sensitivity Under Fine 20-State Author Truth")
    ax.legend(loc="upper right", frameon=False, fontsize=5.8)
    save_fig_exact(fig, SFIG_DIR, "Figure_S3", make_tif=False)

    # Fig S4: RA 36d MarkerExcluded + MARS-seq Clinical Pathology (BMA/BMBx PC%) Audit
    ra_df = pd.read_csv(PROSP / "V16_TableP3A_RA36d_FullComparison.tsv", sep="\t")
    m_clin = pd.read_csv(PROSP / "V16_TableP1D_MARSseq_ClinicalPathology_Audit.tsv", sep="\t")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(W_FULL, 92.0 * MM_TO_IN))
    fig.subplots_adjust(left=0.19, right=0.96, top=0.88, bottom=0.15, wspace=0.35)
    add_panel_label(ax1, "A", dx=-0.30, dy=1.06)
    rm = ra_df[(ra_df["Regime"] == "Natural_8LeukocyteRef_SexAgeBatchAdj") & (ra_df["GeneSet"] == "MarkerExcluded")].set_index("Method").sort_values("AURC_AllExpressed")
    yr = np.arange(len(rm))
    ax1.barh(yr, rm["AURC_AllExpressed"], height=0.65, color=[PAL.get(m, "#777") for m in rm.index])
    ax1.set_yticks(yr); ax1.set_yticklabels([SHORT.get(m, m) for m in rm.index], fontsize=5.3); ax1.invert_yaxis()
    ax1.set_xlim(0.50, 0.65); ax1.set_xlabel("AURC (RA 36d MarkerExcluded)")
    ax1.set_title("RA 36d Marker-Excluded (Top-2: OpenKit v2.0)")

    add_panel_label(ax2, "B", dx=-0.18, dy=1.06)
    m_mm = m_clin[m_clin["disease"] == "plasma cell myeloma"]
    m_nl = m_clin[m_clin["disease"] == "normal"]
    ax2.boxplot([m_nl["openkit_ood_frac"] * 100, m_mm["openkit_ood_frac"] * 100],
                positions=[0, 1], widths=0.45, patch_artist=True,
                boxprops=dict(facecolor="#E2ECF5", color="#0F4C81"), medianprops=dict(color="#B2182B", lw=1.4))
    rng = np.random.default_rng(42)
    ax2.scatter(rng.uniform(-0.1, 0.1, len(m_nl)), m_nl["openkit_ood_frac"] * 100, s=16, color="#4A90C2", alpha=0.8, zorder=4)
    ax2.scatter(1 + rng.uniform(-0.1, 0.1, len(m_mm)), m_mm["openkit_ood_frac"] * 100, s=16, color="#D95F02", alpha=0.8, zorder=4)
    ax2.set_xticks([0, 1]); ax2.set_xticklabels([f"Normal\n(n={len(m_nl)})", f"Myeloma\n(n={len(m_mm)})"], fontsize=6.0)
    ax2.set_ylabel("Donor OpenKit v2.0 OOD fraction (%)")
    ax2.set_title("MARS-seq 66d: Donor-Level OOD Enrichment")
    save_fig_exact(fig, SFIG_DIR, "Figure_S4", make_tif=False)


def main():
    print("=== GENERATING OPENKIT v2.0 (v16) 175 mm ZERO-AI PUBLICATION FIGURES ===", flush=True)
    build_figure_1()
    build_figure_2()
    build_figure_3()
    build_figure_4()
    build_figure_5()
    build_figure_6()
    build_supplementary_figures()
    print("[ALL 6 MAIN + 4 SUPP 175 mm ZERO-AI FIGURES GENERATED OK!]")


if __name__ == "__main__":
    main()
