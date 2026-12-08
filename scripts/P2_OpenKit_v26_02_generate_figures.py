#!/usr/bin/env python3
"""
P2_OpenKit_v22_02_generate_gb225mm_figures.py
================================================================================
OPENKIT v22 (*GENOME BIOLOGY* <= 225 mm PRINT-BOX FINAL EDITION)
6 MAIN FIGURES (26 numbered panels: 4+5+4+4+5+4; 170.0 mm exact width;
160-166 mm height -> Figure + Caption STRICTLY <= 225 mm Genome Biology limit!)
+ 4 SUPPLEMENTARY FIGURES (S1-S4)
+ 2 ZERO-AI PURE-VECTOR DROP-IN REPLACEMENTS (figures_noAI_springer/)

All v22 peer-review refinements built directly into the plots:
  - Fig. 1 (170 x 166 mm, A-D):
      A: Compact 4-stage NanoBanana banner (exact 2.808 aspect, crisp 6.5-7.4 pt)
      B: Explicitly labels "+1.0 / +1.0" as "Illustrative split (+1.0 / +1.0)"
      C: Paired 2-Way vs 3-Way (S_insuff) BMMC emergent false calls @20%
      D: Locked single-thread BMMC 2x2 ablation (V22_Table1C) + cleanly separated
         5-seed Wilk cross-platform anchor-recentering box (V22_Table1D: ONLY
         directionally invariant Dist 23.1%->1.8% (-13x), Union 27.3%->12.2%,
         1-Bin 7.5%->4.9%, honestly noting Multi-Cl 1.3% vs 2.9%!).
  - Fig. 2 (170 x 166 mm, A-E): Fold-stratified 16-Omit (C) directly above
      Complete-Ref (E) on IDENTICAL FAR@10% metric, 0-50% scale & 10-method order.
  - Fig. 3 (170 x 164 mm, A-D):
      A: FIXED 2x2 shared-UMAP gate-source coloring! In v2.0 Union, modeled
         cells are strictly separated by exact gate source: navy = distance-gated
         modeled (n=149), sky blue = confidence-only modeled (n=1,191), orange =
         unmodeled* flagged OOD — 100% mathematically faithful to the cache!
  - Fig. 4 (170 x 166 mm, A-D): Full-width hero forest (A) + full-width Pure
      39-ADT bars explicitly labeling scANVI OpenOOD (13.0%) & OpenKit v2.0 (16.6%).
  - Fig. 5 (170 x 166 mm, A-E): Spine IVDD discordance audit (B1/B2), locked
      Track B (C), donor ages & 804->449 transition scatter (D), exploratory Top-6 (E).
  - Fig. 6 (170 x 160 mm, A-D): Sparse control (A), 9-Regime Pareto (B), CPU
      scaling (C), uniform-height 4-card diagnostic workflow (D; + noAI backup).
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
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch
from PIL import Image

warnings.filterwarnings("ignore")

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
DEV = BASE / "results/v16_openkit_v2_dev"
PROSP = BASE / "results/v16_openkit_v2_prospective"
V17 = BASE / "results/v17_sprint_audit"
V30 = BASE / "results/v30_official_ssot"
V10 = BASE / "results/v10_rich_visual_cache"
V3 = BASE / "results/v3_locked_protocol"

OUT_ROOT = BASE / "OpenKit_v26_Final_Submission"
FIG_DIR = OUT_ROOT / "figures"
NOAI_DIR = OUT_ROOT / "figures_illustrated_optional"
SFIG_DIR = OUT_ROOT / "supplementary_figures"
for _d in (FIG_DIR, NOAI_DIR, SFIG_DIR):
    _d.mkdir(parents=True, exist_ok=True)

MM_TO_IN = 1.0 / 25.4
W_FULL = 170.0 * MM_TO_IN

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7.0,
    "axes.titlesize": 8.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.3,
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "legend.fontsize": 6.6,
    "axes.linewidth": 0.68,
    "axes.edgecolor": "#334155",
    "xtick.major.width": 0.58,
    "ytick.major.width": 0.58,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

PAL = {
    "OpenKit_v2_EB": "#0B4F6C",
    "OpenKit_v1_Legacy": "#7D9AB5",
    "Harmony_Transfer_3Way_EB": "#D95F02",
    "Scanpy_Ingest_3Way_EB": "#7570B3",
    "SingleR_Spearman_3Way_EB": "#5A9B22",
    "SingleR_Official_3Way_EB": "#5A9B22",
    "CellTypist_L2_3Way_EB": "#C51B7D",
    "CellTypist_Official_3Way_EB": "#C51B7D",
    "scPoli_3Way_OpenOOD_EB": "#008080",
    "scPoli_3Way_1BinUnk_EB": "#4DB6AC",
    "scPoli_3Way_Closed_EB": "#80CBC4",
    "scANVI_3Way_OpenOOD_EB": "#1B9E77",
    "scANVI_3Way_1BinUnk_EB": "#66C2A4",
    "scANVI_3Way_Closed_EB": "#A6D8CE",
    "Simple_1Bin_Unk_3Way_EB": "#D49B00",
    "Hard_LogReg_3Way_EB": "#9E7022",
    "kNN_Neighborhood_DE": "#2B8CBE",
    "Soft_kMeans_Nbhd_DE": "#2B8CBE",
    "Pseudobulk_EB_DE": "#B2182B",
}

SHORT = {
    "OpenKit_v2_EB": "OpenKit",
    "OpenKit_v1_Legacy": "RefPCA-Uncal",
    "Harmony_Transfer_3Way_EB": "Harmony 3-Way",
    "Scanpy_Ingest_3Way_EB": "Scanpy 3-Way",
    "SingleR_Spearman_3Way_EB": "SingleR 3-Way",
    "SingleR_Official_3Way_EB": "SingleR 3-Way",
    "CellTypist_L2_3Way_EB": "CellTypist 3-Way",
    "CellTypist_Official_3Way_EB": "CellTypist 3-Way",
    "scPoli_3Way_OpenOOD_EB": "scPoli OpenOOD",
    "scPoli_3Way_1BinUnk_EB": "scPoli 1-Bin",
    "scPoli_3Way_Closed_EB": "scPoli Closed",
    "scANVI_3Way_OpenOOD_EB": "scANVI OpenOOD",
    "scANVI_3Way_1BinUnk_EB": "scANVI 1-Bin",
    "scANVI_3Way_Closed_EB": "scANVI Closed",
    "Simple_1Bin_Unk_3Way_EB": "Simple 1-Bin",
    "Hard_LogReg_3Way_EB": "Hard LogReg",
    "kNN_Neighborhood_DE": "Soft-kMeans-Nbhd",
    "Soft_kMeans_Nbhd_DE": "Soft-kMeans-Nbhd",
    "Pseudobulk_EB_DE": "Whole-cohort PB",
}


def grid_label(fig, letter: str, x_fig: float, y_fig: float):
    fig.text(
        x_fig, y_fig, letter,
        fontsize=10.2, fontweight="bold", family="Liberation Sans",
        va="top", ha="left", color="#0F172A",
    )


def soft_grid(ax, axis="x"):
    ax.grid(True, axis=axis, color="#E2E8F0", linestyle="--", linewidth=0.48, zorder=0)
    ax.set_axisbelow(True)


def frame_panel(ax):
    for sp in ("top", "right", "bottom", "left"):
        ax.spines[sp].set_visible(True)
        ax.spines[sp].set_color("#94A3B8" if sp in ("top", "right") else "#334155")
        ax.spines[sp].set_linewidth(0.48 if sp in ("top", "right") else 0.68)


def save_fig_exact(fig, out_dir: Path, stem: str, make_tif: bool = True):
    pdf_p = out_dir / f"{stem}.pdf"
    png_p = out_dir / f"{stem}.png"
    fig.savefig(
        pdf_p, format="pdf", dpi=300,
        metadata={
            "Title": f"OpenKit — {stem.replace('_', ' ')}",
            "Author": "Jiang Zhang, Zihan Dong, Ming Li",
            "Creator": "OpenKit Publication Figure Generator",
        },
    )
    fig.savefig(png_p, format="png", dpi=300)
    if make_tif:
        Image.open(png_p).convert("RGB").save(
            out_dir / f"{stem}.tif", format="TIFF", compression="tiff_lzw", dpi=(300, 300)
        )
    w_mm, h_mm = fig.get_size_inches() * 25.4
    plt.close(fig)
    print(f"  [SAVED] {out_dir.name}/{pdf_p.name:20s} ({w_mm:.1f} x {h_mm:.1f} mm)", flush=True)


def _true_circle_badge(ax, cx, cy, num, color, radius_y=0.054, fsz=6.8):
    bbox = ax.get_window_extent()
    aspect = bbox.width / max(bbox.height, 1.0)
    rx = radius_y / aspect
    ax.add_patch(Ellipse(
        (cx, cy), width=2 * rx, height=2 * radius_y,
        facecolor=color, edgecolor="white", linewidth=0.85,
        transform=ax.transAxes, clip_on=False, zorder=8,
    ))
    ax.text(cx, cy, str(num), transform=ax.transAxes, ha="center", va="center",
            fontsize=fsz, fontweight="bold", color="white", zorder=9)


def _vec_arrow(ax, x1, y1, x2, y2, color="#334155", lw=1.2):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>,head_length=4.3,head_width=2.6",
        color=color, linewidth=lw, transform=ax.transAxes, clip_on=False, zorder=9,
    ))


# ==============================================================================
# PURE-VECTOR NO-AI BIOLOGICAL WORKFLOW ILLUSTRATIONS (100% EDITABLE VECTOR ART!)
#   Restores the crisp horizontal storytelling of the original visual diagrams
#   (intervertebral disc cross-section, reference clusters, spherical OOD globe,
#   diverging bilateral donor support bars, optical prism 3-way engine, and
#   distinct outcome icons) with zero AI raster pixels & thresholds in Table 5.
# ==============================================================================

def _draw_starburst(ax, cx, cy, r_y, aspect, n_pts=8, inner_ratio=0.48,
                    fc="#EA580C", ec="#9A3412", lw=0.55, zorder=6):
    angles = np.linspace(0, 2 * np.pi, 2 * n_pts, endpoint=False) + np.pi / n_pts
    radii = np.where(np.arange(2 * n_pts) % 2 == 0, r_y, r_y * inner_ratio)
    xs = cx + (radii / aspect) * np.cos(angles)
    ys = cy + radii * np.sin(angles)
    ax.add_patch(patches.Polygon(
        np.column_stack([xs, ys]), closed=True, fc=fc, ec=ec, lw=lw,
        transform=ax.transAxes, zorder=zorder,
    ))
    ax.add_patch(Ellipse(
        (cx, cy), width=0.55 * r_y / aspect, height=0.55 * r_y,
        fc="#FEF3C7", ec="none", transform=ax.transAxes, zorder=zorder + 0.2,
    ))


def _draw_person_icon(ax, cx, cy, scale_y, aspect, color, zorder=6):
    # Head circle + rounded shoulders torso
    hr = 0.24 * scale_y
    ax.add_patch(Ellipse(
        (cx, cy + 0.34 * scale_y), width=2 * hr / aspect, height=2 * hr,
        fc=color, ec="white", lw=0.3, transform=ax.transAxes, zorder=zorder,
    ))
    tw = 0.72 * scale_y / aspect
    th = 0.56 * scale_y
    ax.add_patch(FancyBboxPatch(
        (cx - tw / 2, cy - 0.42 * scale_y), tw, th,
        boxstyle="round,pad=0.0,rounding_size=0.012",
        fc=color, ec="white", lw=0.3, transform=ax.transAxes, zorder=zorder,
    ))


def _draw_outcome_icons(ax, box_x, box_y, box_h, aspect, kind: str, zorder=6):
    """Crisp pure-vector miniature icons for the 3 attribution outcomes."""
    cy = box_y + box_h * 0.50
    if kind == "comp":
        # Grouped shifting proportion bars (Control navy vs Case crimson)
        bx0 = box_x + 0.010
        by0 = box_y + box_h * 0.18
        bh_max = box_h * 0.62
        bw = 0.0085
        ax.plot([bx0 - 0.003, bx0 + 0.044], [by0, by0], color="#78350F", lw=0.85, transform=ax.transAxes, zorder=zorder)
        ax.plot([bx0 - 0.003, bx0 - 0.003], [by0, by0 + bh_max * 1.06], color="#78350F", lw=0.85, transform=ax.transAxes, zorder=zorder)
        bars = [(0.002, 0.72, "#0B4F6C"), (0.012, 0.34, "#B91C1C"), (0.025, 0.42, "#0B4F6C"), (0.035, 0.92, "#B91C1C")]
        for dx, hfrac, col in bars:
            ax.add_patch(patches.Rectangle(
                (bx0 + dx, by0), bw, bh_max * hfrac, fc=col, ec="white", lw=0.3,
                transform=ax.transAxes, zorder=zorder + 0.5,
            ))
    elif kind == "within":
        # Mini DNA double helix + shifted expression bell curves
        t = np.linspace(0, 2 * np.pi, 40)
        hx = box_x + 0.008 + 0.024 * (t / (2 * np.pi))
        amp = box_h * 0.22
        y1 = cy + amp * np.sin(t)
        y2 = cy - amp * np.sin(t)
        for k in range(4, 38, 6):
            ax.plot([hx[k], hx[k]], [y1[k], y2[k]], color="#86EFAC", lw=0.65, transform=ax.transAxes, zorder=zorder)
        ax.plot(hx, y1, color="#15803D", lw=1.15, transform=ax.transAxes, zorder=zorder + 0.5)
        ax.plot(hx, y2, color="#0F766E", lw=1.15, transform=ax.transAxes, zorder=zorder + 0.5)
        # Shifted twin bell curves right next to helix
        gx = np.linspace(-2.4, 2.4, 36)
        cx_g = box_x + 0.046
        by_g = box_y + box_h * 0.20
        gh = box_h * 0.56
        ax.plot(cx_g + gx * 0.0042 - 0.004, by_g + gh * np.exp(-0.7 * (gx + 0.45) ** 2),
                color="#0B4F6C", lw=0.95, transform=ax.transAxes, zorder=zorder + 0.5)
        ax.plot(cx_g + gx * 0.0042 + 0.004, by_g + gh * np.exp(-0.7 * (gx - 0.45) ** 2),
                color="#16A34A", lw=1.10, transform=ax.transAxes, zorder=zorder + 0.6)
        ax.plot([box_x + 0.034, box_x + 0.058], [by_g, by_g], color="#14532D", lw=0.6, transform=ax.transAxes, zorder=zorder)
    elif kind == "abstain":
        # Crisp protective shield emblem with abstain slash
        sx = box_x + 0.028
        rh = box_h * 0.36
        rw = rh * 0.92 / aspect
        shield_pts = np.array([
            [sx, cy + rh],
            [sx + rw, cy + rh * 0.66],
            [sx + rw * 0.86, cy - rh * 0.22],
            [sx, cy - rh * 1.02],
            [sx - rw * 0.86, cy - rh * 0.22],
            [sx - rw, cy + rh * 0.66],
        ])
        ax.add_patch(patches.Polygon(
            shield_pts, closed=True, fc="#CBD5E1", ec="#334155", lw=1.0,
            transform=ax.transAxes, zorder=zorder,
        ))
        cr = rh * 0.48
        ax.add_patch(Ellipse(
            (sx, cy + rh * 0.04), width=2 * cr / aspect, height=2 * cr,
            fc="#F8FAFC", ec="#0B4F6C", lw=1.05, transform=ax.transAxes, zorder=zorder + 0.5,
        ))
        dx_s = cr * 0.68 / aspect
        dy_s = cr * 0.68
        ax.plot([sx - dx_s, sx + dx_s], [cy + rh * 0.04 + dy_s, cy + rh * 0.04 - dy_s],
                color="#0B4F6C", lw=1.15, transform=ax.transAxes, zorder=zorder + 0.8)


def _draw_fig1a_pure_vector(axA, fig):
    axA.set_xlim(0, 1); axA.set_ylim(0, 1); axA.set_axis_off()
    fig.canvas.draw()
    bbox = axA.get_window_extent()
    aspect = bbox.width / max(bbox.height, 1.0)
    rng = np.random.default_rng(2026)

    cards = [
        (0.006, 0.232, "#EEF6FC", "#D6E8F6", "#0B4F6C", 1, "Reference & query"),
        (0.258, 0.232, "#ECFDF5", "#CCFBF1", "#0F766E", 2, "Open-set transfer"),
        (0.510, 0.232, "#F5F3FF", "#EDE9FE", "#6D28D9", 3, "Cluster & split"),
        (0.762, 0.232, "#F1F6FA", "#DDEAF4", "#0B4F6C", 4, "Three-way attribution"),
    ]
    for (x0, w, bg, hdr, col, num, title) in cards:
        axA.add_patch(FancyBboxPatch((x0, 0.03), w, 0.94, boxstyle="round,pad=0.005,rounding_size=0.024",
                                     fc=bg, ec=col, lw=0.88, transform=axA.transAxes, zorder=2))
        axA.add_patch(FancyBboxPatch((x0, 0.80), w, 0.17, boxstyle="round,pad=0.005,rounding_size=0.024",
                                     fc=hdr, ec=col, lw=0.58, transform=axA.transAxes, zorder=3))
        _true_circle_badge(axA, x0 + 0.022, 0.885, num, col, radius_y=0.052, fsz=6.6)
        axA.text(x0 + 0.044, 0.885, title, transform=axA.transAxes, ha="left", va="center",
                 fontsize=6.85, fontweight="bold", color=col, zorder=10)

    # ---- CARD 1: Annotated reference clusters + Intervertebral disc / Blood / Donors ----
    axA.add_patch(FancyBboxPatch((0.017, 0.445), 0.210, 0.320, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="white", ec="#94B8D3", lw=0.65, transform=axA.transAxes, zorder=3))
    axA.text(0.122, 0.728, "Annotated reference", transform=axA.transAxes, ha="center", va="center",
             fontsize=6.2, fontweight="bold", color="#0B4F6C", zorder=10)
    ref_cl = [
        (0.064, 0.606, "#0D9488"), (0.168, 0.608, "#2563EB"),
        (0.084, 0.504, "#7C3AED"), (0.174, 0.502, "#EA580C"),
    ]
    for cx, cy, ccol in ref_cl:
        axA.add_patch(Ellipse((cx, cy), width=0.050, height=0.088, fc=ccol, alpha=0.12, ec="none",
                              transform=axA.transAxes, zorder=4))
        dx = rng.normal(0, 0.010, 14)
        dy = rng.normal(0, 0.020, 14)
        axA.scatter(cx + dx, cy + dy, s=5.2, color=ccol, edgecolors="white", lw=0.18,
                    transform=axA.transAxes, zorder=5)

    axA.add_patch(FancyBboxPatch((0.017, 0.110), 0.210, 0.310, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="#FFFBF2", ec="#E2B887", lw=0.65, transform=axA.transAxes, zorder=3))
    axA.text(0.122, 0.388, "Multi-donor query", transform=axA.transAxes, ha="center", va="center",
             fontsize=6.2, fontweight="bold", color="#7C2D12", zorder=10)
    # Intervertebral disc cross-section (concentric annulus fibrosus rings + nucleus pulposus core)
    dcx, dcy = 0.088, 0.242
    for rx, ry, fc_d, ec_d, lw_d in [
        (0.052, 0.095, "#FDBA74", "#C2410C", 0.78),
        (0.045, 0.081, "#FED7AA", "#EA580C", 0.45),
        (0.038, 0.067, "#FFEDD5", "#F97316", 0.40),
        (0.027, 0.047, "#DBEAFE", "#3B82F6", 0.68),
        (0.017, 0.028, "#EFF6FF", "none", 0.0),
    ]:
        axA.add_patch(Ellipse((dcx, dcy), width=2 * rx, height=2 * ry, fc=fc_d, ec=ec_d, lw=lw_d,
                              transform=axA.transAxes, zorder=5))
    # Blood collection vial (purple cap + glass tube + red blood fill)
    vx, vy = 0.163, 0.195
    axA.add_patch(FancyBboxPatch((vx, vy), 0.017, 0.125, boxstyle="round,pad=0.0,rounding_size=0.008",
                                 fc="#F8FAFC", ec="#475569", lw=0.65, transform=axA.transAxes, zorder=5))
    axA.add_patch(FancyBboxPatch((vx + 0.002, vy + 0.006), 0.013, 0.082, boxstyle="round,pad=0.0,rounding_size=0.005",
                                 fc="#B91C1C", ec="none", transform=axA.transAxes, zorder=6))
    axA.add_patch(FancyBboxPatch((vx - 0.002, vy + 0.118), 0.021, 0.032, boxstyle="round,pad=0.0,rounding_size=0.005",
                                 fc="#7C3AED", ec="#4C1D95", lw=0.55, transform=axA.transAxes, zorder=7))
    # Control (navy) & Case (crimson) donor silhouettes
    _draw_person_icon(axA, 0.196, 0.215, 0.115, aspect, "#0B4F6C", zorder=6)
    _draw_person_icon(axA, 0.212, 0.215, 0.115, aspect, "#B91C1C", zorder=6)
    axA.text(0.122, 0.066, "Full-lib CP10K + covariates", transform=axA.transAxes, ha="center", va="center",
             fontsize=5.85, color="#334155", zorder=10)

    # ---- CARD 2: 3D-feel Spherical Reference Globe + Orbiting OOD Starbursts ----
    axA.text(0.374, 0.742, "Spherical distance &\nlabel confidence", transform=axA.transAxes,
             ha="center", va="center", fontsize=6.05, fontweight="bold", color="#0F766E", zorder=10)
    scx, scy, sr_y = 0.374, 0.390, 0.192
    sr_x = sr_y / aspect
    axA.add_patch(Ellipse((scx, scy), width=2 * sr_x, height=2 * sr_y, fc="#CCFBF1", ec="#0F766E", lw=0.95,
                          transform=axA.transAxes, zorder=4))
    axA.add_patch(Ellipse((scx - sr_x * 0.12, scy + sr_y * 0.14), width=1.45 * sr_x, height=1.45 * sr_y,
                          fc="#F0FDFA", alpha=0.65, ec="none", transform=axA.transAxes, zorder=4.2))
    # Wireframe latitude/longitude arcs
    for wf_w, wf_h in [(2.0 * sr_x, 0.58 * sr_y), (1.10 * sr_x, 2.0 * sr_y), (1.92 * sr_x, 1.25 * sr_y)]:
        axA.add_patch(Ellipse((scx, scy), width=wf_w, height=wf_h, fc="none", ec="#14B8A6", lw=0.45, ls="--",
                              alpha=0.65, transform=axA.transAxes, zorder=4.5))
    # Navy in-distribution core cells inside the sphere
    for rad_f, n_ring in [(0.0, 1), (0.28, 6), (0.55, 11)]:
        if n_ring == 1:
            axA.scatter([scx], [scy], s=11, color="#0B4F6C", edgecolors="white", lw=0.25, transform=axA.transAxes, zorder=6)
        else:
            th = np.linspace(0, 2 * np.pi, n_ring, endpoint=False) + rad_f
            axA.scatter(scx + (rad_f * sr_x) * np.cos(th), scy + (rad_f * sr_y) * np.sin(th),
                        s=9.2, color="#0B4F6C", edgecolors="white", lw=0.22, transform=axA.transAxes, zorder=6)
    # Bright orange starburst OOD cells outside spherical threshold
    for ang_deg, mult in [(28, 1.25), (90, 1.22), (150, 1.26), (212, 1.25), (254, 1.23), (305, 1.25), (344, 1.23)]:
        ar = np.deg2rad(ang_deg)
        _draw_starburst(axA, scx + mult * sr_x * np.cos(ar), scy + mult * sr_y * np.sin(ar),
                        r_y=0.042, aspect=aspect, zorder=7)
    axA.text(0.374, 0.066, "Flag candidate OOD cells", transform=axA.transAxes, ha="center", va="center",
             fontsize=5.95, fontweight="bold", color="#0F5132", zorder=10)

    # ---- CARD 3: Multi-Cluster OOD Discovery + Diverging Bilateral Donor Support ----
    axA.add_patch(FancyBboxPatch((0.521, 0.445), 0.210, 0.320, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="white", ec="#C4B5FD", lw=0.65, transform=axA.transAxes, zorder=3))
    axA.text(0.626, 0.728, "Group-blind OOD clusters", transform=axA.transAxes, ha="center", va="center",
             fontsize=6.05, fontweight="bold", color="#5B21B6", zorder=10)
    ood_cl = [
        (0.576, 0.628, "#DB2777", "#9D174D"), (0.674, 0.628, "#EA580C", "#9A3412"),
        (0.576, 0.514, "#0D9488", "#115E59"), (0.674, 0.514, "#D97706", "#92400E"),
    ]
    for cx, cy, fcc, ecc in ood_cl:
        for ox, oy in [(-0.012, 0.022), (0.011, 0.018), (0.0, -0.018), (-0.013, -0.015), (0.014, -0.012)]:
            _draw_starburst(axA, cx + ox, cy + oy, r_y=0.028, aspect=aspect, n_pts=6,
                            fc=fcc, ec=ecc, lw=0.35, zorder=5)

    axA.add_patch(FancyBboxPatch((0.521, 0.110), 0.210, 0.310, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="white", ec="#C4B5FD", lw=0.65, transform=axA.transAxes, zorder=3))
    axA.text(0.626, 0.388, "Check donor support", transform=axA.transAxes, ha="center", va="center",
             fontsize=6.05, fontweight="bold", color="#4C1D95", zorder=10)
    # Diverging Control (left) vs Case (right) bilateral support diagram
    mid_x = 0.648
    axA.plot([mid_x, mid_x], [0.145, 0.345], color="#64748B", lw=0.75, transform=axA.transAxes, zorder=4)
    axA.text(mid_x - 0.032, 0.335, "Ctrl", transform=axA.transAxes, ha="center", va="center", fontsize=5.8, color="#0B4F6C", fontweight="bold", zorder=6)
    axA.text(mid_x + 0.036, 0.335, "Case", transform=axA.transAxes, ha="center", va="center", fontsize=5.8, color="#B91C1C", fontweight="bold", zorder=6)
    # Row 1: S_shared (strong both sides)
    axA.add_patch(FancyBboxPatch((mid_x - 0.052, 0.250), 0.048, 0.056, boxstyle="round,pad=0.0,rounding_size=0.008",
                                 fc="#0B4F6C", ec="none", transform=axA.transAxes, zorder=5))
    axA.add_patch(FancyBboxPatch((mid_x + 0.004, 0.250), 0.056, 0.056, boxstyle="round,pad=0.0,rounding_size=0.008",
                                 fc="#B91C1C", ec="none", transform=axA.transAxes, zorder=5))
    axA.text(0.556, 0.278, "S_shared", transform=axA.transAxes, ha="center", va="center", fontsize=5.7, fontweight="bold", color="#0B4F6C", zorder=6)
    # Row 2: S_insuff (absent/sparse control stub, strong case)
    axA.add_patch(FancyBboxPatch((mid_x - 0.015, 0.162), 0.012, 0.056, boxstyle="round,pad=0.0,rounding_size=0.006",
                                 fc="#E2E8F0", ec="#94A3B8", ls="--", lw=0.6, transform=axA.transAxes, zorder=5))
    axA.add_patch(FancyBboxPatch((mid_x + 0.004, 0.162), 0.068, 0.056, boxstyle="round,pad=0.0,rounding_size=0.008",
                                 fc="#EF4444", ec="#991B1B", lw=0.45, transform=axA.transAxes, zorder=5))
    axA.text(0.556, 0.190, "S_insuff", transform=axA.transAxes, ha="center", va="center", fontsize=5.7, fontweight="bold", color="#991B1B", zorder=6)
    axA.text(0.626, 0.066, "Shared vs single-arm states", transform=axA.transAxes, ha="center", va="center",
             fontsize=5.9, fontweight="bold", color="#4C1D95", zorder=10)

    # ---- CARD 4: Three Conserved Attribution Outcomes (Retaining 3rd Term!) ----
    pills = [
        (0.548, 0.215, "#FEF3C7", "#D97706", "#78350F", "Composition shift", "Proportion-driven", "comp"),
        (0.305, 0.215, "#DCFCE7", "#16A34A", "#14532D", "Within-state change", "Intrinsic state DE", "within"),
        (0.062, 0.215, "#E2E8F0", "#475569", "#0F172A", "Unidentifiable term", "Retain 3rd term · abstain", "abstain"),
    ]
    for (py, ph, pfc, pec, ptc, pt1, pt2, kind) in pills:
        axA.add_patch(FancyBboxPatch((0.773, py), 0.210, ph, boxstyle="round,pad=0.004,rounding_size=0.018",
                                     fc=pfc, ec=pec, lw=0.80, transform=axA.transAxes, zorder=4))
        _draw_outcome_icons(axA, 0.775, py, ph, aspect, kind, zorder=6)
        axA.text(0.908, py + ph * 0.67, pt1, transform=axA.transAxes, ha="center", va="center",
                 fontsize=6.15, fontweight="bold", color=ptc, zorder=10)
        axA.text(0.908, py + ph * 0.28, pt2, transform=axA.transAxes, ha="center", va="center",
                 fontsize=5.55, color=ptc, zorder=10)

    for x1, x2 in [(0.240, 0.256), (0.492, 0.508), (0.744, 0.760)]:
        _vec_arrow(axA, x1, 0.49, x2, 0.49, lw=1.25)


def _draw_fig6d_uniform_cards(axD, fig, no_ai: bool = False):
    axD.set_xlim(0, 1); axD.set_ylim(0, 1); axD.set_axis_off()
    fig.canvas.draw()
    bbox = axD.get_window_extent()
    aspect = bbox.width / max(bbox.height, 1.0)
    rng = np.random.default_rng(99)

    card_specs = [
        (0.006, 0.215, "#EEF6FC", "#D6E8F6", "#0B4F6C", 1, "Input"),
        (0.245, 0.258, "#F8FAFC", "#E2E8F0", "#0F766E", 2, "Select routing mode"),
        (0.527, 0.214, "#F5F3FF", "#EDE9FE", "#5B21B6", 3, "Three-way engine"),
        (0.765, 0.229, "#F1F6FA", "#DDEAF4", "#0B4F6C", 4, "Report outcomes"),
    ]
    for (x0, w, bg, hdr, col, num, title) in card_specs:
        axD.add_patch(FancyBboxPatch((x0, 0.03), w, 0.94, boxstyle="round,pad=0.005,rounding_size=0.024",
                                     fc=bg, ec=col, lw=0.88, transform=axD.transAxes, zorder=2))
        axD.add_patch(FancyBboxPatch((x0, 0.80), w, 0.17, boxstyle="round,pad=0.005,rounding_size=0.024",
                                     fc=hdr, ec=col, lw=0.58, transform=axD.transAxes, zorder=3))
        _true_circle_badge(axD, x0 + 0.021, 0.885, num, col, radius_y=0.050, fsz=6.6)
        axD.text(x0 + 0.044, 0.885, title, transform=axD.transAxes, ha="left", va="center",
                 fontsize=6.9, fontweight="bold", color=col, zorder=10)

    # ---- CARD 1: Heatmap Expression Matrix + Control/Case Donor Groups ----
    axD.text(0.113, 0.720, "Reference atlas + query\nDonor IDs & covariates", transform=axD.transAxes,
             ha="center", va="center", fontsize=6.05, fontweight="bold", color="#1E293B", zorder=10)
    # 6x6 vector heatmap matrix
    hm_x0, hm_y0, hm_w, hm_h = 0.022, 0.185, 0.108, 0.420
    hm_cols = ["#E0F2FE", "#BAE6FD", "#7DD3FC", "#38BDF8", "#0284C7", "#0B4F6C"]
    vals_hm = [
        [5, 4, 5, 1, 0, 1],
        [4, 5, 3, 0, 1, 0],
        [3, 4, 5, 1, 1, 0],
        [0, 1, 0, 5, 4, 3],
        [1, 0, 1, 4, 5, 4],
        [0, 1, 0, 3, 4, 5],
    ]
    cw, ch = hm_w / 6.0, hm_h / 6.0
    for r_i in range(6):
        for c_i in range(6):
            axD.add_patch(patches.Rectangle(
                (hm_x0 + c_i * cw, hm_y0 + (5 - r_i) * ch), cw * 0.92, ch * 0.90,
                fc=hm_cols[vals_hm[r_i][c_i]], ec="white", lw=0.35, transform=axD.transAxes, zorder=5,
            ))
    # Donor group silhouettes (Control navy row + Case crimson row)
    for dx_p in (-0.017, 0.0, 0.017):
        _draw_person_icon(axD, 0.174 + dx_p, 0.495, 0.145, aspect, "#0B4F6C", zorder=6)
        _draw_person_icon(axD, 0.174 + dx_p, 0.270, 0.145, aspect, "#B91C1C", zorder=6)
    axD.text(0.113, 0.095, "openkit_decompose_anndata()", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.75, fontweight="bold", color="#0B4F6C", zorder=10)

    # ---- CARD 2: Dual Converging Pathways (2A >92% Ref Coverage vs 2B Omitted/Shift) ----
    # 2A Upper pathway: >92% reference coverage -> closed mode (enable_ood=False)
    axD.add_patch(FancyBboxPatch((0.258, 0.425), 0.232, 0.340, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="#ECFDF5", ec="#16A34A", lw=0.80, transform=axD.transAxes, zorder=3))
    axD.text(0.374, 0.728, "2A  >92% ref cov. (enable_ood=False)", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.55, fontweight="bold", color="#14532D", zorder=10)
    c2a_x, c2a_y, r2a = 0.312, 0.555, 0.115
    axD.add_patch(Ellipse((c2a_x, c2a_y), width=2 * r2a / aspect, height=2 * r2a,
                          fc="white", ec="#16A34A", lw=0.80, ls="--", transform=axD.transAxes, zorder=4))
    for cx, cy, col in [(c2a_x - 0.014, c2a_y + 0.036, "#0D9488"), (c2a_x + 0.016, c2a_y + 0.016, "#15803D"),
                        (c2a_x - 0.004, c2a_y - 0.044, "#0B4F6C")]:
        axD.scatter(cx + rng.normal(0, 0.0048, 9), cy + rng.normal(0, 0.013, 9),
                    s=5.0, color=col, edgecolors="white", lw=0.15, transform=axD.transAxes, zorder=5)
    axD.text(0.424, 0.568, "Closed transfer\n& direct bilateral\nsupport check", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.65, color="#14532D", fontweight="bold", zorder=10)

    # 2B Lower pathway: Reference omission or platform shift -> OOD gate & multi-cluster
    axD.add_patch(FancyBboxPatch((0.258, 0.065), 0.232, 0.335, boxstyle="round,pad=0.004,rounding_size=0.018",
                                 fc="#FFF7ED", ec="#D97706", lw=0.80, transform=axD.transAxes, zorder=3))
    axD.text(0.374, 0.362, "2B  Omitted/shift (enable_ood=True)", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.55, fontweight="bold", color="#9A3412", zorder=10)
    # Mini assay microwell grid + arrow into circle with OOD starbursts
    gx0, gy0 = 0.268, 0.130
    for r_i in range(3):
        for c_i in range(3):
            axD.add_patch(patches.Rectangle((gx0 + c_i * 0.010, gy0 + r_i * 0.032), 0.008, 0.025,
                                            fc="#CBD5E1", ec="#475569", lw=0.4, transform=axD.transAxes, zorder=5))
    _vec_arrow(axD, 0.301, 0.180, 0.315, 0.180, color="#9A3412", lw=0.9)
    c2b_x, c2b_y, r2b = 0.355, 0.195, 0.110
    axD.add_patch(Ellipse((c2b_x, c2b_y), width=2 * r2b / aspect, height=2 * r2b,
                          fc="white", ec="#D97706", lw=0.80, transform=axD.transAxes, zorder=4))
    for cx, cy, col in [(c2b_x - 0.015, c2b_y - 0.022, "#0B4F6C"), (c2b_x + 0.014, c2b_y - 0.034, "#0D9488")]:
        axD.scatter(cx + rng.normal(0, 0.0045, 8), cy + rng.normal(0, 0.012, 8),
                    s=4.5, color=col, edgecolors="white", lw=0.15, transform=axD.transAxes, zorder=5)
    for ox, oy in [(-0.012, 0.045), (0.014, 0.048), (0.003, 0.015)]:
        _draw_starburst(axD, c2b_x + ox, c2b_y + oy, r_y=0.028, aspect=aspect, n_pts=4, zorder=6)
    axD.text(0.440, 0.205, "Spherical OOD &\nmulti-cluster\n(default)", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.65, color="#7C2D12", fontweight="bold", zorder=10)

    # ---- CARD 3: Support Rule + Optical Prism Splitting Total into 3 Conserved Rays ----
    axD.text(0.634, 0.728, "Unified 3-way OLS/WLS\n& EB-IUT (≤ 1.24e-14)", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.8, fontweight="bold", color="#4C1D95", zorder=10)
    # Compact support threshold pill cleanly above prism
    axD.add_patch(FancyBboxPatch((0.534, 0.568), 0.200, 0.104, boxstyle="round,pad=0.003,rounding_size=0.012",
                                 fc="#FFFBEB", ec="#D97706", lw=0.65, transform=axD.transAxes, zorder=5))
    axD.text(0.634, 0.620, "Large (n_arm≥20): 0.005\nSmall (default): 0.0", transform=axD.transAxes,
             ha="center", va="center", fontsize=5.75, fontweight="bold", color="#92400E", zorder=10)
    px, py_b, pw, ph = 0.634, 0.265, 0.088, 0.265
    # Incoming white/slate beam from left
    axD.add_patch(patches.Polygon(
        [[0.540, 0.375], [px - pw * 0.26, 0.410], [px - pw * 0.24, 0.388], [0.540, 0.358]],
        closed=True, fc="#94A3B8", ec="none", alpha=0.85, transform=axD.transAxes, zorder=4,
    ))
    # Three diverging colored output rays (amber shift, green within, slate unident)
    axD.add_patch(patches.Polygon(
        [[px + pw * 0.10, 0.415], [0.730, 0.505], [0.730, 0.460], [px + pw * 0.14, 0.402]],
        closed=True, fc="#D97706", ec="none", alpha=0.92, transform=axD.transAxes, zorder=4,
    ))
    axD.add_patch(patches.Polygon(
        [[px + pw * 0.14, 0.402], [0.730, 0.410], [0.730, 0.365], [px + pw * 0.18, 0.390]],
        closed=True, fc="#16A34A", ec="none", alpha=0.92, transform=axD.transAxes, zorder=4,
    ))
    axD.add_patch(patches.Polygon(
        [[px + pw * 0.18, 0.390], [0.730, 0.315], [0.730, 0.270], [px + pw * 0.22, 0.378]],
        closed=True, fc="#475569", ec="none", alpha=0.90, transform=axD.transAxes, zorder=4,
    ))
    # Glass prism triangle
    axD.add_patch(patches.Polygon(
        [[px - pw / 2, py_b], [px + pw / 2, py_b], [px, py_b + ph]],
        closed=True, fc="#E0F2FE", ec="#0B4F6C", lw=1.05, alpha=0.82, transform=axD.transAxes, zorder=6,
    ))
    # Balance beam & fulcrum underneath prism (exact conservation)
    axD.plot([px - pw * 0.62, px + pw * 0.62], [py_b - 0.022, py_b - 0.022],
             color="#334155", lw=1.45, transform=axD.transAxes, zorder=6)
    axD.add_patch(patches.Polygon(
        [[px - 0.018, py_b - 0.090], [px + 0.018, py_b - 0.090], [px, py_b - 0.022]],
        closed=True, fc="#64748B", ec="#334155", lw=0.7, transform=axD.transAxes, zorder=6,
    ))
    axD.text(0.634, 0.088, r"$\hat{\beta}_{\mathrm{total}}\equiv\hat{\beta}_{\mathrm{shift}}+\hat{\beta}_{\mathrm{within}}+\hat{\beta}_{\mathrm{unid}}$",
             transform=axD.transAxes, ha="center", va="center", fontsize=6.6, fontweight="bold", color="#4C1D95", zorder=10)

    # ---- CARD 4: Three Actionable Outcomes with Icons ----
    pills = [
        (0.545, 0.215, "#FEF3C7", "#D97706", "#78350F", "Composition shift", "Proportion-driven", "comp"),
        (0.302, 0.215, "#DCFCE7", "#16A34A", "#14532D", "Within-state change", "Intrinsic DE target", "within"),
        (0.060, 0.215, "#E2E8F0", "#475569", "#0F172A", "Abstain on call", "Retain S_insuff · audit", "abstain"),
    ]
    for (py, ph, pfc, pec, ptc, pt1, pt2, kind) in pills:
        axD.add_patch(FancyBboxPatch((0.777, py), 0.205, ph, boxstyle="round,pad=0.004,rounding_size=0.018",
                                     fc=pfc, ec=pec, lw=0.80, transform=axD.transAxes, zorder=4))
        _draw_outcome_icons(axD, 0.778, py, ph, aspect, kind, zorder=6)
        axD.text(0.909, py + ph * 0.67, pt1, transform=axD.transAxes, ha="center", va="center",
                 fontsize=6.2, fontweight="bold", color=ptc, zorder=10)
        axD.text(0.909, py + ph * 0.28, pt2, transform=axD.transAxes, ha="center", va="center",
                 fontsize=5.55, color=ptc, zorder=10)

    # Forked entry (1 -> 2A & 2B), converged entry (2A & 2B -> 3), and output (3 -> 4)
    _vec_arrow(axD, 0.223, 0.56, 0.255, 0.60, color="#15803D", lw=1.15)
    _vec_arrow(axD, 0.223, 0.40, 0.255, 0.24, color="#C2410C", lw=1.15)
    _vec_arrow(axD, 0.493, 0.58, 0.524, 0.50, color="#15803D", lw=1.15)
    _vec_arrow(axD, 0.493, 0.23, 0.524, 0.39, color="#C2410C", lw=1.15)
    _vec_arrow(axD, 0.743, 0.49, 0.763, 0.49, color="#0B4F6C", lw=1.25)


# ==============================================================================
# FIGURE 1 (170.0 x 172.0 mm, 5 PANELS A-E -> Fig + Caption <= 212 mm!)
#   NEW Panel E: 5-Seed Paired Wilk Seq-Well Anchor Off -> On showing BOTH
#   OOD trigger rates (Dist & All-Query Union) AND Attribution FAR@10%
#   (1-Bin down 7.5->4.9% AND Multi-Cluster up 1.3->2.9% across all 5 seeds!).
# ==============================================================================

def build_figure_1(no_ai: bool = False):
    H_MM = 172.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    # Native aspect 2.808: w_frac=0.920 -> 156.4 mm -> h = 55.7 mm -> h_frac = 0.3238
    axA = fig.add_axes([0.042, 0.640, 0.920, 0.3238])
    axB = fig.add_axes([0.025, 0.402, 0.955, 0.178])
    axC = fig.add_axes([0.112, 0.064, 0.202, 0.252])
    axD = fig.add_axes([0.392, 0.064, 0.242, 0.252])
    axE1 = fig.add_axes([0.718, 0.204, 0.264, 0.112])
    axE2 = fig.add_axes([0.718, 0.064, 0.264, 0.112])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.008, 0.594)
    grid_label(fig, "C", 0.008, 0.370)
    grid_label(fig, "D", 0.335, 0.370)
    grid_label(fig, "E", 0.654, 0.370)

    if no_ai:
        _draw_fig1a_pure_vector(axA, fig)
    else:
        img1 = np.array(Image.open(V17 / "V20_NanoBanana_Fig1A_NoText.png"))
        axA.imshow(img1, extent=[0, 1, 0, 1], aspect="auto", interpolation="lanczos", zorder=1)
        axA.set_xlim(0, 1); axA.set_ylim(0, 1); axA.set_axis_off()
        fig.canvas.draw()

        for (bx, tx, num, title, col) in [
            (0.036, 0.138, 1, "Reference & Query", "#0B4F6C"),
            (0.286, 0.388, 2, "Spherical OOD Gate", "#0F766E"),
            (0.536, 0.638, 3, "OOD & Support Split", "#6D28D9"),
            (0.786, 0.888, 4, "Theorem 2 EB-IUT", "#0B4F6C"),
        ]:
            _true_circle_badge(axA, bx, 0.875, num, col, radius_y=0.056, fsz=6.8)
            axA.text(tx, 0.875, title, transform=axA.transAxes, ha="center", va="center",
                     fontsize=7.1, fontweight="bold", color=col, zorder=10)

        pill = dict(boxstyle="round,pad=0.13", fc="white", ec="none", alpha=0.90)
        axA.text(0.124, 0.728, r"Ref ($K_{\mathrm{ref}}$, 1.2k HVGs)", transform=axA.transAxes,
                 ha="center", va="top", fontsize=6.35, fontweight="bold", color="#0B4F6C", bbox=pill, zorder=10)
        axA.text(0.124, 0.044, r"CP10K | $X=[1,\mathrm{cond},Z]$", transform=axA.transAxes,
                 ha="center", va="bottom", fontsize=6.3, fontweight="bold", color="#1E293B", bbox=pill, zorder=10)

        axA.text(0.375, 0.048, r"5-head (G1–G5) | $q_{98}$ recenter" + "\n" + r"$d_{\cos}>\tau_{\mathrm{q}}$ or $\max p<0.55$",
                 transform=axA.transAxes, ha="center", va="bottom", fontsize=6.2, fontweight="bold", color="#0F5132",
                 bbox=dict(boxstyle="round,pad=0.13", fc="white", ec="#0F766E", lw=0.6, alpha=0.94), zorder=10)

        axA.text(0.625, 0.728, r"Harmony (≤15 PCs) $\rightarrow k_{\mathrm{ood}}$", transform=axA.transAxes,
                 ha="center", va="top", fontsize=6.3, fontweight="bold", color="#4C1D95", bbox=pill, zorder=10)
        axA.text(0.625, 0.046, r"$S_{\mathrm{shared}}$ vs $S_{\mathrm{insuff}}$ (abstain)", transform=axA.transAxes,
                 ha="center", va="bottom", fontsize=6.25, fontweight="bold", color="#7C2D12", bbox=pill, zorder=10)

        axA.text(0.906, 0.654, "Composition", transform=axA.transAxes, ha="center", va="center", fontsize=6.5, fontweight="bold", color="#7C2D12", zorder=10)
        axA.text(0.906, 0.582, r"$\mathrm{FDR}_{\mathrm{sh}}\leq 0.05$", transform=axA.transAxes, ha="center", va="center", fontsize=6.2, color="#7C2D12", zorder=10)

        axA.text(0.906, 0.442, "Within-State", transform=axA.transAxes, ha="center", va="center", fontsize=6.5, fontweight="bold", color="#14532D", zorder=10)
        axA.text(0.906, 0.370, r"$\mathrm{FDR}_{\mathrm{wi}}\leq 0.05$ (1×)", transform=axA.transAxes, ha="center", va="center", fontsize=6.15, color="#14532D", zorder=10)

        axA.text(0.906, 0.232, "Abstain", transform=axA.transAxes, ha="center", va="center", fontsize=6.5, fontweight="bold", color="#334155", zorder=10)
        axA.text(0.906, 0.160, r"$S_{\mathrm{insuff}}$ / null", transform=axA.transAxes, ha="center", va="center", fontsize=6.2, color="#334155", zorder=10)

    fig.text(0.502, 0.990,
             "OpenKit: Open-Set Three-Way Attribution with Explicit Unidentifiable Isolation & Covariate-Adjusted Empirical Bayes",
             ha="center", va="top", fontsize=7.65, fontweight="bold", color="#0B4F6C")
    fig.text(0.502, 0.614,
             r"Proposition 2 Exact Conservation ($\leq 1.24\times 10^{-14}$ under $X=[1,\mathrm{cond},Z]$):   "
             + r"$\hat{\beta}_{\mathrm{total}}(g) \equiv \hat{\beta}_{\mathrm{shift}}(g) + \hat{\beta}_{\mathrm{within}}(g) + \hat{\beta}_{\mathrm{unident}}(g;\,S_{\mathrm{insuff}})$",
             ha="center", va="center", fontsize=7.0, fontweight="bold", color="#0F172A",
             bbox=dict(boxstyle="round,pad=0.22", fc="#F4F8FB", ec="#CBD5E1", lw=0.6))

    # ---- Panel B: Conceptual Toy Example (Explicitly Marked "Illustrative split"!) ----
    axB.set_xlim(0, 1); axB.set_ylim(0, 1); axB.set_axis_off()
    axB.text(0.50, 0.99, r"Why a Third Term ($S_{\mathrm{insuff}}$) Is Needed When a Pathology State Appears Only in Cases",
             transform=axB.transAxes, ha="center", va="top", fontsize=7.8, fontweight="bold", color="#0F172A")

    axB.add_patch(FancyBboxPatch((0.008, 0.03), 0.305, 0.80, boxstyle="round,pad=0.008,rounding_size=0.024",
                                 fc="#F8FAFC", ec="#475569", lw=0.72, transform=axB.transAxes, zorder=2))
    axB.text(0.160, 0.76, "1. Observed Multi-Donor Cohort", transform=axB.transAxes, ha="center", va="center",
             fontsize=6.9, fontweight="bold", color="#0F172A", zorder=5)
    axB.text(0.024, 0.55, "Control:", transform=axB.transAxes, ha="left", va="center", fontsize=6.4, fontweight="bold", color="#334155", zorder=5)
    axB.add_patch(patches.Rectangle((0.098, 0.48), 0.095, 0.14, fc="#94A3B8", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.193, 0.48), 0.095, 0.14, fc="#64748B", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.text(0.145, 0.55, "S1 (50%)", transform=axB.transAxes, ha="center", va="center", fontsize=6.0, color="white", fontweight="bold", zorder=6)
    axB.text(0.240, 0.55, "S2 (50%)", transform=axB.transAxes, ha="center", va="center", fontsize=6.0, color="white", fontweight="bold", zorder=6)
    axB.text(0.024, 0.33, "Case:", transform=axB.transAxes, ha="left", va="center", fontsize=6.4, fontweight="bold", color="#991B1B", zorder=5)
    axB.add_patch(patches.Rectangle((0.098, 0.26), 0.076, 0.14, fc="#94A3B8", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.174, 0.26), 0.066, 0.14, fc="#64748B", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.240, 0.26), 0.058, 0.14, fc="#D95F02", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.text(0.136, 0.33, "S1", transform=axB.transAxes, ha="center", va="center", fontsize=6.0, color="white", fontweight="bold", zorder=6)
    axB.text(0.207, 0.33, "S2", transform=axB.transAxes, ha="center", va="center", fontsize=6.0, color="white", fontweight="bold", zorder=6)
    axB.text(0.269, 0.33, "S3*", transform=axB.transAxes, ha="center", va="center", fontsize=6.1, color="white", fontweight="bold", zorder=6)
    axB.text(0.160, 0.12, r"S3*-exclusive ($\mu_{\mathrm{S1}}=\mu_{\mathrm{S2}}=0$); S3* case-only (+2.0)",
             transform=axB.transAxes, ha="center", va="center", fontsize=5.75, color="#334155", zorder=5)

    axB.add_patch(FancyBboxPatch((0.348, 0.03), 0.305, 0.80, boxstyle="round,pad=0.008,rounding_size=0.024",
                                 fc="#FEF2F2", ec="#B2182B", lw=0.78, transform=axB.transAxes, zorder=2))
    axB.text(0.500, 0.76, r"2. Forced 2-Way (No $S_{\mathrm{insuff}}$; illustrative split)", transform=axB.transAxes, ha="center", va="center",
             fontsize=6.65, fontweight="bold", color="#991B1B", zorder=5)
    axB.add_patch(patches.Rectangle((0.370, 0.44), 0.130, 0.17, fc="#D97706", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.500, 0.44), 0.130, 0.17, fc="#B2182B", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.text(0.435, 0.525, r"$\hat{\beta}_{\mathrm{shift}}$ (e.g. +1.0)", transform=axB.transAxes, ha="center", va="center", fontsize=6.1, color="white", fontweight="bold", zorder=6)
    axB.text(0.565, 0.525, r"$\hat{\beta}_{\mathrm{within}}$ (e.g. +1.0)", transform=axB.transAxes, ha="center", va="center", fontsize=6.1, color="white", fontweight="bold", zorder=6)
    axB.text(0.500, 0.30, "No control mean for S3* → anchor-dependent leak",
             transform=axB.transAxes, ha="center", va="center", fontsize=6.05, color="#7F1D1D", zorder=5)
    axB.text(0.500, 0.12, "Result: Spurious Shift / Within-State False Call",
             transform=axB.transAxes, ha="center", va="center", fontsize=6.2, fontweight="bold", color="#991B1B", zorder=5)

    axB.add_patch(FancyBboxPatch((0.688, 0.03), 0.304, 0.80, boxstyle="round,pad=0.008,rounding_size=0.024",
                                 fc="#EEF6FA", ec="#0B4F6C", lw=0.82, transform=axB.transAxes, zorder=2))
    axB.text(0.840, 0.76, r"3. OpenKit 3-Way (Isolates $S_{\mathrm{insuff}}$)", transform=axB.transAxes, ha="center", va="center",
             fontsize=6.8, fontweight="bold", color="#0B4F6C", zorder=5)
    axB.add_patch(patches.Rectangle((0.710, 0.44), 0.048, 0.17, fc="#CBD5E1", ec="#64748B", lw=0.5, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.762, 0.44), 0.048, 0.17, fc="#CBD5E1", ec="#64748B", lw=0.5, transform=axB.transAxes, zorder=4))
    axB.add_patch(patches.Rectangle((0.816, 0.44), 0.156, 0.17, fc="#0B4F6C", ec="white", lw=0.6, transform=axB.transAxes, zorder=4))
    axB.text(0.734, 0.525, "0", transform=axB.transAxes, ha="center", va="center", fontsize=6.2, color="#334155", fontweight="bold", zorder=6)
    axB.text(0.786, 0.525, "0", transform=axB.transAxes, ha="center", va="center", fontsize=6.2, color="#334155", fontweight="bold", zorder=6)
    axB.text(0.894, 0.525, r"$\hat{\beta}_{\mathrm{unident}}$ (+2.0)", transform=axB.transAxes, ha="center", va="center", fontsize=6.3, color="white", fontweight="bold", zorder=6)
    axB.text(0.840, 0.30, r"S3* $\in S_{\mathrm{insuff}}$ (<2 Ctrl donors) → exact isolation",
             transform=axB.transAxes, ha="center", va="center", fontsize=6.1, color="#0B4F6C", zorder=5)
    axB.text(0.840, 0.12, r"Result: $\hat{\beta}_{\mathrm{sh}}=\hat{\beta}_{\mathrm{wi}}=0$ → Clean Abstention",
             transform=axB.transAxes, ha="center", va="center", fontsize=6.2, fontweight="bold", color="#0F5132", zorder=5)

    _vec_arrow(axB, 0.316, 0.45, 0.345, 0.45, color="#991B1B", lw=1.2)
    _vec_arrow(axB, 0.656, 0.45, 0.685, 0.45, color="#0B4F6C", lw=1.2)

    # ---- Panel C: Paired 2-Way vs 3-Way (S_insuff) — Single-Thread Official SSOT ----
    b23 = pd.read_csv(V30 / "V30_BMMC_2Way_vs_3Way_Emerg4_SingleThread_Official.tsv", sep="\t")
    emg = b23.groupby("Method")["Unident_FalseCall_Cov20"].mean() * 100.0
    bases = ["OpenKit", "Scanpy", "CellTypist", "Harmony", "Simple_1Bin", "SingleR", "Hard_LogReg"]
    nice_b = ["OpenKit", "Scanpy", "CellTypist", "Harmony", "Simple 1-Bin", "SingleR", "Hard LogReg"]
    v2w = [float(emg.loc[f"{b}_2Way"]) for b in bases]
    v3w = [float(emg.loc[f"{b}_3Way"]) for b in bases]
    yb = np.arange(len(bases)); soft_grid(axC, "x")
    for yi, (a2, a3) in enumerate(zip(v2w, v3w)):
        axC.plot([a3, a2], [yi, yi], color="#94A3B8", lw=1.35, zorder=2)
    for yi, (a2, a3) in enumerate(zip(v2w, v3w)):
        if a2 - a3 > 1.0:
            axC.scatter([a2], [yi], s=28, color="#B2182B", zorder=4, label="2-Way" if yi == 0 else None)
            axC.scatter([a3], [yi], s=30, marker="D", color="#0B4F6C", zorder=5, label="3-Way (S_insuff)" if yi == 0 else None)
            axC.text(a3 - 1.15, yi, f"{a3:.1f}", va="center", ha="right", fontsize=5.85,
                     fontweight="bold" if yi == 0 else "normal", color="#0B4F6C")
            axC.text(a2 + 1.05, yi, f"{a2:.1f}", va="center", ha="left", fontsize=5.85, color="#991B1B")
        else:
            axC.scatter([a2], [yi], s=42, facecolors="none", edgecolors="#B2182B", lw=1.2, zorder=4)
            axC.scatter([a3], [yi], s=18, marker="D", color="#0B4F6C", zorder=5)
            axC.text(max(a2, a3) + 1.55, yi, f"{a3:.1f}/{a2:.1f}", va="center", ha="left", fontsize=5.75, color="#475569")
    axC.set_yticks(yb); axC.set_yticklabels(nice_b, fontsize=6.05); axC.invert_yaxis()
    axC.set_xlim(0.2, 29.5); axC.set_xticks([5, 10, 15, 20, 25])
    axC.set_xlabel("Emergent false calls @20% (%)", fontsize=6.5)
    axC.set_title("3-Way Gain (4 omit combos)", pad=17, fontsize=7.2)
    axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=5.85, handletextpad=0.2, columnspacing=0.45)

    # ---- Panel D: LOCKED SINGLE-THREAD BMMC 2x2 ABLATION (UNIFORM LEGEND-FAITHFUL FOLD COLORS!) ----
    df_fac = pd.read_csv(V17 / "V22_Table1C_BMMC_SameModel_2x2_LockedEnv.tsv", sep="\t")
    df_cp = pd.read_csv(V17 / "V22_Table1D_CrossPlatform_SameModel_2x2_MultiSeed.tsv", sep="\t")
    om_fac = df_fac[(df_fac["RefRegime"] != "Complete_Ref") & (df_fac["Scenario"] != "CaseOnly_EmergentState")]
    piv = (om_fac.groupby(["Method", "Fold"])["FAR_cov10"].mean().unstack() * 100.0)
    ord_d = [
        ("1_Closed_NoOOD", "Closed"),
        ("2_AnchorOff_1Bin", "1-Bin\nOff"),
        ("3_AnchorOn_1Bin", "1-Bin\nOn"),
        ("4_AnchorOff_MultiCluster", "Multi\nOff"),
        ("5_AnchorOn_MultiCluster", "Multi\nOn"),
    ]
    xd = np.arange(len(ord_d)); soft_grid(axD, "y")
    fa_d = [float(piv.loc[k, "FoldA_TestD6toD9"]) for k, _ in ord_d]
    fb_d = [float(piv.loc[k, "FoldB_TestD2toD5"]) for k, _ in ord_d]
    axD.bar(xd - 0.20, fa_d, width=0.33, color="#0B4F6C", alpha=0.92, zorder=4)
    axD.bar(xd + 0.20, fb_d, width=0.31, color="#CBD5E1", edgecolor="#475569", lw=0.6, zorder=3)
    for xi, (va, vb) in enumerate(zip(fa_d, fb_d)):
        if xi >= 3:
            # Stagger cleanly so adjacent near-baseline labels never merge visually
            axD.text(xi - 0.08, va + 2.4, f"{va:.1f}", ha="right", va="bottom", fontsize=5.8,
                     fontweight="bold" if xi == 4 else "normal", color="#0B4F6C" if xi == 4 else "#0F172A")
            axD.text(xi + 0.08, vb + 1.0, f"{vb:.1f}", ha="left", va="bottom", fontsize=5.8, color="#475569")
        else:
            axD.text(xi - 0.20, va + 1.2, f"{va:.1f}", ha="center", va="bottom", fontsize=5.85, color="#0F172A")
            axD.text(xi + 0.20, vb + 1.2, f"{vb:.1f}", ha="center", va="bottom", fontsize=5.8, color="#475569")
    axD.set_xticks(xd); axD.set_xticklabels([x[1] for x in ord_d], fontsize=6.15)
    axD.set_ylabel("BMMC 16-Omit FAR@10% (%)", fontsize=6.6); axD.set_ylim(0, 54)
    axD.set_title("BMMC 2×2 + Closed", pad=17, fontsize=7.4)
    axD.legend(handles=[
        patches.Patch(color="#0B4F6C", label="Fold A"),
        patches.Patch(facecolor="#CBD5E1", edgecolor="#475569", lw=0.6, label="Fold B"),
    ], loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=6.05, handletextpad=0.25, columnspacing=0.6)

    # ---- Panel E (NEW!): 5-SEED PAIRED WILK SEQ-WELL (OOD GATES + ATTRIBUTION FAR@10%) ----
    w5 = df_cp[df_cp["Regime"] == "Wilk_SeqWell_AuthorCoarse13"].copy()
    seeds = sorted(w5["Seed"].unique().tolist())

    # E1 (Top): Distance Gate OOD & All-Query Union OOD across all 5 seeds
    soft_grid(axE1, "y")
    d_off_s, d_on_s, u_off_s, u_on_s = [], [], [], []
    for sd in seeds:
        sub = w5[w5["Seed"] == sd].set_index("Method")
        doff, don = float(sub.loc["2_AnchorOff_1Bin", "OOD_Dist_Pct"]), float(sub.loc["3_AnchorOn_1Bin", "OOD_Dist_Pct"])
        uoff, uon = float(sub.loc["2_AnchorOff_1Bin", "OOD_Union_Pct"]), float(sub.loc["3_AnchorOn_1Bin", "OOD_Union_Pct"])
        d_off_s.append(doff); d_on_s.append(don); u_off_s.append(uoff); u_on_s.append(uon)
        axE1.plot([0.0, 1.0], [doff, don], color="#0B4F6C", lw=0.95, alpha=0.60, zorder=3)
        axE1.plot([0.0, 1.0], [uoff, uon], color="#D95F02", lw=0.95, alpha=0.60, zorder=3)
    axE1.scatter(np.zeros(len(seeds)), d_off_s, s=16, color="#0B4F6C", zorder=5, label="Dist gate")
    axE1.scatter(np.ones(len(seeds)), d_on_s, s=16, color="#0B4F6C", zorder=5)
    axE1.scatter(np.zeros(len(seeds)), u_off_s, s=16, marker="D", color="#D95F02", zorder=5, label="All-query union")
    axE1.scatter(np.ones(len(seeds)), u_on_s, s=16, marker="D", color="#D95F02", zorder=5)
    axE1.text(-0.07, np.mean(d_off_s) - 2.2, f"{np.mean(d_off_s):.1f}%", ha="right", va="center", fontsize=5.95, fontweight="bold", color="#0B4F6C")
    axE1.text(1.07, np.mean(d_on_s), f"{np.mean(d_on_s):.1f}%", ha="left", va="center", fontsize=5.95, fontweight="bold", color="#0B4F6C")
    axE1.text(-0.07, np.mean(u_off_s) + 2.4, f"{np.mean(u_off_s):.1f}%", ha="right", va="center", fontsize=5.95, fontweight="bold", color="#D95F02")
    axE1.text(1.07, np.mean(u_on_s), f"{np.mean(u_on_s):.1f}%", ha="left", va="center", fontsize=5.95, fontweight="bold", color="#D95F02")
    axE1.set_xlim(-0.46, 1.46); axE1.set_ylim(-2, 35); axE1.set_yticks([0, 15, 30])
    axE1.set_xticks([0, 1]); axE1.set_xticklabels([])
    axE1.set_ylabel("OOD (%)", fontsize=6.4, labelpad=2)
    axE1.set_title("Wilk Seq-Well (5 Seeds)", pad=17, fontsize=7.4)
    axE1.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=5.85, handletextpad=0.15, columnspacing=0.45)

    # E2 (Bottom): 1-Bin FAR@10% (↓), Multi-Cluster FAR@10% (↑), and Closed_NoOOD reference across 5 seeds!
    soft_grid(axE2, "y")
    b1_off_s, b1_on_s, mc_off_s, mc_on_s = [], [], [], []
    cl_mean = float(w5[w5["Method"] == "1_Closed_NoOOD"]["FAR_cov10"].mean()) * 100.0
    axE2.axhline(cl_mean, color="#64748B", ls=":", lw=0.95, zorder=2, label=f"Closed ({cl_mean:.1f}%)")
    for sd in seeds:
        sub = w5[w5["Seed"] == sd].set_index("Method")
        b1o, b1n = float(sub.loc["2_AnchorOff_1Bin", "FAR_cov10"]) * 100.0, float(sub.loc["3_AnchorOn_1Bin", "FAR_cov10"]) * 100.0
        mco, mcn = float(sub.loc["4_AnchorOff_MultiCluster", "FAR_cov10"]) * 100.0, float(sub.loc["5_AnchorOn_MultiCluster", "FAR_cov10"]) * 100.0
        b1_off_s.append(b1o); b1_on_s.append(b1n); mc_off_s.append(mco); mc_on_s.append(mcn)
        axE2.plot([0.0, 1.0], [b1o, b1n], color="#D49B00", lw=0.95, alpha=0.65, zorder=3)
        axE2.plot([0.0, 1.0], [mco, mcn], color="#1B9E77", lw=0.95, alpha=0.72, zorder=4)
    axE2.scatter(np.zeros(len(seeds)), b1_off_s, s=16, marker="^", color="#D49B00", zorder=5, label="1-Bin (↓)")
    axE2.scatter(np.ones(len(seeds)), b1_on_s, s=16, marker="^", color="#D49B00", zorder=5)
    axE2.scatter(np.zeros(len(seeds)), mc_off_s, s=16, marker="o", color="#1B9E77", zorder=6, label="Multi-Cl. (↑)")
    axE2.scatter(np.ones(len(seeds)), mc_on_s, s=16, marker="o", color="#1B9E77", zorder=6)
    axE2.text(-0.07, np.mean(b1_off_s), f"{np.mean(b1_off_s):.1f}%", ha="right", va="center", fontsize=5.85, fontweight="bold", color="#9E7022")
    axE2.text(1.07, np.mean(b1_on_s) + 0.3, f"{np.mean(b1_on_s):.1f}%", ha="left", va="center", fontsize=5.85, fontweight="bold", color="#9E7022")
    axE2.text(-0.07, np.mean(mc_off_s), f"{np.mean(mc_off_s):.1f}%", ha="right", va="center", fontsize=5.85, fontweight="bold", color="#0F766E")
    axE2.text(1.07, np.mean(mc_on_s) + 0.25, f"{np.mean(mc_on_s):.1f}%", ha="left", va="center", fontsize=5.85, fontweight="bold", color="#0F766E",
              bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.92), zorder=8)
    axE2.set_xlim(-0.46, 1.46); axE2.set_ylim(-0.4, 13.0); axE2.set_yticks([0, 5, 10])
    axE2.set_xticks([0, 1]); axE2.set_xticklabels(["Anc Off", "Anc On"], fontsize=6.3)
    axE2.set_ylabel("FAR@10% (%)", fontsize=6.4, labelpad=2)
    axE2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CBD5E1", fontsize=5.7, handletextpad=0.15, borderpad=0.18, labelspacing=0.10)

    # Pure-vector no_ai=True is now the PRIMARY Springer Nature / Genome Biology submission figure!
    save_fig_exact(fig, FIG_DIR if no_ai else NOAI_DIR, "Figure_1" if no_ai else "Figure_1_illustrated", make_tif=no_ai)


# ==============================================================================
# FIGURE 2 (170.0 x 166.0 mm, 5 PANELS A-E -> Fig + Caption <= 216 mm!)
# ==============================================================================

def build_figure_2():
    H_MM = 166.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA = fig.add_axes([0.052, 0.708, 0.345, 0.252])
    axB = fig.add_axes([0.555, 0.708, 0.355, 0.252])
    caxB = fig.add_axes([0.922, 0.724, 0.015, 0.218])
    axC = fig.add_axes([0.175, 0.360, 0.400, 0.224])
    axE = fig.add_axes([0.175, 0.058, 0.400, 0.224])
    axD = fig.add_axes([0.665, 0.072, 0.315, 0.464])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.440, 0.992)
    grid_label(fig, "C", 0.008, 0.635)
    grid_label(fig, "D", 0.595, 0.608)
    grid_label(fig, "E", 0.008, 0.316)

    z = np.load(V17 / "V18_BMMC_v2_Live_UMAP_Confusion.npz", allow_pickle=True)
    um = z["umap"]; yt = z["y_true"]; is_ood = z["is_ood"]; tnames = list(z["true_names"])
    nice_st = {"B_Lineage": "B*", "CD4_T": "CD4 T", "CD8_T": "CD8 T", "Erythroid": "Eryth",
               "HSPC_Progenitor": "HSPC", "Myeloid_Mono_DC": "Myeloid*", "NK": "NK"}
    st_cols = ["#C51B7D", "#3B82F6", "#0B4F6C", "#B2182B", "#D49B00", "#D95F02", "#1B9E77"]
    um_offsets = {"CD4_T": (3.2, 1.5), "CD8_T": (-2.4, -2.5)}
    for k, s in enumerate(tnames):
        m = (yt == k)
        axA.scatter(um[m, 0], um[m, 1], s=2.2, color=st_cols[k % len(st_cols)], alpha=0.80, edgecolors="none", rasterized=True)
        cx, cy = float(np.median(um[m, 0])), float(np.median(um[m, 1]))
        if s in um_offsets:
            dx, dy = um_offsets[s]
            axA.annotate(nice_st.get(s, s), xy=(cx, cy), xytext=(cx + dx, cy + dy),
                         fontsize=6.4, fontweight="bold", ha="center", va="center", color="#0F172A",
                         bbox=dict(boxstyle="round,pad=0.13", fc="white", ec=st_cols[k], lw=0.6, alpha=0.92),
                         arrowprops=dict(arrowstyle="-", lw=0.6, color=st_cols[k]))
        else:
            axA.text(cx, cy, nice_st.get(s, s), fontsize=6.4, fontweight="bold", ha="center", va="center",
                     color="#0F172A", bbox=dict(boxstyle="round,pad=0.13", fc="white", ec=st_cols[k], lw=0.6, alpha=0.90))
    axA.scatter(um[is_ood, 0], um[is_ood, 1], s=5.2, facecolors="none", edgecolors="#0F172A", lw=0.28, alpha=0.35, rasterized=True)
    frame_panel(axA); axA.set_xticks([]); axA.set_yticks([])
    axA.set_xlabel("UMAP 1", fontsize=7.1); axA.set_ylabel("UMAP 2", fontsize=7.1)
    axA.set_title("BMMC Fold A (D6–D9; Omit Myeloid* + B*)", pad=5, fontsize=7.8)
    ood_proxy = plt.Line2D([0], [0], marker="o", linestyle="none", markersize=4.8,
                           markerfacecolor="none", markeredgecolor="#0F172A", markeredgewidth=0.95, label="OpenKit OOD")
    axA.legend(handles=[ood_proxy], loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CBD5E1", fontsize=6.4)

    cm = z["cm"].astype(float); pnames = list(z["pred_names"]); k_ref = int(z["k_ref"])
    row_n = cm.sum(axis=1).astype(int)
    rp = cm / np.maximum(cm.sum(axis=1, keepdims=True), 1.0) * 100.0
    im = axB.imshow(rp, cmap="YlGnBu", aspect="auto", vmin=0, vmax=100)
    axB.axvline(k_ref - 0.5, color="#D95F02", lw=1.35, ls="--")
    axB.set_yticks(range(len(tnames)))
    axB.set_yticklabels([f"{nice_st.get(s, s)} (n={n:,})" for s, n in zip(tnames, row_n)], fontsize=6.5)
    axB.set_xticks(range(len(pnames)))
    axB.set_xticklabels([s if s.startswith("OOD_") else nice_st.get(s, s).replace("_", "") for s in pnames], rotation=35, ha="right", fontsize=6.3)
    axB.set_ylabel("134-ADT lineage", labelpad=2, fontsize=7.0); axB.set_xlabel("OpenKit state (Ref | OOD subclusters)", fontsize=7.0)
    axB.set_title("Fold A Routing: Omitted Lineages → OOD", pad=5, fontsize=7.8)
    for i in range(rp.shape[0]):
        for j in range(rp.shape[1]):
            v = rp[i, j]
            if v >= 4.0:
                axB.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.3,
                         color="white" if v > 55 else "#0F172A", fontweight="bold" if (j >= k_ref or v >= 50) else "normal")
    cb = fig.colorbar(im, cax=caxB); cb.set_label("Row %", fontsize=6.6); cb.ax.tick_params(labelsize=6.3)

    c1 = pd.read_csv(V30 / "V30_BMMC_30Combos_SingleThread_Official.tsv", sep="\t")
    t2 = pd.read_csv(V17 / "V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv", sep="\t")
    def _get_fold_table(flt_c1, flt_t2):
        return (c1[flt_c1].groupby(["Method", "Fold"])["FAR_cov10"].mean().unstack() * 100.0,
                t2[flt_t2].groupby(["Method", "Fold"])["FAR_cov10"].mean().unstack() * 100.0)

    fc_om, ft_om = _get_fold_table(
        (c1["RefRegime"] != "Complete_Ref") & (c1["Scenario"] != "CaseOnly_EmergentState"),
        (t2["RefRegime"] != "Complete_Ref") & (t2["Scenario"] != "CaseOnly_EmergentState"),
    )
    fc_cp, ft_cp = _get_fold_table(c1["RefRegime"] == "Complete_Ref", t2["RefRegime"] == "Complete_Ref")

    meth_order = [
        ("OpenKit", "OpenKit_v2_EB", "c"), ("SingleR 3-Way", "SingleR_Official_3Way_EB", "c"),
        ("Harmony 3-Way", "Harmony_Transfer_3Way_EB", "c"), ("scANVI OpenOOD†", "scANVI_3Way_OpenOOD_EB", "t"),
        ("scPoli OpenOOD†", "scPoli_3Way_OpenOOD_EB", "t"), ("scPoli Closed†", "scPoli_3Way_Closed_EB", "t"),
        ("RefPCA-Uncal", "OpenKit_v1_Legacy", "c"), ("scANVI Closed†", "scANVI_3Way_Closed_EB", "t"),
        ("CellTypist 3-Way", "CellTypist_Official_3Way_EB", "c"), ("Simple 1-Bin", "Simple_1Bin_Unk_3Way_EB", "c"),
    ]
    def _draw_dot_connector(ax, fc, ft, title, xlabel, show_leg=True):
        ym = np.arange(len(meth_order)); soft_grid(ax, "x")
        for yi, (lbl, mkey, src) in enumerate(meth_order):
            tbl = fc if src == "c" else ft
            fa, fb = float(tbl.loc[mkey, "FoldA_TestD6toD9"]), float(tbl.loc[mkey, "FoldB_TestD2toD5"])
            col = PAL[mkey]
            ax.plot([fb, fa], [yi, yi], color=col, lw=1.5 if yi == 0 else 1.1, alpha=0.85, zorder=3)
            z_fb = 4 if abs(fa - fb) < 1.2 else 6
            ax.scatter([fb], [yi], s=38 if abs(fa - fb) < 1.2 else (32 if yi == 0 else 24), marker="D", facecolors="white",
                       edgecolors=col, lw=1.05, zorder=z_fb, label="Fold B (D2–D5)" if yi == 0 else None)
            ax.scatter([fa], [yi], s=32 if yi == 0 else 24, marker="o", color=col,
                       edgecolors="#0F172A" if yi == 0 else "white", lw=0.6, zorder=5, label="Fold A (D6–D9)" if yi == 0 else None)
            ax.text(max(fa, fb) + 1.85, yi, f"{fa:.1f} / {fb:.1f}", va="center", ha="left", fontsize=6.15,
                    fontweight="bold" if yi == 0 else "normal", color="#0B4F6C" if yi == 0 else "#334155")
        ax.set_yticks(ym); ax.set_yticklabels([x[0] for x in meth_order], fontsize=6.5); ax.invert_yaxis()
        ax.set_xlim(-1.5, 57.5); ax.set_xticks([0, 10, 20, 30, 40, 50])
        ax.set_xlabel(xlabel, fontsize=7.0); ax.set_title(title, pad=19 if show_leg else 5, fontsize=7.8)
        if show_leg:
            ax.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=6.5, handletextpad=0.3)

    _draw_dot_connector(axC, fc_om, ft_om, "Omitted-Ref (16 combos): Fold A vs Fold B", "FAR@10% (%) — Fold A / Fold B [†GPU]", show_leg=True)
    _draw_dot_connector(axE, fc_cp, ft_cp, "Matched-Ref (10 combos; zero omission)", "FAR@10% (%) — identical metric, scale & order", show_leg=False)

    covs = [10, 20, 30, 50]; cov_cols = ["FAR_cov10", "FAR_cov20", "FAR_cov30", "FAR_cov50"]
    om_c1 = c1[(c1["RefRegime"] != "Complete_Ref") & (c1["Scenario"] != "CaseOnly_EmergentState")]
    om_t2 = t2[(t2["RefRegime"] != "Complete_Ref") & (t2["Scenario"] != "CaseOnly_EmergentState")]
    bmmc_comb = pd.concat([om_c1, om_t2[om_t2["Method"] != "OpenKit_v2_EB"]], ignore_index=True)
    show_d = [
        ("OpenKit_v2_EB", "o", 2.2), ("SingleR_Official_3Way_EB", "v", 1.3), ("scANVI_3Way_OpenOOD_EB", "s", 1.35),
        ("Harmony_Transfer_3Way_EB", "D", 1.3), ("CellTypist_Official_3Way_EB", "P", 1.25), ("Pseudobulk_EB_DE", "X", 1.45),
    ]
    frame_panel(axD); soft_grid(axD, "both")
    for m, mk, lw in show_d:
        subA = bmmc_comb[(bmmc_comb["Method"] == m) & (bmmc_comb["Fold"] == "FoldA_TestD6toD9")][cov_cols].mean().to_numpy() * 100.0
        subB = bmmc_comb[(bmmc_comb["Method"] == m) & (bmmc_comb["Fold"] == "FoldB_TestD2toD5")][cov_cols].mean().to_numpy() * 100.0
        axD.plot(covs, subA, marker=mk, ms=4.3 if m == "OpenKit_v2_EB" else 3.2, lw=lw, ls="-",
                 color=PAL[m], label=SHORT[m], zorder=6 if m == "OpenKit_v2_EB" else 4)
        axD.plot(covs, subB, marker=mk, ms=2.6, lw=lw * 0.72, ls="--", color=PAL[m], alpha=0.55, zorder=3)
    axD.set_xticks(covs); axD.set_xticklabels(["10%", "20%", "30%", "50%"], fontsize=6.8)
    axD.set_xlabel("Pre-specified reporting coverage", fontsize=7.1); axD.set_ylabel("BMMC 16-Omit Mean FAR (%)", fontsize=7.1)
    axD.set_ylim(-2, 112); axD.set_title("16-Omit Risk–Coverage\n(Fold A solid, Fold B dashed)", pad=5, fontsize=7.8)
    axD.legend(loc="upper left", bbox_to_anchor=(0.015, 0.99), frameon=True, facecolor="white",
               framealpha=0.95, edgecolor="#CBD5E1", fontsize=5.8, ncol=2, labelspacing=0.18,
               columnspacing=0.55, handletextpad=0.28)

    save_fig_exact(fig, FIG_DIR, "Figure_2")


# ==============================================================================
# FIGURE 3 (170.0 x 166.0 mm, 4 PANELS A-D -> Fig + Caption <= 212 mm!)
#   UPGRADED Panel D: Clean side-by-side 10% and 20% paired jackknife forests
#   with wide [-60, +32] pp limits so 6/8 intervals are 100% unclipped and zero
#   numbers cram into the right margin!
# ==============================================================================

def build_figure_3():
    H_MM = 166.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA11 = fig.add_axes([0.048, 0.742, 0.195, 0.185])
    axA12 = fig.add_axes([0.258, 0.742, 0.195, 0.185])
    axA21 = fig.add_axes([0.048, 0.525, 0.195, 0.185])
    axA22 = fig.add_axes([0.258, 0.525, 0.195, 0.185])
    axB = fig.add_axes([0.618, 0.552, 0.362, 0.365])
    axC = fig.add_axes([0.114, 0.072, 0.210, 0.346])
    axD10 = fig.add_axes([0.494, 0.072, 0.220, 0.346])
    axD20 = fig.add_axes([0.754, 0.072, 0.228, 0.346])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.492, 0.992)
    grid_label(fig, "C", 0.008, 0.468)
    grid_label(fig, "D", 0.352, 0.468)

    zu = np.load(V17 / "V17_Wilk44721_v1_vs_v2_UMAP_Cache.npz", allow_pickle=True)
    um = zu["umap"]; ac = zu["author_coarse"]
    v1_d, v1_u = zu["v1_dist_ood"].astype(bool), zu["v1_union_ood"].astype(bool)
    v2_d, v2_u = zu["v2_dist_ood"].astype(bool), zu["v2_union_ood"].astype(bool)
    unm = np.isin(ac, ["RBC", "Platelet", "Neutrophil", "Developing Neutrophil", "Eosinophil", "Granulocyte", "gd T"])

    # Verify exact gate-source counts inside display cache!
    v2_mod_dist = v2_d & (~unm)
    v2_mod_conf_only = v2_u & (~v2_d) & (~unm)
    assert int(v2_mod_dist.sum()) == 149 and int(v2_mod_conf_only.sum()) == 1191, (
        f"Unexpected v2 modeled OOD counts: dist={v2_mod_dist.sum()}, conf_only={v2_mod_conf_only.sum()}"
    )

    # Top-left: v1.0 Distance Gate
    axA11.scatter(um[~v1_d, 0], um[~v1_d, 1], s=0.8, color="#CBD5E1", alpha=0.40, rasterized=True)
    axA11.scatter(um[v1_d & (~unm), 0], um[v1_d & (~unm), 1], s=1.1, color="#B2182B", alpha=0.62, rasterized=True)
    axA11.scatter(um[v1_d & unm, 0], um[v1_d & unm, 1], s=1.9, color="#D95F02", alpha=0.92, rasterized=True)
    axA11.set_title("RefPCA Dist: 73.5%", fontsize=7.0, color="#991B1B", pad=3)
    axA11.set_ylabel("UMAP 2", fontsize=6.6)

    # Top-right: v2.0 Distance Gate
    axA12.scatter(um[~v2_d, 0], um[~v2_d, 1], s=0.8, color="#CBD5E1", alpha=0.40, rasterized=True)
    axA12.scatter(um[v2_mod_dist, 0], um[v2_mod_dist, 1], s=1.5, color="#0B4F6C", alpha=0.80, rasterized=True)
    axA12.scatter(um[v2_d & unm, 0], um[v2_d & unm, 1], s=2.0, color="#D95F02", alpha=0.92, rasterized=True)
    axA12.set_title("OpenKit Dist: 1.7%", fontsize=7.0, color="#0B4F6C", pad=3)

    # Bottom-left: v1.0 Union OOD (modeled dist in crimson, modeled conf-only in sky blue, unmodeled* in orange!)
    axA21.scatter(um[~v1_u, 0], um[~v1_u, 1], s=0.8, color="#CBD5E1", alpha=0.40, rasterized=True)
    axA21.scatter(um[v1_u & (~v1_d) & (~unm), 0], um[v1_u & (~v1_d) & (~unm), 1], s=1.1, color="#2B8CBE", alpha=0.65, rasterized=True)
    axA21.scatter(um[v1_d & (~unm), 0], um[v1_d & (~unm), 1], s=1.1, color="#B2182B", alpha=0.62, rasterized=True)
    axA21.scatter(um[v1_u & unm, 0], um[v1_u & unm, 1], s=1.9, color="#D95F02", alpha=0.92, rasterized=True)
    axA21.set_title("RefPCA Union: 76.1%", fontsize=7.0, color="#991B1B", pad=3)
    axA21.set_xlabel("UMAP 1", fontsize=6.6); axA21.set_ylabel("UMAP 2", fontsize=6.6)

    # Bottom-right: v2.0 Union OOD — STRICTLY COLORED BY EXACT GATE SOURCE (navy=dist 149, sky=conf-only 1,191, orange=unmodeled*)!
    axA22.scatter(um[~v2_u, 0], um[~v2_u, 1], s=0.8, color="#CBD5E1", alpha=0.40, rasterized=True)
    axA22.scatter(um[v2_mod_conf_only, 0], um[v2_mod_conf_only, 1], s=1.1, color="#2B8CBE", alpha=0.62, rasterized=True)
    axA22.scatter(um[v2_mod_dist, 0], um[v2_mod_dist, 1], s=1.6, color="#0B4F6C", alpha=0.88, rasterized=True)
    axA22.scatter(um[v2_u & unm, 0], um[v2_u & unm, 1], s=2.0, color="#D95F02", alpha=0.92, rasterized=True)
    axA22.set_title("OpenKit Union: 12.1%", fontsize=7.0, color="#0B4F6C", pad=3)
    axA22.set_xlabel("UMAP 1", fontsize=6.6)

    for ax_u in (axA11, axA12, axA21, axA22):
        frame_panel(ax_u); ax_u.set_xticks([]); ax_u.set_yticks([])

    fig.legend(
        handles=[
            patches.Patch(color="#CBD5E1", label="In-dist"),
            patches.Patch(color="#B2182B", label="RefPCA Dist"),
            patches.Patch(color="#0B4F6C", label="OpenKit Dist"),
            patches.Patch(color="#2B8CBE", label="Conf-only"),
            patches.Patch(color="#D95F02", label="Unmodeled*"),
        ],
        loc="upper left", bbox_to_anchor=(0.032, 0.992), ncol=5, frameon=False,
        fontsize=6.1, handlelength=0.9, handletextpad=0.25, columnspacing=0.45,
    )

    ood_fix = pd.read_csv(DEV / "V16_TableS1C_CrossPlatform_v1_vs_v2_OODFix_Summary.tsv", sep="\t")
    p4_tel = pd.read_csv(V17 / "V17_TableP4D_GSE164378_5P_OODTelemetry.tsv", sep="\t")
    b_rows = [
        ("Wilk Seq-Well\n(13d)", float(ood_fix.iloc[0]["v1_DistOOD_Pct"]), float(ood_fix.iloc[0]["v2_DistOOD_Pct"]),
         float(ood_fix.iloc[0]["v1_UnionOOD_Pct"]), float(ood_fix.iloc[0]["v2_UnionOOD_Pct"])),
        ("RA Blood\n(36d)*", float(ood_fix.iloc[3]["v1_DistOOD_Pct"]), float(ood_fix.iloc[3]["v2_DistOOD_Pct"]),
         float(ood_fix.iloc[3]["v1_UnionOOD_Pct"]), float(ood_fix.iloc[3]["v2_UnionOOD_Pct"])),
        ("Liu 10x 5'\n(46d)*", float(ood_fix.iloc[2]["v1_DistOOD_Pct"]), float(ood_fix.iloc[2]["v2_DistOOD_Pct"]),
         float(ood_fix.iloc[2]["v1_UnionOOD_Pct"]), float(ood_fix.iloc[2]["v2_UnionOOD_Pct"])),
        ("MARS-seq\n(66d)*", float(ood_fix.iloc[1]["v1_DistOOD_Pct"]), float(ood_fix.iloc[1]["v2_DistOOD_Pct"]),
         float(ood_fix.iloc[1]["v1_UnionOOD_Pct"]), float(ood_fix.iloc[1]["v2_UnionOOD_Pct"])),
        ("Vacc. 5' 54-ADT\n(8d×2)*", float(p4_tel.iloc[0]["v1_DistOOD_Pct"]), float(p4_tel.iloc[0]["v2_DistOOD_Pct"]),
         np.nan, float(p4_tel.iloc[0]["v2_UnionOOD_Pct"])),
    ]
    yb = np.arange(len(b_rows)); soft_grid(axB, "x")
    for yi, (_, d1, d2, u1, u2) in enumerate(b_rows):
        axB.plot([d2, d1], [yi - 0.17, yi - 0.17], color="#0B4F6C", lw=1.45, zorder=3)
        if np.isfinite(u1):
            axB.plot([u2, u1], [yi + 0.17, yi + 0.17], color="#D95F02", lw=1.25, ls="--", zorder=2)
    axB.scatter([r[1] for r in b_rows], yb - 0.17, s=32, color="#B2182B", zorder=5, label="RefPCA Dist")
    axB.scatter([r[2] for r in b_rows], yb - 0.17, s=34, marker="D", color="#0B4F6C", zorder=6, label="OpenKit Dist")
    axB.scatter([r[3] for r in b_rows], yb + 0.17, s=30, facecolors="white", edgecolors="#B2182B", lw=1.05, zorder=5, label="RefPCA Union")
    axB.scatter([r[4] for r in b_rows], yb + 0.17, s=32, marker="D", facecolors="white", edgecolors="#D95F02", lw=1.15, zorder=6, label="OpenKit Union")
    axB.text(73.2, 3.17, "71.6%\n(low-conf)", va="center", ha="left", fontsize=6.2, color="#9A3412", fontweight="bold")
    axB.text(77.5, -0.22, "73.5→1.7%", va="center", ha="left", fontsize=6.2, color="#0B4F6C", fontweight="bold")
    axB.text(18.0, 4.17, "14.7% (RefPCA Union N/A)", va="center", ha="left", fontsize=5.65, style="italic", color="#64748B")
    axB.set_yticks(yb); axB.set_yticklabels([r[0] for r in b_rows], fontsize=6.6); axB.invert_yaxis()
    axB.set_xlim(-3, 106); axB.set_ylim(4.65, -0.60)
    axB.set_xlabel("Cells flagged OOD (%) — Dist vs Union (*external)", fontsize=6.8)
    axB.set_title("Cross-Platform Gate Fix (Dist & Union)", pad=28, fontsize=7.9)
    axB.legend(loc="lower center", bbox_to_anchor=(0.46, 1.01), ncol=2, frameon=False, fontsize=5.95, handletextpad=0.18, columnspacing=0.65)

    wilk_ood = pd.read_csv(DEV / "V16_TableA2_Wilk44721_v2_OODGate_Breakdown.tsv", sep="\t").sort_values("v2_OOD_Union")
    unm_set = {"RBC", "Platelet", "Granulocyte", "gd T"}
    yc = np.arange(len(wilk_ood)); soft_grid(axC, "x")
    axC.barh(yc, wilk_ood["v2_OOD_Union"] * 100, height=0.68,
             color=["#D95F02" if s in unm_set else "#5B9BD5" for s in wilk_ood["Author_Coarse13"]], alpha=0.90, zorder=3)
    axC.barh(yc, wilk_ood["v2_OOD_SphDist"] * 100, height=0.30, color="#0F172A", zorder=4)
    axC.set_yticks(yc); axC.set_yticklabels([("Plasmablast" if s == "PB" else ("γδ T*" if s == "gd T" else (f"{s}*" if s in unm_set else s))) for s in wilk_ood["Author_Coarse13"]], fontsize=6.5)
    axC.set_xlabel("Cells flagged OOD (%)", fontsize=7.1); axC.set_xlim(0, 82)
    axC.set_title("Wilk OOD Specificity (Top-4*)", pad=5, fontsize=7.8)
    for yi, v in enumerate(wilk_ood["v2_OOD_Union"] * 100):
        axC.text(v + 1.3, yi, f"{v:.1f}%", va="center", fontsize=6.2)
    axC.legend(handles=[patches.Patch(color="#D95F02", label="Unmodeled*"),
                        patches.Patch(color="#5B9BD5", label="Modeled"),
                        patches.Patch(color="#0F172A", label="Sph. dist")],
               loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.2)

    wjk_cpu = pd.read_csv(V30 / "V30_Wilk13d_JK_SingleThread_Official.tsv", sep="\t")
    gjk_cpu = pd.read_csv(V30 / "V30_GSE155673_12d_JK_SingleThread_Official.tsv", sep="\t")
    wjk_gpu = pd.read_csv(V17 / "V17_Table3C_Wilk44721_13DonorJK_10_20.tsv", sep="\t")
    gjk_gpu = pd.read_csv(V17 / "V17_Table3A_GSE155673_12DonorJK_10_20.tsv", sep="\t")
    wjk_c = wjk_cpu[wjk_cpu["GeneSet"] == "AllExpressed"].set_index("Comparator")
    gjk_c = gjk_cpu[gjk_cpu["GeneSet"] == "AllExpressed"].set_index("Comparator")
    wjk_g = wjk_gpu[wjk_gpu["GeneSet"] == "AllExpressed"].set_index("Comparator")
    gjk_g = gjk_gpu[gjk_gpu["GeneSet"] == "AllExpressed"].set_index("Comparator")
    d_items = [
        ("Wilk vs Harmony", wjk_c.loc["Harmony_Transfer_3Way_EB"], True),
        ("Wilk vs Scanpy†", wjk_c.loc["Scanpy_Ingest_3Way_EB"], True),
        ("Wilk vs CellTypist", wjk_c.loc["CellTypist_Official_3Way_EB"], True),
        ("Wilk vs scPoli Open†", wjk_g.loc["scPoli_3Way_OpenOOD_EB"], False),
        ("GSE155673 vs Harmony", gjk_c.loc["Harmony_Transfer_3Way_EB"], True),
        ("GSE155673 vs SingleR", gjk_c.loc["SingleR_Official_3Way_EB"], True),
        ("GSE155673 vs CellTypist", gjk_c.loc["CellTypist_Official_3Way_EB"], True),
        ("GSE155673 vs scANVI Open†", gjk_g.loc["scANVI_3Way_OpenOOD_EB"], False),
    ]
    XLO, XHI = -60.0, 32.0
    yd = np.arange(len(d_items))

    def _draw_single_forest(ax, col_pt_c, col_pt_g, col_lo, col_hi, col_hex, mk, title_str, show_yticks=True):
        soft_grid(ax, "x")
        ax.axvline(0.0, color="#334155", ls="--", lw=0.85, zorder=1)
        ax.axhline(3.5, color="#CBD5E1", lw=0.8, zorder=1)
        for yi, (_, r, is_cpu) in enumerate(d_items):
            pt = float(r[col_pt_c if is_cpu else col_pt_g])
            lo, hi = float(r[col_lo]), float(r[col_hi])
            ax.plot([max(lo, XLO), min(hi, XHI)], [yi, yi], color=col_hex, lw=1.35, zorder=4)
            ax.scatter([pt], [yi], s=26, marker=mk, color=col_hex, edgecolors="white", lw=0.4, zorder=6)
            if lo >= XLO:
                ax.plot([lo, lo], [yi - 0.15, yi + 0.15], color=col_hex, lw=0.95, zorder=5)
            else:
                ax.scatter([XLO], [yi], s=22, marker="<", facecolors="white", edgecolors=col_hex, lw=1.0, zorder=7)
            if hi <= XHI:
                ax.plot([hi, hi], [yi - 0.15, yi + 0.15], color=col_hex, lw=0.95, zorder=5)
            else:
                ax.scatter([XHI], [yi], s=22, marker=">", facecolors="white", edgecolors=col_hex, lw=1.0, zorder=7)
            clipped = (lo < XLO) or (hi > XHI)
            lbl = f"{pt:+.1f} [{lo:.0f},{hi:+.0f}]" if clipped else f"{pt:+.1f}"
            x_txt = pt
            ha_txt = "center"
            if not clipped and -10.0 < pt < 0.0:
                x_txt = pt - 3.2; ha_txt = "right"
            elif not clipped and 0.0 <= pt < 10.0:
                x_txt = pt + 3.2; ha_txt = "left"
            elif clipped:
                x_txt = min(max(pt, XLO + 24.0), -11.0)
            ax.text(x_txt, yi - 0.24, lbl, ha=ha_txt, va="bottom", fontsize=5.8,
                    fontweight="bold" if clipped else "normal", color="#0F172A",
                    bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=1.0), zorder=12)
        ax.set_yticks(yd)
        if show_yticks:
            ax.set_yticklabels([x[0] for x in d_items], fontsize=5.9)
        else:
            ax.set_yticklabels([])
        ax.invert_yaxis()
        ax.set_ylim(7.65, -0.75)
        ax.set_xlim(XLO - 4.0, XHI + 4.0)
        ax.set_xticks([-60, -30, 0, 30])
        ax.set_xlabel("Paired ΔFAR (pp; †fixed upstream)" if show_yticks else "Paired ΔFAR (pp)", fontsize=6.45)
        ax.set_title(title_str, pad=6, fontsize=6.9, color=col_hex)

    _draw_single_forest(axD10, "Full_Delta_FAR10_pp", "Delta_FAR10_pp", "CI95_FAR10_Lo_pp", "CI95_FAR10_Hi_pp", "#0B4F6C", "o",
                        "ΔFAR@10% (←/→ clipped)", show_yticks=True)
    _draw_single_forest(axD20, "Full_Delta_FAR20_pp", "Delta_FAR20_pp", "CI95_FAR20_Lo_pp", "CI95_FAR20_Hi_pp", "#D95F02", "s",
                        "ΔFAR@20% (Table 2 CIs)", show_yticks=False)

    save_fig_exact(fig, FIG_DIR, "Figure_3")


# ==============================================================================
# FIGURE 4 (170.0 x 166.0 mm, 4 PANELS A-D -> Fig + Caption <= 216 mm!)
# ==============================================================================

def build_figure_4():
    H_MM = 166.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA = fig.add_axes([0.232, 0.708, 0.470, 0.244])
    axB = fig.add_axes([0.075, 0.378, 0.905, 0.190])
    axC = fig.add_axes([0.082, 0.062, 0.395, 0.240])
    axD = fig.add_axes([0.585, 0.062, 0.395, 0.240])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.008, 0.626)
    grid_label(fig, "C", 0.008, 0.336)
    grid_label(fig, "D", 0.505, 0.336)

    jk_m = pd.read_csv(V30 / "V30_MARSseq66d_JK_SingleThread_Official.tsv", sep="\t")
    jk_l = pd.read_csv(V30 / "V30_Liu46d_JK_SingleThread_Official.tsv", sep="\t")
    jk_r = pd.read_csv(V30 / "V30_RA36d_JK_SingleThread_Official.tsv", sep="\t")
    jk_p5 = pd.read_csv(V17 / "V17_TableP5B_GSE155673_Pure39ADT_ZeroRNA_12DonorJK_10_20.tsv", sep="\t")
    jk_em = pd.read_csv(V17 / "V24_EMTAB10026_192ADT_21BlockJK_Summary.tsv", sep="\t")
    jk_em_can = jk_em[(jk_em["TruthDef"] == "Pure192ADT_CanonicalGate_12State") & (jk_em["GeneSet"] == "AllExpressed")]
    jk_em_xs = jk_em[(jk_em["TruthDef"] == "Pure192ADT_CrossSite_12State") & (jk_em["GeneSet"] == "AllExpressed")]

    a_specs = [
        ("MARS-seq 66d vs Harmony", jk_m[jk_m["GeneSet"] == "AllExpressed"], "Harmony_Transfer_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("MARS-seq 66d vs CellTypist", jk_m[jk_m["GeneSet"] == "AllExpressed"], "CellTypist_Official_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("Liu 46d vs Harmony", jk_l[jk_l["GeneSet"] == "AllExpressed"], "Harmony_Transfer_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("Liu 46d vs CellTypist", jk_l[jk_l["GeneSet"] == "AllExpressed"], "CellTypist_Official_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("RA Blood 36d vs Harmony", jk_r[jk_r["GeneSet"] == "AllExpressed"], "Harmony_Transfer_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("RA Blood 36d vs CellTypist", jk_r[jk_r["GeneSet"] == "AllExpressed"], "CellTypist_Official_3Way_EB", "Full_Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Subsets_AURC", False),
        ("E-MTAB CanGate* vs scANVI Open†", jk_em_can, "scANVI_3Way_OpenOOD_EB", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
        ("E-MTAB CanGate* vs scAdam Open†", jk_em_can, "scAdam_OpenOOD_3Way_EB", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
        ("E-MTAB CanGate* vs scAdam 1-Bin†", jk_em_can, "scAdam_1Bin_3Way_EB", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
        ("E-MTAB CanGate* vs Whole-cohort PB", jk_em_can, "Pseudobulk_EB_DE", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
        ("E-MTAB CrossSite* vs scANVI Open†", jk_em_xs, "scANVI_3Way_OpenOOD_EB", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
        ("E-MTAB CrossSite* vs Whole-cohort PB", jk_em_xs, "Pseudobulk_EB_DE", "Delta_AURC", "CI95_AURC_Lo", "CI95_AURC_Hi", "Win_Blocks_AURC", True),
    ]
    a_rows = []
    for clbl, dfj, comp, cpt, clo, chi, cw, is_em in a_specs:
        sub = dfj[dfj["Comparator"] == comp]
        if len(sub):
            r = sub.iloc[0]
            a_rows.append((clbl, float(r[cpt]), float(r[clo]), float(r[chi]), str(r[cw]), is_em))

    ya = np.arange(len(a_rows)); soft_grid(axA, "x"); axA.axvline(0.0, color="#334155", ls="--", lw=0.9)
    axA.axhline(5.5, color="#94A3B8", ls=":", lw=0.8)
    for yi, (_, pt, lo, hi, wins, is_em) in enumerate(a_rows):
        col = "#B2182B" if lo > 0 else ("#0F766E" if is_em else "#0B4F6C")
        axA.errorbar(pt, yi, xerr=[[max(pt - lo, 0)], [max(hi - pt, 0)]], fmt="s" if is_em else "o", color=col, ms=3.5, lw=1.1, capsize=1.8, zorder=5)
        axA.text(1.03, yi, f"{pt:+.4f} [{lo:+.4f}, {hi:+.4f}] ({wins})", transform=axA.get_yaxis_transform(), va="center", ha="left", fontsize=5.65, fontweight="bold" if (is_em or lo > 0) else "normal", color=col if lo > 0 else ("#0F766E" if is_em else "#0F172A"))
    axA.text(1.03, -0.78, "ΔAURC [95% CI] (wins)", transform=axA.get_yaxis_transform(), va="bottom", ha="left", fontsize=5.8, fontweight="bold", color="#0B4F6C")
    axA.set_yticks(ya); axA.set_yticklabels([r[0] for r in a_rows], fontsize=5.65); axA.invert_yaxis()
    axA.set_xlim(-0.245, 0.215); axA.set_xlabel("Paired ΔAURC (< 0 favors OpenKit; *E-MTAB default min_group_prop=0; †GPU fixed)", fontsize=6.0)
    axA.set_title("Retrospective Symmetric & Blinded 96-Donor 192-ADT Paired Jackknife", pad=11, fontsize=7.5)

    p5a_cpu = pd.read_csv(V30 / "V30_GSE155673_Pure39ADT_SingleThread_Official.tsv", sep="\t")
    p5a_gpu = pd.read_csv(V17 / "V17_TableP5A_GSE155673_Pure39ADT_ZeroRNA_FullComparison.tsv", sep="\t")
    p5_om_c = p5a_cpu[(p5a_cpu["Regime"] == "Pure39ADT_OmitMonoBPB") & (p5a_cpu["GeneSet"] == "MarkerExcluded")].set_index("Method")
    p5_na_c = p5a_cpu[(p5a_cpu["Regime"] == "Pure39ADT_Natural8Ref") & (p5a_cpu["GeneSet"] == "MarkerExcluded")].set_index("Method")
    p5_om_g = p5a_gpu[(p5a_gpu["Regime"] == "Pure39ADT_OmitMonoBPB") & (p5a_gpu["GeneSet"] == "MarkerExcluded")].set_index("Method")
    p5_na_g = p5a_gpu[(p5a_gpu["Regime"] == "Pure39ADT_Natural8Ref") & (p5a_gpu["GeneSet"] == "MarkerExcluded")].set_index("Method")
    ord_b = [
        ("scANVI_3Way_OpenOOD_EB", "scANVI\nOpenOOD†", "g"),
        ("OpenKit_v2_EB", "OpenKit", "c"),
        ("Scanpy_Ingest_3Way_EB", "Scanpy\n3-Way", "c"),
        ("scPoli_3Way_OpenOOD_EB", "scPoli\nOpenOOD†", "g"),
        ("CellTypist_Official_3Way_EB", "CellTypist\n3-Way", "c"),
        ("SingleR_Official_3Way_EB", "SingleR\n3-Way", "c"),
        ("Harmony_Transfer_3Way_EB", "Harmony\n3-Way", "c"),
        ("Pseudobulk_EB_DE", "Whole-coh.\nPB", "c"),
    ]
    xb = np.arange(len(ord_b)); soft_grid(axB, "y")
    v_om = [float((p5_om_c if src == "c" else p5_om_g).loc[m, "FAR_cov10"]) * 100 for m, _, src in ord_b]
    v_na = [float((p5_na_c if src == "c" else p5_na_g).loc[m, "FAR_cov10"]) * 100 for m, _, src in ord_b]
    om_cols = ["#0B4F6C" if m == "OpenKit_v2_EB" else "#0F766E" for m, _, _ in ord_b]
    om_ecs = ["#0F172A" if m == "OpenKit_v2_EB" else "white" for m, _, _ in ord_b]
    om_lws = [1.1 if m == "OpenKit_v2_EB" else 0.4 for m, _, _ in ord_b]
    axB.bar(xb - 0.19, v_om, width=0.36, color=om_cols, edgecolor=om_ecs, linewidth=om_lws, zorder=4)
    axB.bar(xb + 0.19, v_na, width=0.34, color="#CBD5E1", edgecolor="#475569", lw=0.6, zorder=3)
    for xi, (vo, vn) in enumerate(zip(v_om, v_na)):
        axB.text(xi - 0.19, vo + 1.0, f"{vo:.1f}%", ha="center", va="bottom", fontsize=6.2,
                 fontweight="bold" if xi in (0, 1) else "normal", color="#0F766E" if xi == 0 else ("#0B4F6C" if xi == 1 else "#0F172A"))
        axB.text(xi + 0.19, vn + 1.0, f"{vn:.1f}%", ha="center", va="bottom", fontsize=5.9, color="#475569")
    axB.set_xticks(xb); axB.set_xticklabels([x[1] for x in ord_b], fontsize=6.35)
    axB.set_ylim(0, 54); axB.set_ylabel("FAR@10% (MarkerExcl, %)", fontsize=7.0)
    axB.set_title("Orthogonal Pure 39-ADT Zero-RNA Audit: Genuine Omission vs Coarse 8-Gate Truth", pad=20, fontsize=7.9)
    axB.legend(handles=[
        patches.Patch(facecolor="#0F766E", label="Omit Mono+B+Plasmablast (OpenKit dark navy)"),
        patches.Patch(facecolor="#CBD5E1", edgecolor="#475569", lw=0.6, label="Coarse 8-Gate (no CD41/CD235a)"),
    ], loc="lower center", bbox_to_anchor=(0.50, 1.01), ncol=2, frameon=False, fontsize=6.35, handletextpad=0.35)

    # Panel C: ALL 15 Liu 46d methods (single-thread CPU SSOT + GPU scANVI/scPoli; excl. RefPCA-Uncal)!
    liu_cpu = pd.read_csv(V30 / "V30_Liu46d_SingleThread_Official.tsv", sep="\t")
    la_cpu = liu_cpu[(liu_cpu["Adjustment"] == "AgeSexAdjusted") & (liu_cpu["GeneSet"] == "AllExpressed")].dropna(subset=["N_Called_FDR05"])
    liu_16 = pd.read_csv(PROSP / "V16_TableP2A_Liu46d_COVID_FullComparison.tsv", sep="\t")
    la_gpu_anvi = liu_16[(liu_16["Adjustment"] == "AgeSexAdjusted") & (liu_16["GeneSet"] == "AllExpressed") & (liu_16["Method"].str.startswith("scANVI_"))]
    sp_t23 = pd.read_csv(V17 / "V17_TableP6_Prospective_GPU_scPoli.tsv", sep="\t")
    sp_liu = sp_t23[sp_t23["Cohort_Regime"] == "PROSP_Liu_46d_5pCOVID_Adj"].copy()
    la_all = pd.concat([
        la_cpu[["Method", "FAR_FDR05", "Power_FDR05", "N_Called_FDR05"]],
        la_gpu_anvi[["Method", "FAR_FDR05", "Power_FDR05", "N_Called_FDR05"]],
        sp_liu[["Method", "FAR_FDR05", "Power_FDR05", "N_Called_FDR05"]],
    ], ignore_index=True).drop_duplicates("Method")
    frame_panel(axC); soft_grid(axC, "both")
    for _, row in la_all.iterrows():
        m = row["Method"]; xv, yv = row["FAR_FDR05"] * 100, row["Power_FDR05"] * 100
        is_k = m in ("OpenKit_v2_EB", "Pseudobulk_EB_DE")
        axC.scatter(xv, yv, s=80 if m == "OpenKit_v2_EB" else (60 if m == "Pseudobulk_EB_DE" else 28),
                    marker="*" if m == "OpenKit_v2_EB" else ("X" if m == "Pseudobulk_EB_DE" else ("D" if "scPoli" in m else "o")),
                    color=PAL.get(m, "#555"), edgecolors="#0F172A" if is_k else "white", lw=0.55, zorder=6 if is_k else 4)
    la_i = la_all.set_index("Method")
    for m, (tx, ty, bld, col) in {
        "OpenKit_v2_EB": (14.8, 55.2, True, "#0B4F6C"),
        "Pseudobulk_EB_DE": (15.0, 85.8, True, "#B2182B"),
        "scPoli_3Way_OpenOOD_EB": (4.7, 51.8, False, "#008080"),
        "scPoli_3Way_1BinUnk_EB": (4.7, 70.0, False, "#0F766E"),
        "scPoli_3Way_Closed_EB": (16.8, 70.6, False, "#0D9488"),
        "scANVI_3Way_OpenOOD_EB": (4.7, 64.0, False, "#1B9E77"),
        "scANVI_3Way_1BinUnk_EB": (4.7, 57.8, False, "#2D8A6B"),
        "scANVI_3Way_Closed_EB": (13.8, 76.2, False, "#478A78"),
        "Simple_1Bin_Unk_3Way_EB": (4.7, 75.6, False, "#A16207"),
        "Hard_LogReg_3Way_EB": (4.7, 81.2, False, "#78350F"),
        "CellTypist_Official_3Way_EB": (4.7, 86.2, False, "#9D174D"),
        "Scanpy_Ingest_3Way_EB": (13.2, 81.4, False, "#5B21B6"),
        "Soft_kMeans_Nbhd_DE": (16.0, 60.5, False, "#0369A1"),
        "Harmony_Transfer_3Way_EB": (19.0, 65.8, False, "#9A3412"),
        "SingleR_Official_3Way_EB": (21.0, 76.2, False, "#3F6212"),
    }.items():
        if m in la_i.index:
            axC.annotate(SHORT[m], xy=(la_i.loc[m, "FAR_FDR05"] * 100, la_i.loc[m, "Power_FDR05"] * 100),
                         xytext=(tx, ty), fontsize=5.55 if not bld else 6.0, fontweight="bold" if bld else "normal", color=col,
                         arrowprops=dict(arrowstyle="-", lw=0.45, color="#94A3B8"))
    axC.set_xlim(4.2, 28.5); axC.set_ylim(46.5, 90.0)
    axC.set_xlabel(r"Empirical FAR at nominal $\mathrm{FDR}\leq 0.05$ (%)", fontsize=6.9)
    axC.set_ylabel(r"Recall / Power at nominal $\mathrm{FDR}\leq 0.05$ (%)", fontsize=6.9)
    axC.set_title("Liu 46d (~COVID+Age+Sex): 15 Methods (excl. RefPCA)", pad=5, fontsize=7.2)
    ok_far_c = float(la_i.loc["OpenKit_v2_EB", "FAR_FDR05"]) * 100.0
    pb_far_c = float(la_i.loc["Pseudobulk_EB_DE", "FAR_FDR05"]) * 100.0
    ok_pow_c = float(la_i.loc["OpenKit_v2_EB", "Power_FDR05"]) * 100.0
    pb_pow_c = float(la_i.loc["Pseudobulk_EB_DE", "Power_FDR05"]) * 100.0
    ok_nc_c = int(round(float(la_i.loc["OpenKit_v2_EB", "N_Called_FDR05"])))

    bio = pd.read_csv(V30 / "V30_Liu46d_BioDiscovery_3000Genes_SingleThread.tsv", sep="\t")
    ts, tw = bio["true_beta_shift"].abs(), bio["true_beta_within"].abs()
    tcls = pd.Series("Mixed", index=bio.index)
    tcls[(ts < 0.075) & (tw < 0.075)] = "Null"
    tcls[(ts >= 0.15) & (ts > 1.5 * tw)] = "Comp"
    tcls[(tw >= 0.15) & (tw > 1.5 * ts)] = "Within"
    ok_tp_n = int(((bio["ok_fdr_dom_within"] <= 0.05) & (tcls == "Within")).sum())
    axC.text(0.97, 0.04, f"OpenKit vs PB: FAR {pb_far_c:.1f}%→{ok_far_c:.1f}%\nRecall {pb_pow_c:.1f}%→{ok_pow_c:.1f}% ({ok_tp_n} TP / {ok_nc_c} calls)",
             transform=axC.transAxes, ha="right", va="bottom", fontsize=5.8, fontweight="bold", color="#0B4F6C",
             bbox=dict(boxstyle="round,pad=0.18", fc="#F0F6FA", ec="#0B4F6C", lw=0.58))

    pb_ok = (bio["pb_fdr_within_naive"] <= 0.05) & (bio["ok_fdr_dom_within"] <= 0.05) & (tcls == "Within")
    pb_resc = (bio["pb_fdr_within_naive"] <= 0.05) & (bio["ok_fdr_dom_within"] > 0.05) & (tcls != "Within")
    pb_comp_tot = (bio["pb_fdr_within_naive"] <= 0.05) & (tcls == "Comp")
    pb_comp = pb_comp_tot & (bio["ok_fdr_dom_within"] > 0.05)
    bg = ~(pb_ok | pb_resc)
    frame_panel(axD); soft_grid(axD, "both")
    axD.scatter(bio.loc[bg, "ok_beta_shift"], bio.loc[bg, "ok_beta_within"], s=3.0, color="#CBD5E1", alpha=0.42, rasterized=True)
    axD.scatter(bio.loc[pb_ok, "ok_beta_shift"], bio.loc[pb_ok, "ok_beta_within"], s=6.8, color="#0B4F6C", alpha=0.75, label=f"Within DE ({ok_tp_n})", rasterized=True)
    axD.scatter(bio.loc[pb_resc, "ok_beta_shift"], bio.loc[pb_resc, "ok_beta_within"], s=9.0, color="#D95F02", alpha=0.84, label=f"PB FP prevented ({int(pb_resc.sum())})", rasterized=True)
    axD.scatter(bio.loc[pb_comp, "ok_beta_shift"], bio.loc[pb_comp, "ok_beta_within"], s=26, marker="D", color="#B2182B", edgecolors="white", lw=0.45, label=f"Comp-dom ({int(pb_comp.sum())}/{int(pb_comp_tot.sum())})", zorder=6)
    axD.axhline(0, color="#64748B", lw=0.6); axD.axvline(0, color="#64748B", lw=0.6)
    for gn, (ox, oy) in [("NRGN", (0.06, 0.25)), ("TPM4", (0.10, -0.26)), ("LST1", (-0.28, -0.26)), ("CUX1", (-0.30, 0.24))]:
        s = bio[bio["gene"] == gn]
        if len(s):
            gx, gy = float(s["ok_beta_shift"].iloc[0]), float(s["ok_beta_within"].iloc[0])
            axD.annotate(gn, xy=(gx, gy), xytext=(gx + ox, gy + oy), fontsize=6.4, fontweight="bold", color="#0F172A",
                         arrowprops=dict(arrowstyle="-", lw=0.6, color="#475569"))
    axD.set_xlim(-0.55, 0.65); axD.set_ylim(-1.1, 1.1)
    axD.set_xlabel(r"OpenKit Age+Sex-adj. $\hat{\beta}_{\mathrm{shift}}$ (Liu 46d)", fontsize=6.8)
    axD.set_ylabel(r"OpenKit Age+Sex-adj. $\hat{\beta}_{\mathrm{within}}$", fontsize=6.8)
    axD.set_title("Author-Annotated Reference Attribution (Liu 46d)", pad=5, fontsize=7.8)
    axD.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CBD5E1", fontsize=6.2)

    save_fig_exact(fig, FIG_DIR, "Figure_4")


# ==============================================================================
# FIGURE 5 (170.0 x 166.0 mm, 5 PANELS A-E -> Fig + Caption <= 216 mm!)
# ==============================================================================

def build_figure_5():
    H_MM = 166.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA = fig.add_axes([0.045, 0.635, 0.270, 0.295])
    axB1 = fig.add_axes([0.398, 0.816, 0.228, 0.114])
    axB2L = fig.add_axes([0.394, 0.562, 0.056, 0.148])
    axB2R = fig.add_axes([0.496, 0.562, 0.142, 0.148])
    axC = fig.add_axes([0.728, 0.585, 0.255, 0.340])
    axD1 = fig.add_axes([0.068, 0.072, 0.152, 0.340])
    axD2 = fig.add_axes([0.295, 0.072, 0.255, 0.340])
    axE = fig.add_axes([0.635, 0.072, 0.345, 0.340])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.348, 0.992)
    grid_label(fig, "C", 0.642, 0.992)
    grid_label(fig, "D", 0.008, 0.474)
    grid_label(fig, "E", 0.568, 0.474)

    zs = np.load(V10 / "spine_atlas_umap_and_alluvial.npz", allow_pickle=True)
    um_s = zs["umap"]; st_s = zs["state"]
    clean_sp = {
        "Endothelial_Vascular": "Endothelial", "Erythrocyte_Blood": "Erythrocyte",
        "Fibro_ECM_NP_AF": "Fibro-ECM Chond.", "Homeo_Chondrocyte": "Homeostatic Chond.",
        "Hypertrophic_Calcifying": "Hypertrophic Chond.", "Macrophage_Myeloid": "Macrophage",
        "Remodeling_Regen": "Remodeling Chond.", "T_NK_Lymphoid": "T/NK Lymphoid",
    }
    uniq_s = sorted(np.unique(st_s).tolist())
    sp_pal = ["#0B4F6C", "#2B8CBE", "#1B9E77", "#5A9B22", "#D49B00", "#D95F02", "#B2182B", "#7570B3"]
    for i, s in enumerate(uniq_s):
        m = (st_s == s)
        lbl = next((v for k, v in clean_sp.items() if s.startswith(k[:10])), s.replace("_", " "))
        axA.scatter(um_s[m, 0], um_s[m, 1], s=0.85, color=sp_pal[i % len(sp_pal)], alpha=0.70, label=lbl, rasterized=True)
    frame_panel(axA); axA.set_xticks([]); axA.set_yticks([])
    axA.set_xlabel("Spine IVD UMAP 1", fontsize=6.8); axA.set_ylabel("UMAP 2", fontsize=6.8)
    axA.set_title("7-Cohort IVD Discovery Atlas (254k)", pad=5, fontsize=7.6)
    axA.legend(loc="upper center", bbox_to_anchor=(0.50, -0.15), ncol=2, frameon=False,
               fontsize=6.1, markerscale=3.2, handletextpad=0.22, columnspacing=0.45)

    d4 = pd.read_csv(V17 / "V20_TableD4_Spine_RawPECAM1_ClosedVsV2_ExactAudit.tsv", sep="\t")
    raw_df = d4[d4["Category"] == "Raw_PECAM1_Pos"].set_index("Cohort")
    pure_df = d4[d4["Category"] == "Raw_EndoSpec_Pure_PECAM1_and_CDH5VWFCLDN5_notPTPRC"].set_index("Cohort")
    disc_key = "Discovery_7Cohort_IVD_All254k" if "Discovery_7Cohort_IVD_All254k" in raw_df.index else "Discovery_7Cohort_NP"
    b1_keys = [("7-Coh\nIVD", disc_key), ("GSE230809\n(11d)", "GSE230809_11d"), ("GSE153066\n(16d)", "GSE153066_16d")]
    xb1 = np.arange(len(b1_keys)); soft_grid(axB1, "y")
    b1_pec = [float(raw_df.loc[k, "Pct"]) for _, k in b1_keys]
    b1_pure = [float(pure_df.loc[k, "Pct"]) for _, k in b1_keys]
    axB1.bar(xb1 - 0.18, b1_pec, width=0.33, color="#1B9E77", label="PECAM1+", zorder=3)
    axB1.bar(xb1 + 0.18, b1_pure, width=0.33, color="#0B4F6C", label="Endo-spec.*", zorder=4)
    ymax1 = max(max(b1_pec) * 1.68, 8.8)
    axB1.set_xlim(-0.58, 2.58); axB1.set_ylim(0, ymax1); axB1.set_xticks(xb1); axB1.set_xticklabels([x[0] for x in b1_keys], fontsize=5.8)
    axB1.set_ylabel("Positive (%)", fontsize=6.2); axB1.set_title("PECAM1+ vs Endo-Specific*", fontsize=6.7, pad=13)
    axB1.legend(loc="lower center", bbox_to_anchor=(0.50, 1.00), ncol=2, frameon=False, fontsize=5.65, handletextpad=0.2, columnspacing=0.45)
    for xi, (vp, ve) in enumerate(zip(b1_pec, b1_pure)):
        axB1.text(xi - 0.18, vp + ymax1 * 0.03, f"{vp:.2f}", ha="center", va="bottom", fontsize=5.65, color="#0F5132", fontweight="bold")
        axB1.text(xi + 0.18, ve + ymax1 * 0.03, f"{ve:.2f}", ha="center", va="bottom", fontsize=5.65, color="#0B4F6C", fontweight="bold")

    # Separate donor-avg (left axis, 0-110%) from cell-level (right axis, 0-11.5%) — ZERO mixed Y-axis!
    unc_all = float(d4[d4["Category"] == "Model_Closed_Uncentered_DonorMean_All11d"]["Pct"].iloc[0])
    c_230 = d4[(d4["Category"] == "Model_Closed_EnsNoOOD_CellLevel") & (d4["Cohort"] == "GSE230809_11d")].iloc[0]
    v2_230 = d4[(d4["Category"] == "Model_OpenKit_v2_CellLevel") & (d4["Cohort"] == "GSE230809_11d")].iloc[0]
    c_153 = d4[(d4["Category"] == "Model_Closed_EnsNoOOD_CellLevel") & (d4["Cohort"] == "GSE153066_16d")].iloc[0]
    v2_153 = d4[(d4["Category"] == "Model_OpenKit_v2_CellLevel") & (d4["Cohort"] == "GSE153066_16d")].iloc[0]

    soft_grid(axB2L, "y")
    axB2L.bar([0], [unc_all], width=0.58, color="#B2182B", zorder=3)
    axB2L.text(0, unc_all + 3.0, f"{unc_all:.1f}%", ha="center", va="bottom", fontsize=5.8, fontweight="bold", color="#991B1B")
    axB2L.set_xlim(-0.6, 0.6); axB2L.set_ylim(0, 114); axB2L.set_yticks([0, 50, 100])
    axB2L.set_xticks([0]); axB2L.set_xticklabels(["Unc.\n230"], fontsize=5.8)
    axB2L.set_ylabel("Donor-avg (%)", fontsize=6.0, labelpad=1); axB2L.set_title("Donor-avg", fontsize=6.4, pad=4, color="#991B1B")

    b2r_lbls = ["Cl.\n230", "Op.\n230*", "Cl.\n153", "Op.\n153*"]
    b2r_vals = [float(c_230["Pct"]), float(v2_230["Pct"]), float(c_153["Pct"]), float(v2_153["Pct"])]
    xb2r = np.arange(len(b2r_lbls)); soft_grid(axB2R, "y")
    axB2R.bar(xb2r, b2r_vals, width=0.60, color=["#D95F02", "#0B4F6C", "#D95F02", "#0B4F6C"], zorder=3)
    for xi, vv in enumerate(b2r_vals):
        extra = f"\n({float(v2_230['Union_OOD_Pct']):.0f}%)" if xi == 1 else (f"\n({float(v2_153['Union_OOD_Pct']):.0f}%)" if xi == 3 else "")
        y_off = 0.45 if xi in (0, 2) else 1.45
        axB2R.text(xi, vv + y_off, f"{vv:.1f}%{extra}" if vv >= 5 else f"{vv:.2f}%{extra}", ha="center", va="bottom",
                   fontsize=5.55, fontweight="bold", color="#9A3412" if xi in (0, 2) else "#0B4F6C")
    axB2R.set_xlim(-0.62, 3.62); axB2R.set_xticks(xb2r); axB2R.set_xticklabels(b2r_lbls, fontsize=5.75)
    axB2R.set_ylim(0, 12.2); axB2R.set_yticks([0, 4, 8]); axB2R.set_ylabel("Cell-level (%)", fontsize=6.0, labelpad=1)
    axB2R.set_title("OpenKit Cell-level (*OOD)", fontsize=6.4, pad=4, color="#0B4F6C")

    v3_df = pd.read_csv(V3 / "P2_V3_LOCKED_DECISION_VERDICT.tsv", sep="\t").iloc[0]
    def _ci(s):
        p = str(s).strip("[]").split(","); return float(p[0]), float(p[1])
    lo_all, hi_all = _ci(v3_df["Primary_SimulBoot_CI_AllCell"])
    lo_log, hi_log = _ci(v3_df["Primary_SimulBoot_CI_ConvLog2"])
    ep = [
        ("Primary ΔR\n(All-Cell)", float(v3_df["Primary_DeltaR_vs_AllCell"]), lo_all, hi_all, "#B2182B"),
        ("Primary ΔR\n(Conv. Log2)", float(v3_df["Primary_DeltaR_vs_ConvLog2"]), lo_log, hi_log, "#B2182B"),
        ("Sens. 1 (No Trauma)\n[pt. est. only]", float(v3_df["Sens1_ExclTrauma_DeltaR"]), np.nan, np.nan, "#D95F02"),
        ("Sens. 2 (No Age Ext.)\n[pt. est. only]", float(v3_df["Sens2_ExclAge_DeltaR"]), np.nan, np.nan, "#D95F02"),
    ]
    yc = np.arange(len(ep)); soft_grid(axC, "x")
    axC.axvline(0.0, color="#0F172A", ls="--", lw=0.85, label="Null (0)")
    axC.axvline(0.10, color="#1B9E77", ls=":", lw=1.05, label="Pass (+0.10)")
    axC.axvspan(-0.26, 0.0, color="#FEF2F2", alpha=0.45, zorder=0)
    for yi, (_, pt, lo, hi, col) in enumerate(ep):
        if np.isfinite(lo):
            axC.errorbar(pt, yi, xerr=[[pt - lo], [hi - pt]], fmt="D", color=col, ms=4.3, lw=1.3, capsize=2.4, zorder=5)
            axC.text(pt, yi - 0.25, f"{pt:+.4f}", va="bottom", ha="center", fontsize=6.0, fontweight="bold", color=col)
        else:
            axC.scatter([pt], [yi], s=30, marker="s", color=col, zorder=5)
            axC.text(pt + 0.015, yi, f"{pt:+.4f}", va="center", ha="left", fontsize=6.0, color=col)
    axC.set_yticks(yc); axC.set_yticklabels([r[0] for r in ep], fontsize=5.8)
    axC.set_ylim(4.15, -0.60); axC.set_xlim(-0.26, 0.23)
    axC.set_xlabel("Pre-locked GSE230809 ΔR (primary 95% CI)", fontsize=6.5); axC.set_title("Pre-Locked Replication Boundary", pad=15, fontsize=7.6)
    axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=6.3, handletextpad=0.25)
    axC.text(0.50, 0.04, "Primary 95% CIs cross 0; all < +0.10 pass", transform=axC.transAxes, ha="center", va="bottom",
             fontsize=5.8, fontweight="bold", color="#991B1B", bbox=dict(boxstyle="round,pad=0.15", fc="#FFF5F5", ec="#DC2626", lw=0.58))

    ages = pd.read_csv(V17 / "V20_TableD5_Spine_DonorAge_Audit.tsv", sep="\t")
    groups_age = [
        ("230\nCtrl", ages[(ages["Cohort"] == "GSE230809") & (ages["Degeneration"] == "Healthy")]["Age_Years"].dropna().to_numpy(), "#2B8CBE"),
        ("230\nDeg", ages[(ages["Cohort"] == "GSE230809") & (ages["Degeneration"] != "Healthy")]["Age_Years"].dropna().to_numpy(), "#B2182B"),
        ("153\nCtrl", ages[(ages["Cohort"] == "GSE153066") & (ages["Degeneration"].str.contains("Normal|Healthy", case=False))]["Age_Years"].dropna().to_numpy(), "#1B9E77"),
        ("153\nDeg", ages[(ages["Cohort"] == "GSE153066") & (~ages["Degeneration"].str.contains("Normal|Healthy", case=False))]["Age_Years"].dropna().to_numpy(), "#D95F02"),
    ]
    rng_a = np.random.default_rng(11); soft_grid(axD1, "y")
    for xi, (glbl, arr, col) in enumerate(groups_age):
        axD1.scatter(xi + rng_a.uniform(-0.18, 0.18, len(arr)), arr, s=24, color=col, edgecolors="white", lw=0.45, zorder=4)
        axD1.plot([xi - 0.25, xi + 0.25], [np.median(arr), np.median(arr)], color="#0F172A", lw=1.45, zorder=5)
    axD1.axvline(1.5, color="#CBD5E1", lw=0.85, ls="--")
    axD1.set_xticks(range(4)); axD1.set_xticklabels([g[0] for g in groups_age], fontsize=6.3)
    axD1.set_ylim(15, 76); axD1.set_ylabel("Donor age (years)", fontsize=7.0); axD1.set_title("Donor Ages (medians)", pad=5, fontsize=7.4)

    g230 = pd.read_csv(DEV / "V16_TableD2_GSE230809_v2_GeneTable.tsv", sep="\t")
    u_sig, a_sig = g230["p_dom_within_unadj"] < 0.05, g230["p_dom_within_ageadj"] < 0.05
    lost, kept, gained, other = u_sig & (~a_sig), u_sig & a_sig, (~u_sig) & a_sig, ~(u_sig | a_sig)
    frame_panel(axD2); soft_grid(axD2, "both")
    axD2.scatter(g230.loc[other, "beta_within_unadj"], g230.loc[other, "beta_within_ageadj"], s=2.8, color="#CBD5E1", alpha=0.40, rasterized=True)
    axD2.scatter(g230.loc[lost, "beta_within_unadj"], g230.loc[lost, "beta_within_ageadj"], s=6.5, color="#D95F02", alpha=0.80, label=f"Lost ({int(lost.sum())})", rasterized=True)
    axD2.scatter(g230.loc[gained, "beta_within_unadj"], g230.loc[gained, "beta_within_ageadj"], s=6.5, color="#1B9E77", alpha=0.82, label=f"New (+{int(gained.sum())})", rasterized=True)
    axD2.scatter(g230.loc[kept, "beta_within_unadj"], g230.loc[kept, "beta_within_ageadj"], s=8.0, color="#0B4F6C", alpha=0.92, label=f"Retained ({int(kept.sum())})", rasterized=True)
    axD2.plot([-1.8, 1.8], [-1.8, 1.8], "--", color="#64748B", lw=0.7)
    axD2.set_xlim(-1.8, 1.8); axD2.set_ylim(-1.8, 1.8)
    axD2.set_xlabel(r"Unadjusted $\hat{\beta}_{\mathrm{within}}$", fontsize=7.0); axD2.set_ylabel(r"Age-adj. $\hat{\beta}_{\mathrm{within}}$ (~Deg+Age)", fontsize=7.0)
    axD2.set_title("GSE230809: 804→449 (0 FDR≤0.05)", pad=5, fontsize=7.3)
    axD2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.93, edgecolor="#CBD5E1", fontsize=6.1, handletextpad=0.25)
    axD2.text(0.97, 0.04, "804 = 159 + 645\n449 = 159 + 290", transform=axD2.transAxes, ha="right", va="bottom",
              fontsize=6.1, fontweight="bold", color="#0F172A", bbox=dict(boxstyle="round,pad=0.16", fc="#F8FAFC", ec="#94A3B8", lw=0.55))

    top6 = pd.read_csv(V17 / "V18_GSE153066_CleanHGNC_TopGenes.tsv", sep="\t").head(6)
    xe = np.arange(len(top6)); soft_grid(axE, "y"); axE.axhline(0, color="#334155", lw=0.75)
    axE.bar(xe - 0.25, top6["beta_total_agesexadj"], width=0.23, color="#94A3B8", label=r"$\hat{\beta}_{\mathrm{total}}$", zorder=3)
    axE.bar(xe, top6["beta_shift_agesexadj"], width=0.23, color="#D95F02", label=r"$\hat{\beta}_{\mathrm{shift}}$", zorder=4)
    axE.bar(xe + 0.25, top6["beta_within_agesexadj"], width=0.23, color="#0B4F6C", label=r"$\hat{\beta}_{\mathrm{within}}$", zorder=5)
    axE.set_xticks(xe)
    axE.set_xticklabels([f"{r['gene']}\n.{int(round(r['p_dom_within_agesexadj']*1000)):03d}" for _, r in top6.iterrows()], fontsize=6.3)
    axE.set_xlabel(r"Top-6 clean HGNC genes (nominal $p_{\mathrm{dom}}$)", fontsize=6.9)
    axE.set_ylabel(r"Adjusted $\hat{\beta}$ (scaled to pooled CP10K)", fontsize=6.7); axE.set_ylim(-1.35, 1.15)
    axE.set_title("Exploratory GSE153066 Top-6 (all FDR=1.00)", pad=20, fontsize=7.5)
    axE.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=6.6, handletextpad=0.3)

    save_fig_exact(fig, FIG_DIR, "Figure_5")


# ==============================================================================
# FIGURE 6 (170.0 x 162.0 mm, 4 PANELS A-D -> Fig + Caption <= 206 mm!)
#   UPGRADED Panel A: Dedicated upper status strip for "FDR <= 0.10 calls:
#   0 (FAR N/A)" physically separated from y = 0 so 0 calls is never mistaken
#   for 0% FAR!
# ==============================================================================

def build_figure_6(no_ai: bool = False):
    H_MM = 162.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA_strip = fig.add_axes([0.068, 0.858, 0.268, 0.062])
    axA = fig.add_axes([0.068, 0.564, 0.268, 0.278])
    axB = fig.add_axes([0.415, 0.564, 0.255, 0.356])
    axC = fig.add_axes([0.742, 0.564, 0.238, 0.356])
    axD = fig.add_axes([0.022, 0.020, 0.958, 0.432])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.348, 0.992)
    grid_label(fig, "C", 0.678, 0.992)
    grid_label(fig, "D", 0.008, 0.494)

    p4_cpu = pd.read_csv(V30 / "V30_Vacc5P_54ADT_SingleThread_Official.tsv", sep="\t")
    p4_gpu = pd.read_csv(V17 / "V17_TableP4A_GSE164378_5P_Pure54ADT_FullComparison.tsv", sep="\t")
    p4s_c = p4_cpu[p4_cpu["GeneSet"] == "AllExpressed"].set_index("Method")
    p4s_g = p4_gpu[(p4_gpu["TruthDef"] == "Pure54ADT_ZeroRNA") & (p4_gpu["GeneSet"] == "AllExpressed")].set_index("Method")
    a_meths = [
        ("OpenKit_v2_EB", "c"), ("Harmony_Transfer_3Way_EB", "c"),
        ("scANVI_3Way_OpenOOD_EB", "g"), ("scPoli_3Way_OpenOOD_EB", "g"), ("Pseudobulk_EB_DE", "c"),
    ]
    xa = np.arange(len(a_meths))
    f10_a = [float((p4s_c if s == "c" else p4s_g).loc[m, "FAR_cov10"]) * 100 for m, s in a_meths]
    nc10_a = [int((p4s_c if s == "c" else p4s_g).loc[m, "N_Called_FDR10"]) for m, s in a_meths]
    fdr10_a = [float((p4s_c if s == "c" else p4s_g).loc[m, "FAR_FDR10"]) * 100 if nc > 0 else np.nan for (m, s), nc in zip(a_meths, nc10_a)]

    # Dedicated non-numeric top status strip separating "0 calls (FAR N/A)" from y=0 axis!
    axA_strip.set_xlim(-0.55, 4.55); axA_strip.set_ylim(0, 1); axA_strip.set_axis_off()
    axA_strip.add_patch(FancyBboxPatch((-0.52, 0.04), 5.04, 0.92, boxstyle="round,pad=0.02,rounding_size=0.08",
                                       fc="#F4F8FB", ec="#94A3B8", lw=0.62, zorder=1))
    axA_strip.text(2.0, 0.77, "FDR ≤ 0.10 calls (empirical FAR)", ha="center", va="center",
                   fontsize=5.85, fontweight="bold", color="#334155", zorder=3)
    for xi, (nc, fv) in enumerate(zip(nc10_a, fdr10_a)):
        if nc == 0:
            axA_strip.text(xi, 0.28, "0\n(N/A)", ha="center", va="center", fontsize=5.75,
                           fontweight="bold" if xi == 0 else "normal", color="#0B4F6C", zorder=3)
        else:
            axA_strip.text(xi, 0.28, f"{nc}\n({fv:.1f}%)", ha="center", va="center", fontsize=5.7,
                           fontweight="bold", color="#B2182B", zorder=3)
    axA_strip.set_title("Sparse Control: Vacc 5' (85 TP)", pad=4, fontsize=7.6)

    soft_grid(axA, "y")
    axA.bar(xa - 0.18, f10_a, width=0.34, color="#CBD5E1", edgecolor="#475569", lw=0.6, label="Forced top-10% obs.", zorder=3)
    for xi, (fv10, nc, fv) in enumerate(zip(f10_a, nc10_a, fdr10_a)):
        axA.text(xi - 0.18, fv10 + 1.8, f"{fv10:.1f}%", ha="center", va="bottom", fontsize=5.65, color="#334155")
        if nc > 0:
            axA.bar(xi + 0.18, fv, width=0.34, color="#B2182B", label="FDR≤0.10 FAR (n>0)", zorder=4)
            axA.text(xi + 0.18, fv * 0.50, f"{fv:.1f}%", ha="center", va="center", rotation=90, fontsize=6.3, fontweight="bold", color="white", zorder=7)
    axA.axhline(71.67, color="#0F766E", ls="--", lw=1.05, label="Min. floor 71.7% (85 TP)", zorder=5)
    axA.set_xlim(-0.55, 4.55)
    axA.set_xticks(xa); axA.set_xticklabels(["OpenKit", "Harmony", "scANVI\nOpen", "scPoli\nOpen", "Whole\nPB"], fontsize=5.75)
    axA.set_ylim(0, 134); axA.set_yticks([0, 25, 50, 75, 100]); axA.set_ylabel("FAR (%)", fontsize=7.0)
    axA.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#CBD5E1", fontsize=5.65, borderpad=0.22, labelspacing=0.16)

    m_f10 = pd.read_csv(V30 / "V30_Master_10Regime_FAR10.tsv", sep="\t").set_index("Method")
    m_aur = pd.read_csv(V30 / "V30_Master_10Regime_AURC.tsv", sep="\t").set_index("Method")
    cols_9 = [c for c in m_f10.columns if not c.startswith("Mean_") and "54ADT" not in c]
    m_f10["Mean9"] = m_f10[cols_9].mean(axis=1); m_aur["Mean9"] = m_aur[cols_9].mean(axis=1)
    pb_f10_val = float(m_f10.loc["Pseudobulk_EB_DE", "Mean9"])
    frame_panel(axB); soft_grid(axB, "both")
    for m in m_f10.index:
        if m == "Pseudobulk_EB_DE": continue
        xv, yv = m_f10.loc[m, "Mean9"], m_aur.loc[m, "Mean9"]
        is_v2 = (m == "OpenKit_v2_EB")
        is_po = (m == "scPoli_3Way_OpenOOD_EB")
        axB.scatter(xv, yv, s=82 if is_v2 else (28 if is_po else 24), marker="*" if is_v2 else ("D" if is_po else "o"),
                    facecolors="none" if is_po else PAL.get(m, "#555"),
                    edgecolors="#0F172A" if is_v2 else (PAL.get(m, "#555") if is_po else "white"),
                    lw=0.6 if is_v2 else (1.05 if is_po else 0.45), zorder=7 if is_v2 else (6 if is_po else 4))
    # Hand-tuned collision-free labels for ALL 15 plotted methods under exact V30 single-thread SSOT!
    manual_b = {
        "OpenKit_v2_EB":               (11.15, 0.3982, "left",  True,  "OpenKit"),
        "Soft_kMeans_Nbhd_DE":         (11.15, 0.3866, "left",  False, "Soft-kMeans\nNbhd"),
        "scANVI_3Way_OpenOOD_EB":      (11.15, 0.4050, "left",  False, SHORT["scANVI_3Way_OpenOOD_EB"]),
        "scANVI_3Way_1BinUnk_EB":      (11.15, 0.4118, "left",  False, SHORT["scANVI_3Way_1BinUnk_EB"]),
        "scPoli_3Way_Closed_EB":       (11.15, 0.4190, "left",  False, SHORT["scPoli_3Way_Closed_EB"]),
        "scPoli_3Way_1BinUnk_EB":      (11.15, 0.4272, "left",  False, SHORT["scPoli_3Way_1BinUnk_EB"]),
        "Simple_1Bin_Unk_3Way_EB":     (11.15, 0.4360, "left",  False, SHORT["Simple_1Bin_Unk_3Way_EB"]),
        "scPoli_3Way_OpenOOD_EB":      (11.15, 0.4452, "left",  False, SHORT["scPoli_3Way_OpenOOD_EB"]),
        "SingleR_Official_3Way_EB":    (23.15, 0.3970, "right", False, SHORT["SingleR_Official_3Way_EB"]),
        "Harmony_Transfer_3Way_EB":    (23.15, 0.4046, "right", False, SHORT["Harmony_Transfer_3Way_EB"]),
        "OpenKit_v1_Legacy":           (23.15, 0.4122, "right", False, SHORT["OpenKit_v1_Legacy"]),
        "CellTypist_Official_3Way_EB": (23.15, 0.4198, "right", False, SHORT["CellTypist_Official_3Way_EB"]),
        "Hard_LogReg_3Way_EB":         (23.15, 0.4274, "right", False, SHORT["Hard_LogReg_3Way_EB"]),
        "scANVI_3Way_Closed_EB":       (23.15, 0.4418, "right", False, SHORT["scANVI_3Way_Closed_EB"]),
        "Scanpy_Ingest_3Way_EB":       (23.15, 0.4472, "right", False, SHORT["Scanpy_Ingest_3Way_EB"]),
    }
    for m, (tx, ty, ha_m, bld, ltxt) in manual_b.items():
        xv, yv = float(m_f10.loc[m, "Mean9"]), float(m_aur.loc[m, "Mean9"])
        axB.annotate(ltxt, xy=(xv, yv), xytext=(tx, ty), ha=ha_m, va="center",
                     fontsize=5.55 if not bld else 6.0, fontweight="bold" if bld else "normal", color=PAL.get(m, "#334155"),
                     arrowprops=dict(arrowstyle="-", lw=0.42, color="#94A3B8"))
    axB.set_xlim(10.85, 23.45); axB.set_ylim(0.3825, 0.4520)
    axB.set_xlabel("9-Regime Mean FAR@10% (%)", fontsize=7.0); axB.set_ylabel("9-Regime Mean AURC", fontsize=7.0)
    axB.set_title(f"9-Regime Pareto (PB: {pb_f10_val:.1f}%)", pad=5, fontsize=7.7)
    ok_f10_9, ok_aur_9 = float(m_f10.loc["OpenKit_v2_EB", "Mean9"]), float(m_aur.loc["OpenKit_v2_EB", "Mean9"])
    km_key = "Soft_kMeans_Nbhd_DE" if "Soft_kMeans_Nbhd_DE" in m_f10.index else "kNN_Neighborhood_DE"
    km_f10_9, km_aur_9 = float(m_f10.loc[km_key, "Mean9"]), float(m_aur.loc[km_key, "Mean9"])
    # Also compute exact 6-independent-cohort equal-weighted ranks (collapsing BMMC 3->1, RA 2->1)
    c6_f10 = pd.DataFrame({
        "BMMC": m_f10[["BMMC_Omit16_FullLib", "BMMC_Complete10_FullLib", "BMMC_Emergent4_Omit"]].mean(axis=1),
        "GSE155673": m_f10["GSE155673_Nat12d_10x"], "Wilk": m_f10["Wilk44k_13d_SeqWell"],
        "MARSseq": m_f10["PROSP_MARSseq_66d_MM"], "Liu": m_f10["PROSP_Liu_46d_5pCOVID_Adj"],
        "RA": m_f10[["PROSP_RA_36d_Nat_Adj", "PROSP_RA_36d_Omit_Adj"]].mean(axis=1),
    }).mean(axis=1)
    c6_aur = pd.DataFrame({
        "BMMC": m_aur[["BMMC_Omit16_FullLib", "BMMC_Complete10_FullLib", "BMMC_Emergent4_Omit"]].mean(axis=1),
        "GSE155673": m_aur["GSE155673_Nat12d_10x"], "Wilk": m_aur["Wilk44k_13d_SeqWell"],
        "MARSseq": m_aur["PROSP_MARSseq_66d_MM"], "Liu": m_aur["PROSP_Liu_46d_5pCOVID_Adj"],
        "RA": m_aur[["PROSP_RA_36d_Nat_Adj", "PROSP_RA_36d_Omit_Adj"]].mean(axis=1),
    }).mean(axis=1)
    axB.text(0.97, 0.03,
             f"9-Reg: {ok_f10_9:.2f}% (#1) / {ok_aur_9:.4f}\n"
             f"6-Coh: {float(c6_f10.loc['OpenKit_v2_EB']):.2f}% / {float(c6_aur.loc['OpenKit_v2_EB']):.4f} (#1)",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=5.65, fontweight="bold", color="#0B4F6C",
             bbox=dict(boxstyle="round,pad=0.16", fc="#F0F6FA", ec="#0B4F6C", lw=0.58))

    sc_df = pd.read_csv(DEV / "V16_TableE1_OpenKit_v2_Scalability_5k_to_80k.tsv", sep="\t")
    rf_df = pd.read_csv(V17 / "V20_TableE2_ReferenceFit_Runtime.tsv", sep="\t").set_index("Stage")
    fit10, fit18 = float(rf_df.loc["Reference_Model_Fit_10k_Liu", "Runtime_Sec"]), float(rf_df.loc["Reference_Model_Fit_18k_HaoPBMC", "Runtime_Sec"])
    n18 = int(rf_df.loc["Reference_Model_Fit_18k_HaoPBMC", "N_Cells"])
    frame_panel(axC); soft_grid(axC, "both")
    slope = sc_df["Runtime_Sec"].iloc[-1] / (sc_df["N_Cells"].iloc[-1] / 1e3)
    axC.plot([0, 80], [0, slope * 80], "--", color="#94A3B8", lw=0.9, label=f"O(N): {slope*10:.2f}s/10k")
    axC.plot(sc_df["N_Cells"] / 1e3, sc_df["Runtime_Sec"], "o-", color="#0B4F6C", lw=1.75, ms=4.8, label="Post-fit query CPU", zorder=5)
    for (_, r), (dx, dy) in zip(sc_df.iterrows(), [(12, -0.05), (13, -0.05), (-2, 0.56), (-5, 0.56), (-10, 0.48)]):
        axC.text(r["N_Cells"] / 1e3 + dx, r["Runtime_Sec"] + dy, f"{r['Runtime_Sec']:.2f}s", ha="center", va="center", fontsize=6.2, fontweight="bold", color="#0B4F6C")
    axC.set_xlabel("Query cells (k; 3k g, 46d)", fontsize=7.0); axC.set_ylabel("Post-fit CPU time (s)", fontsize=7.0)
    axC.set_xlim(0, 92); axC.set_ylim(-0.25, 6.4); axC.set_title("Post-Fit Scaling (80k: 4.69 s)", pad=5, fontsize=7.7)
    axC.legend(loc="upper left", frameon=False, fontsize=6.0)
    axC.text(0.97, 0.05, f"One-time ref fit:\n10k: {fit10:.2f}s | {n18/1e3:.1f}k: {fit18:.2f}s",
             transform=axC.transAxes, ha="right", va="bottom", fontsize=5.75, color="#334155",
             bbox=dict(boxstyle="round,pad=0.18", fc="#F8FAFC", ec="#CBD5E1", lw=0.58))

    _draw_fig6d_uniform_cards(axD, fig, no_ai=no_ai)
    fig.text(0.502, 0.474, "OpenKit (openkit-sc) Practical Deployment Workflow: Coverage Check & Unified Three-Way Engine",
             ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#0B4F6C")

    # Pure-vector no_ai=True is now the PRIMARY Springer Nature / Genome Biology submission figure!
    save_fig_exact(fig, FIG_DIR if no_ai else NOAI_DIR, "Figure_6" if no_ai else "Figure_6_illustrated", make_tif=no_ai)


def build_figure_7():
    """
    NEW Main Figure 7 (170.0 x 168.0 mm, pure vector, >=5.5 pt readable text):
      A: Non-Circular Gamma-Poisson NB Count Benchmark (Table S59 v31) — FDP & Trap-Marker FPR across Omitted2, SingleArm & SingleLineageDE
      B: Sensitivity vs FDP Pareto across Omitted + Single-Arm NB Regimes (+ SingleLineageDE, CompleteRef & Pure-Null callout)
      C: Unified 3,000-Gene E-MTAB-10026 Sentinels incl. BOTH KLRB1 & NCR3 + Ultra-Pure TPM4 Audit (Table S61)
      D: Natural Zero-Deletion 66-Donor Human Multiple Myeloma ALL 6 Methods incl. CellTypist + Drivers (Table S62)
    """
    H_MM = 168.0
    fig = plt.figure(figsize=(W_FULL, H_MM * MM_TO_IN))
    axA = fig.add_axes([0.155, 0.558, 0.352, 0.308])
    axB = fig.add_axes([0.590, 0.558, 0.390, 0.354])
    axC = fig.add_axes([0.105, 0.064, 0.395, 0.372])
    axD_top = fig.add_axes([0.655, 0.298, 0.328, 0.164])
    axD_bot = fig.add_axes([0.655, 0.064, 0.328, 0.156])

    grid_label(fig, "A", 0.008, 0.992)
    grid_label(fig, "B", 0.525, 0.992)
    grid_label(fig, "C", 0.008, 0.494)
    grid_label(fig, "D", 0.525, 0.494)

    # ---- PANEL A: Non-Circular NB Benchmark Trap-Marker FPR & Empirical FDP (3 Stress Regimes) ----
    s59 = pd.read_csv(V30 / "V31_TableS59_NonCircular_NB_GatedTwoStage_Summary.tsv", sep="\t")
    s59_i = s59.set_index(["Regime", "Method"])
    meth_a = [
        ("OpenKit_3Way_minProp0005", "OpenKit 3-Way", "#0B4F6C"),
        ("OpenKit_Gated_TwoStage_PyDESeq2", "OpenKit-Gated\nPyDESeq2", "#0F766E"),
        ("OpenKit_Gated_TwoStage_edgeR", "OpenKit-Gated\nedgeR QL", "#0284C7"),
        ("OpenKit_Ungated_Sshared_edgeR", "OpenKit Ungated\n(ablation)", "#D97706"),
        ("SingleR_Official_limma_Omnibus", "SingleR+limma\nACAT", "#64748B"),
        ("SingleR_Official_PyDESeq2_Omnibus", "SingleR+PyDESeq2\nACAT", "#7C3AED"),
        ("SingleR_Official_edgeR_Omnibus", "SingleR+edgeR\nACAT", "#EA580C"),
        ("CellTypist_Official_edgeR_Omnibus", "CellTypist+edgeR\nACAT", "#DC2626"),
        ("WholeCohort_PyDESeq2", "WholeCohort\nPyDESeq2", "#991B1B"),
    ]
    ya = np.arange(len(meth_a))
    soft_grid(axA, "x")
    fdp_omit = [float(s59_i.loc[("NB_OmittedLineages_2Missing", m), "Empirical_FDP_FDR05"]) * 100 for m, _, _ in meth_a]
    trap_omit = [float(s59_i.loc[("NB_OmittedLineages_2Missing", m), "TrapMarker_FPR_FDR05"]) * 100 for m, _, _ in meth_a]
    fdp_sing = [float(s59_i.loc[("NB_SingleArm_Emergent_Sinsuff", m), "Empirical_FDP_FDR05"]) * 100 for m, _, _ in meth_a]
    trap_sing = [float(s59_i.loc[("NB_SingleArm_Emergent_Sinsuff", m), "TrapMarker_FPR_FDR05"]) * 100 for m, _, _ in meth_a]
    fdp_1lin = [float(s59_i.loc[("NB_SingleLineageDE_Omitted2", m), "Empirical_FDP_FDR05"]) * 100 for m, _, _ in meth_a]
    trap_1lin = [float(s59_i.loc[("NB_SingleLineageDE_Omitted2", m), "TrapMarker_FPR_FDR05"]) * 100 for m, _, _ in meth_a]

    axA.barh(ya - 0.24, fdp_omit, height=0.22, color="#0B4F6C", alpha=0.90, label="Omit-2 Pan FDP", zorder=3)
    axA.barh(ya + 0.00, fdp_sing, height=0.22, color="#D97706", alpha=0.90, label="1-Arm Pan FDP", zorder=3)
    axA.barh(ya + 0.24, fdp_1lin, height=0.22, color="#7C3AED", alpha=0.85, label="Omit-2 1-Lin FDP", zorder=3)
    axA.scatter(trap_omit, ya - 0.24, s=16, marker="D", color="#F8FAFC", edgecolors="#0F172A", lw=0.65, zorder=5, label="Trap FPR (D/Omit)")
    axA.scatter(trap_sing, ya + 0.00, s=16, marker="^", color="#FEE2E2", edgecolors="#991B1B", lw=0.65, zorder=5, label="Trap FPR (1-Arm)")
    axA.scatter(trap_1lin, ya + 0.24, s=16, marker="s", color="#EDE9FE", edgecolors="#4C1D95", lw=0.65, zorder=5, label="Trap FPR (1-Lin)")
    for yi, (fo, fs, f1, to, ts, t1) in enumerate(zip(fdp_omit, fdp_sing, fdp_1lin, trap_omit, trap_sing, trap_1lin)):
        tmax = max(to, ts, t1)
        xmax = max(fo, fs, f1, tmax)
        if yi == 0:
            axA.text(xmax + 2.0, yi, f"{fo:.1f}/{fs:.1f}/{f1:.0f}% (0% trap)", va="center", ha="left",
                     fontsize=5.6, fontweight="bold", color="#0F766E")
        elif yi in (1, 2):
            axA.text(xmax + 2.0, yi, f"{fo:.0f}/{fs:.0f}/{f1:.0f}% ({tmax:.1f}% trap)", va="center", ha="left",
                     fontsize=5.6, fontweight="bold", color="#0F766E")
        else:
            axA.text(xmax + 2.0, yi, f"{fo:.0f}/{fs:.0f}/{f1:.0f}%", va="center", ha="left",
                     fontsize=5.55, color="#334155")
    axA.axvline(5.0, color="#0F766E", ls="--", lw=0.8, zorder=2)
    axA.set_yticks(ya)
    axA.set_yticklabels([lb for _, lb, _ in meth_a], fontsize=5.8)
    axA.invert_yaxis()
    axA.set_xlim(0, 126)
    axA.set_xticks([0, 25, 50, 75, 100])
    axA.set_xlabel("Empirical FDP (%) & Trap FPR (markers; %, 3 regimes)", fontsize=6.3)
    axA.set_title("Non-Circular NB Benchmark (ACAT Omnibus)", fontsize=7.2, pad=36)
    axA.legend(loc="lower center", bbox_to_anchor=(0.48, 1.015), ncol=2, frameon=False, fontsize=5.55, handletextpad=0.18, columnspacing=0.35)

    # ---- PANEL B: Sensitivity vs FDP Pareto (Mean Omitted + Single-Arm, plus SingleLineage, CompleteRef & PureNull) ----
    frame_panel(axB); soft_grid(axB, "both")
    par_pts = [
        ("OpenKit_3Way_minProp0005", "OpenKit 3-Way", "#0B4F6C", "s", 46, (8.0, 79.0), "left"),
        ("OpenKit_Gated_TwoStage_PyDESeq2", "OpenKit-Gated\nPyDESeq2 (0% trap)", "#0F766E", "*", 108, (14.0, 90.2), "left"),
        ("OpenKit_Gated_TwoStage_edgeR", "OpenKit-Gated\nedgeR (0% trap)", "#0284C7", "D", 44, (17.5, 83.2), "left"),
        ("OpenKit_Ungated_Sshared_edgeR", "Ungated S_shared\n(ablation)", "#D97706", "^", 44, (22.5, 97.6), "right"),
        ("SingleR_Official_PyDESeq2_Omnibus", "SingleR+PyDESeq2", "#7C3AED", "o", 36, (44.0, 94.0), "right"),
        ("SingleR_Official_limma_Omnibus", "SingleR+limma", "#64748B", "o", 36, (47.5, 90.4), "right"),
        ("SingleR_Official_edgeR_Omnibus", "SingleR+edgeR", "#EA580C", "o", 36, (50.0, 86.4), "right"),
        ("CellTypist_Official_edgeR_Omnibus", "CellTypist+edgeR", "#DC2626", "o", 36, (68.5, 91.2), "right"),
        ("WholeCohort_PyDESeq2", "WholeCohort PB", "#991B1B", "X", 48, (53.5, 82.6), "right"),
    ]
    for m, lb, col, mk, sz, (tx, ty), ha_m in par_pts:
        xv = 0.5 * (float(s59_i.loc[("NB_OmittedLineages_2Missing", m), "Empirical_FDP_FDR05"])
                    + float(s59_i.loc[("NB_SingleArm_Emergent_Sinsuff", m), "Empirical_FDP_FDR05"])) * 100.0
        yv = 0.5 * (float(s59_i.loc[("NB_OmittedLineages_2Missing", m), "Within_Recall_FDR05"])
                    + float(s59_i.loc[("NB_SingleArm_Emergent_Sinsuff", m), "Within_Recall_FDR05"])) * 100.0
        axB.scatter(xv, yv, s=sz, marker=mk, color=col, edgecolors="#0F172A" if "Gated" in m else "white",
                    lw=0.65 if "Gated" in m else 0.45, zorder=7 if "Gated" in m else 4)
        axB.annotate(lb, xy=(xv, yv), xytext=(tx, ty), ha=ha_m, va="center",
                     fontsize=5.75 if "Gated" not in m else 6.0,
                     fontweight="bold" if "OpenKit" in m else "normal", color=col,
                     arrowprops=dict(arrowstyle="-", lw=0.45, color="#94A3B8"))
    axB.axvspan(0, 12.0, color="#ECFDF5", alpha=0.55, zorder=1)
    axB.set_xlim(-2.5, 70.0); axB.set_ylim(68.5, 102.5)
    axB.set_xlabel("Mean Empirical FDP: Omitted & Single-Arm (%)", fontsize=6.5)
    axB.set_ylabel("Mean Within-State Recall (%)", fontsize=6.5)
    axB.set_title("Recall–FDP Frontier (Pan-DE Stress + Insets)", fontsize=7.2, pad=5)
    c_fdp = float(s59_i.loc[("NB_CompShift_CompleteRef", "OpenKit_Gated_TwoStage_PyDESeq2"), "Empirical_FDP_FDR05"]) * 100
    c_rec = float(s59_i.loc[("NB_CompShift_CompleteRef", "OpenKit_Gated_TwoStage_PyDESeq2"), "Within_Recall_FDR05"]) * 100
    n_c3 = float(s59_i.loc[("NB_PureNull_CompleteRef", "OpenKit_3Way_minProp0005"), "N_Called_FDR05"])
    n_cg = float(s59_i.loc[("NB_PureNull_CompleteRef", "OpenKit_Gated_TwoStage_PyDESeq2"), "N_Called_FDR05"])
    l_fdp = float(s59_i.loc[("NB_SingleLineageDE_Omitted2", "OpenKit_Gated_TwoStage_PyDESeq2"), "Empirical_FDP_FDR05"]) * 100
    l_rec = float(s59_i.loc[("NB_SingleLineageDE_Omitted2", "OpenKit_Gated_TwoStage_PyDESeq2"), "Within_Recall_FDR05"]) * 100
    l_trp = float(s59_i.loc[("NB_SingleLineageDE_Omitted2", "OpenKit_Gated_TwoStage_PyDESeq2"), "TrapMarker_FPR_FDR05"]) * 100
    l_3w = float(s59_i.loc[("NB_SingleLineageDE_Omitted2", "OpenKit_3Way_minProp0005"), "Within_Recall_FDR05"]) * 100
    axB.text(0.97, 0.03,
             f"CompleteRef Gated PyDESeq2: {c_fdp:.2f}% FDP | {c_rec:.1f}% Rec\n"
             f"Single-Lin DE (Omit-2): 3-Way {l_3w:.0f}% -> Gated {l_rec:.1f}% ({l_fdp:.1f}% FDP, {l_trp:.1f}% trap)\n"
             f"Pure Null (1,500 g/rep): 3-Way {n_c3:.2f} | Gated {n_cg:.2f} calls",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=5.55, color="#0F172A",
             bbox=dict(boxstyle="round,pad=0.17", fc="#F8FAFC", ec="#0F766E", lw=0.6))

    # ---- PANEL C: Unified 3,000-Gene E-MTAB-10026 Sentinels (incl. BOTH KLRB1 & NCR3!) ----
    s61 = pd.read_csv(V30 / "V31_EMTAB10026_Unified3000_GatedTwoStage_ISGs.tsv", sep="\t").set_index("Gene")
    tpm = pd.read_csv(V30 / "V31_EMTAB10026_UltraPure_CD14Mono_TPM4_Audit.tsv", sep="\t")
    genes_c = [
        "IFI44L", "EPSTI1", "ISG15", "MX1", "IFIT3", "OAS1", "IFI6",
        "S100A8", "S100A9", "S100A12",
        "TPM4", "VCAN", "CD14",
        "CD3D", "CD3G", "LTB", "LYZ", "CD3E", "IL7R",
        "KLRB1", "NCR3",
    ]
    yc = np.arange(len(genes_c))
    soft_grid(axC, "x")
    neg_ung = [-np.log10(max(float(s61.loc[g, "Ungated_ACAT_FDR"]), 1e-12)) for g in genes_c]
    neg_gat = [-np.log10(max(float(s61.loc[g, "Gated_TwoStage_FDR"]), 1e-12)) for g in genes_c]
    axC.barh(yc - 0.19, neg_ung, height=0.34, color="#CBD5E1", edgecolor="#475569", lw=0.4, label="Ungated ACAT", zorder=3)
    bar_cols = [
        "#0F766E" if i < 10 else ("#D97706" if g == "KLRB1" else "#B2182B")
        for i, g in enumerate(genes_c)
    ]
    axC.barh(yc + 0.19, neg_gat, height=0.34, color=bar_cols, edgecolor="#0F172A", lw=0.35, label="OpenKit-Gated", zorder=4)
    axC.axvline(-np.log10(0.05), color="#B2182B", ls="--", lw=0.85, zorder=5)
    axC.axhline(9.5, color="#64748B", ls=":", lw=0.75)
    axC.axhline(12.5, color="#64748B", ls=":", lw=0.75)
    axC.axhline(18.5, color="#64748B", ls=":", lw=0.75)
    for yi, g in enumerate(genes_c):
        wf = float(s61.loc[g, "Stage1_within_frac"])
        gp = bool(s61.loc[g, "Stage1_Gate_Pass"])
        if yi < 10:
            axC.text(neg_gat[yi] + 0.22, yi, f"R={wf:.2f}", va="center", ha="left",
                     fontsize=5.5, fontweight="bold", color="#0F766E")
        elif g == "KLRB1":
            axC.text(neg_gat[yi] + 0.22, yi, f"Called (R={wf:.2f})", va="center", ha="left",
                     fontsize=5.5, fontweight="bold", color="#B45309")
        else:
            axC.text(max(neg_ung[yi], 0.15) + 0.22, yi, f"Blocked (R={wf:.2f})", va="center", ha="left",
                     fontsize=5.5, fontweight="bold", color="#991B1B")
    axC.set_yticks(yc); axC.set_yticklabels(genes_c, fontsize=5.55); axC.invert_yaxis()
    axC.set_xlim(0, 15.6); axC.set_xticks([0, 2, 4, 6, 8, 10, 12, 14])
    axC.set_xlabel(r"$-\log_{10}(\mathrm{BH\ FDR})$ (dashed = 0.05; R = Stage-1 within frac.)", fontsize=6.2)
    axC.set_title("E-MTAB-10026 3k: 7/7 ISGs, 0/6 Comp, KLRB1+NCR3", fontsize=7.0, pad=16)
    axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=5.65, handletextpad=0.22)
    tp_u = tpm[(tpm["Tier"].str.startswith("UltraStrict")) & (tpm["Gene"] == "TPM4")].iloc[0]
    axC.text(0.985, 0.025,
             f"Ultra-pure CD14_Mono (n={int(tp_u['N_Cells']):,}):\n"
             f"CD41/SELP<0, PPBP/PF4=0\n"
             f"TPM4 FC=+{float(tp_u['edgeR_log2FC_COVIDvsCtrl']):.2f}, FDR={float(tp_u['edgeR_FDR']):.1e}",
             transform=axC.transAxes, ha="right", va="bottom", fontsize=5.5, color="#1E293B",
             bbox=dict(boxstyle="round,pad=0.14", fc="#FEFCE8", ec="#CA8A04", lw=0.58), zorder=8)

    # ---- PANEL D: Natural Zero-Deletion 66-Donor Human Multiple Myeloma — ALL 6 METHODS incl. CellTypist! ----
    s62 = pd.read_csv(V30 / "V31_TableS62_NaturalMyeloma_ZeroDeletion_Sinsuff_Summary.tsv", sep="\t").set_index("Method")
    s62_g = pd.read_csv(V30 / "V31_TableS62_NaturalMyeloma_TopDiscovered_And_Blocked_Genes.tsv", sep="\t")

    m_d = [
        ("OpenKit_3Way_minProp0005", "OpenKit 3-Way", "#0B4F6C"),
        ("OpenKit_Gated_TwoStage_edgeR", "OpenKit-Gated edgeR", "#0F766E"),
        ("OpenKit_Ungated_Sshared_edgeR", "Ungated S_shared", "#D97706"),
        ("CellTypist_Official_edgeR_Omnibus", "CellTypist+edgeR", "#DC2626"),
        ("SingleR_Official_edgeR_Omnibus", "SingleR+edgeR", "#EA580C"),
        ("WholeCohort_edgeR_QL", "WholeCohort edgeR", "#991B1B"),
    ]
    yd = np.arange(len(m_d))
    soft_grid(axD_top, "x")
    rec_d = [float(s62.loc[m, "True_PlasmaDE_Recall"]) * 100 for m, _, _ in m_d]
    trap_d = [int(s62.loc[m, "Natural_Trap_Called"]) for m, _, _ in m_d]
    tot_d = [int(s62.loc[m, "Natural_Trap_Total"]) for m, _, _ in m_d]
    axD_top.barh(yd, rec_d, height=0.64, color=[c for _, _, c in m_d], alpha=0.88, zorder=3)
    for yi, (rv, tv, totv) in enumerate(zip(rec_d, trap_d, tot_d)):
        axD_top.text(rv + 1.8, yi, f"{rv:.1f}% ({tv}/{totv} traps)", va="center", ha="left",
                     fontsize=5.55, fontweight="bold" if (tv == 0 or "CellTypist" in m_d[yi][1]) else "normal",
                     color="#0F766E" if tv == 0 else ("#B91C1C" if "CellTypist" in m_d[yi][1] else "#1E293B"))
    axD_top.set_yticks(yd); axD_top.set_yticklabels([lb for _, lb, _ in m_d], fontsize=5.6); axD_top.invert_yaxis()
    axD_top.set_xlim(0, 158); axD_top.set_xticks([0, 25, 50, 75, 100])
    axD_top.set_xlabel("Author-Pure Plasma DE Recall (%)", fontsize=6.0)
    axD_top.set_title("Natural 66d Myeloma (0 Del; All 6 Methods)", fontsize=6.9, pad=5)

    # Bottom subpanel: Top 8 discovered within-plasma MM drivers (AuthorPurePlasma log2FC + Stage-1 R_within)
    top_mm = s62_g[s62_g["Role"] == "Discovered_WithinPlasma_MM_Driver"].head(8).copy()
    if "RPS19" not in set(top_mm["Gene"]):
        r_rps = s62_g[s62_g["Gene"] == "RPS19"]
        if len(r_rps):
            top_mm = pd.concat([top_mm.iloc[:7], r_rps], ignore_index=True)
    top_mm = top_mm.sort_values("AuthorPurePlasma_log2FC", ascending=False).reset_index(drop=True)
    yb = np.arange(len(top_mm))
    soft_grid(axD_bot, "x")
    cols_b = ["#0F766E" if g == "RPS19" else "#0B4F6C" for g in top_mm["Gene"]]
    axD_bot.barh(yb, top_mm["AuthorPurePlasma_log2FC"], height=0.64, color=cols_b, zorder=3)
    for yi, r in top_mm.iterrows():
        tag = " *rescued" if r["Gene"] == "RPS19" else ""
        axD_bot.text(float(r["AuthorPurePlasma_log2FC"]) + 0.06, yi,
                     f"+{float(r['AuthorPurePlasma_log2FC']):.2f} (R={float(r['Stage1_within_frac']):.2f}){tag}",
                     va="center", ha="left", fontsize=5.6,
                     fontweight="bold" if r["Gene"] == "RPS19" else "normal",
                     color="#0F766E" if r["Gene"] == "RPS19" else "#1E293B")
    axD_bot.set_yticks(yb); axD_bot.set_yticklabels(top_mm["Gene"], fontsize=5.75); axD_bot.invert_yaxis()
    axD_bot.set_xlim(0, 4.35); axD_bot.set_xticks([0, 1, 2, 3])
    axD_bot.set_xlabel(r"Author-Pure Plasma log2FC (Gated FDR $\leq 2\times 10^{-5}$)", fontsize=5.95)
    axD_bot.set_title("Top Within-Plasma MM Drivers", fontsize=6.8, pad=4)

    save_fig_exact(fig, FIG_DIR, "Figure_7", make_tif=True)


# ==============================================================================
# SUPPLEMENTARY FIGURES S1-S4 (ALL 170.0 mm, <= 176 mm height)
# ==============================================================================

def _draw_16x10_matrix(ax, fig, cax, df_mat, cols_10, nice_c, fmt_str, title_str):
    from scipy.stats import rankdata
    mat = df_mat[cols_10].to_numpy(dtype=float)
    mat_n = np.zeros_like(mat)
    for j in range(mat.shape[1]):
        c = mat[:, j]
        if np.nanmax(c) - np.nanmin(c) < 1e-12:
            mat_n[:, j] = 0.0  # All-equal tie column (e.g., MARS 0.0% across all 16 methods)
        else:
            rk = rankdata(c, method="average")
            mat_n[:, j] = (rk - 1.0) / max(len(c) - 1.0, 1.0)
    im = ax.imshow(mat_n, cmap="RdYlBu_r", aspect="auto", vmin=0, vmax=1)
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks([0.05, 0.95]); cb.set_ticklabels(["Best", "Worst"])
    cb.ax.tick_params(labelsize=6.3, length=0, pad=2); cb.set_label("Within-col rank only", fontsize=6.3)
    ax.axvline(8.5, color="#0F172A", lw=1.2, ls="--")
    ax.set_xticks(range(len(nice_c))); ax.set_xticklabels(nice_c, fontsize=6.2)
    gpu_set = {
        "scPoli_3Way_OpenOOD_EB", "scPoli_3Way_1BinUnk_EB", "scPoli_3Way_Closed_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_1BinUnk_EB", "scANVI_3Way_Closed_EB",
    }
    ax.set_yticks(range(len(df_mat.index)))
    ax.set_yticklabels([f"{SHORT.get(m, m)}†" if m in gpu_set else SHORT.get(m, m) for m in df_mat.index], fontsize=6.4)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax.text(j, i, fmt_str.format(float(mat[i, j]) + 1e-12), ha="center", va="center", fontsize=6.0,
                    color="white" if (mat_n[i, j] > 0.78 or mat_n[i, j] < 0.14) else "#0F172A",
                    fontweight="bold" if i == 0 else "normal")
    ax.set_title(title_str, fontsize=7.8, pad=6)


def build_supplementary_figures():
    nice_c = ["BMMC\nOmit16", "BMMC\nComp10", "BMMC\nEmerg4", "G155\n12d", "Wilk\nSeqWell",
              "MARS\n66d*", "Liu 5'\n46d*", "RA Nat\n36d*", "RA Omit\n36d*", "Vacc 5'\n54-ADT§"]

    m_f10 = pd.read_csv(V30 / "V30_Master_10Regime_FAR10.tsv", sep="\t").set_index("Method")
    cols_10 = [c for c in m_f10.columns if not c.startswith("Mean_")]
    fig = plt.figure(figsize=(W_FULL, 174.0 * MM_TO_IN))
    axA = fig.add_axes([0.195, 0.445, 0.705, 0.495]); caxA = fig.add_axes([0.912, 0.515, 0.015, 0.355])
    axB = fig.add_axes([0.225, 0.075, 0.265, 0.258]); axC = fig.add_axes([0.595, 0.075, 0.382, 0.258])
    grid_label(fig, "A", 0.008, 0.990); grid_label(fig, "B", 0.008, 0.394); grid_label(fig, "C", 0.528, 0.394)
    _draw_16x10_matrix(axA, fig, caxA, m_f10, cols_10, nice_c, "{:.1f}",
                       "Complete 16×10 Zero-NaN FAR@10% Matrix (%) [Color = within-column relative rank only]")

    cons_df = pd.read_csv(V17 / "V29_Theorem2_Conservation_5Designs.tsv", sep="\t")
    cons = [(str(r["Design_Label"]), float(r["Max_Conservation_Err"])) for _, r in cons_df.iterrows()]
    vl = [-np.log10(max(v, 1e-16)) for _, v in cons]; yb = np.arange(len(cons)); soft_grid(axB, "x")
    axB.barh(yb, vl, color="#0B4F6C", height=0.60, zorder=3)
    axB.axvline(-np.log10(1.243e-14), color="#B2182B", ls="--", lw=0.85, label="Max 1.24e-14")
    axB.set_yticks(yb); axB.set_yticklabels([k for k, _ in cons], fontsize=5.85)
    axB.set_xlabel("-log10(max conservation error)", fontsize=6.7); axB.set_xlim(0, 24.5)
    axB.set_title("Proposition 2 Conservation (≤ 1.24e-14)", fontsize=7.1, pad=14)
    for yi, (_, v), vll in zip(yb, cons, vl):
        axB.text(vll + 0.40, yi, f"{v:.2e}", va="center", fontsize=5.9, fontweight="bold", color="#0B4F6C")
    axB.legend(loc="lower center", bbox_to_anchor=(0.50, 1.01), frameon=False, fontsize=5.8)

    # Panel C: 20-Perm Global Null Calibration at BOTH min_group_prop = 0.0 & 0.005 (BMMC 8d & E-MTAB 96d OpenKit RNA)!
    ndf30 = pd.read_csv(V30 / "V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv", sep="\t")
    bm0 = ndf30[(ndf30["Cohort"] == "BMMC_8d_4v4_Perm") & (ndf30["min_group_prop"] == 0.0)]
    bm5 = ndf30[(ndf30["Cohort"] == "BMMC_8d_4v4_Perm") & (ndf30["min_group_prop"] == 0.005)]
    em0 = ndf30[(ndf30["Cohort"] == "EMTAB10026_96d_OpenKitRNA_SiteStratPerm") & (ndf30["min_group_prop"] == 0.0)]
    em5 = ndf30[(ndf30["Cohort"] == "EMTAB10026_96d_OpenKitRNA_SiteStratPerm") & (ndf30["min_group_prop"] == 0.005)]
    c_specs = [
        (bm0["pWithin_lt005"], "BMMC\nWithin\n(0.0)", "#0B4F6C"),
        (bm5["pWithin_lt005"], "BMMC\nWithin\n(.005)", "#2B8CBE"),
        (em0["pWithin_lt005"], "E-MTAB\nWithin\n(0.0)", "#0F766E"),
        (em5["pWithin_lt005"], "E-MTAB\nWithin\n(.005)", "#14B8A6"),
        (em5["pDomIUT_lt005"], "E-MTAB\nIUT\n(.005)", "#16A34A"),
        (em5["FDR_Dom_le005"], "BMMC &\nE-MTAB\nFDR≤.05", "#006D2C"),
    ]
    xc = np.arange(len(c_specs)); rng_j = np.random.default_rng(7); soft_grid(axC, "y")
    for xi, (ser, _, col) in enumerate(c_specs):
        arr = ser.to_numpy(dtype=float) * 100.0; mv, se = arr.mean(), arr.std(ddof=1) / np.sqrt(len(arr))
        axC.bar(xi, mv, width=0.58, color=col, alpha=0.86, zorder=3)
        axC.errorbar(xi, mv, yerr=se, fmt="none", ecolor="#0F172A", lw=0.9, capsize=2.2, zorder=5)
        axC.scatter(xi + rng_j.uniform(-0.14, 0.14, len(arr)), arr, s=6.5, color="#0F172A", alpha=0.35, edgecolors="none", zorder=4)
        axC.text(xi, max(mv + se + 1.0, 1.5), f"{mv:.2f}%", ha="center", va="bottom", fontsize=5.75, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.06", fc="white", ec="none", alpha=0.95), zorder=8)
    axC.axhline(5.0, color="#B2182B", ls="--", lw=0.9, label="Nominal α = 5%")
    axC.set_xticks(xc); axC.set_xticklabels([c[1] for c in c_specs], fontsize=5.75)
    axC.set_ylabel("Null call rate (%)", fontsize=6.9); axC.set_ylim(0, 22.5); axC.set_yticks([0, 5, 10, 15, 20])
    axC.set_title("20-Perm Global Null (0.0 vs 0.005)", fontsize=7.2, pad=6)
    axC.legend(loc="upper right", frameon=False, fontsize=6.1)
    save_fig_exact(fig, SFIG_DIR, "Figure_S1", make_tif=False)

    m_aur = pd.read_csv(V30 / "V30_Master_10Regime_AURC.tsv", sep="\t").set_index("Method")
    m_f20 = pd.read_csv(V30 / "V30_Master_10Regime_FAR20.tsv", sep="\t").set_index("Method")
    cols_aur = [c for c in m_aur.columns if not c.startswith("Mean_")]
    cols_f20 = [c for c in m_f20.columns if not c.startswith("Mean_")]
    fig = plt.figure(figsize=(W_FULL, 176.0 * MM_TO_IN))
    ax1 = fig.add_axes([0.195, 0.555, 0.705, 0.390]); cax1 = fig.add_axes([0.912, 0.605, 0.015, 0.290])
    ax2 = fig.add_axes([0.195, 0.068, 0.705, 0.390]); cax2 = fig.add_axes([0.912, 0.118, 0.015, 0.290])
    grid_label(fig, "A", 0.008, 0.990); grid_label(fig, "B", 0.008, 0.500)
    _draw_16x10_matrix(ax1, fig, cax1, m_aur, cols_aur, nice_c, "{:.3f}", "Complete 16×10 Zero-NaN AURC Matrix [Color = within-column relative rank only]")
    _draw_16x10_matrix(ax2, fig, cax2, m_f20, cols_f20, nice_c, "{:.1f}", "Complete 16×10 Zero-NaN FAR@20% Matrix (%) [Color = within-column relative rank only]")
    save_fig_exact(fig, SFIG_DIR, "Figure_S2", make_tif=False)

    jk_l = pd.read_csv(V30 / "V30_Liu46d_JK_SingleThread_Official.tsv", sep="\t")
    lm = jk_l[jk_l["GeneSet"] == "MarkerExcluded"].reset_index(drop=True)
    pd_p4 = pd.read_csv(V17 / "V20_TableP4E_GSE164378_PerDonor_Day0_vs_Day2.tsv", sep="\t")
    fig = plt.figure(figsize=(W_FULL, 108.0 * MM_TO_IN))
    ax1 = fig.add_axes([0.180, 0.150, 0.315, 0.730]); ax2 = fig.add_axes([0.595, 0.150, 0.382, 0.730])
    grid_label(fig, "A", 0.008, 0.985); grid_label(fig, "B", 0.520, 0.985)
    y1 = np.arange(len(lm)); soft_grid(ax1, "x"); ax1.axvline(0.0, color="#334155", ls="--", lw=0.9)
    for yi, r in lm.iterrows():
        pt, lo, hi = float(r["Full_Delta_AURC"]), float(r["CI95_AURC_Lo"]), float(r["CI95_AURC_Hi"])
        ax1.errorbar(pt, yi, xerr=[[max(pt - lo, 0)], [max(hi - pt, 0)]], fmt="o", color="#0B4F6C", ms=4.5, lw=1.3, capsize=2.4, zorder=5)
        pt_s = f"{pt:+.4f}".replace("-", "\u2212")
        ax1.text(hi + 0.004, yi, f"{pt_s} ({r['Win_Subsets_AURC']})", va="center", ha="left", fontsize=6.0, color="#0F172A")
    fixed_up = {"Scanpy_Ingest_3Way_EB", "SingleR_Official_3Way_EB"}
    ax1.set_yticks(y1); ax1.set_yticklabels([f"{SHORT.get(c, c)}†" if c in fixed_up else SHORT.get(c, c) for c in lm["Comparator"]], fontsize=6.4); ax1.invert_yaxis()
    ax1.set_xlim(-0.120, 0.175); ax1.set_xlabel("Paired ΔAURC (95% CI; < 0 favors OpenKit; †cell-wise)", fontsize=6.2); ax1.set_title("Liu 46d MarkerExcluded (23×2d JK)", fontsize=7.5, pad=6)

    lin_show = [("CD14_Mono", "CD14\nMono", "#D95F02"), ("CD4_T", "CD4 T", "#0B4F6C"), ("CD8_T", "CD8 T", "#2B8CBE"), ("NK", "NK", "#1B9E77"), ("B_Cell", "B Cell", "#C51B7D")]
    donors = sorted(pd_p4["donor"].unique().tolist()); soft_grid(ax2, "y")
    for li, (col_st, lbl, col) in enumerate(lin_show):
        x0, x2_ = li - 0.16, li + 0.16; v0s, v2s = [], []
        for dn in donors:
            sd = pd_p4[pd_p4["donor"] == dn].set_index("time")
            if 0 in sd.index and 2 in sd.index and col_st in sd.columns:
                a0, a2 = float(sd.loc[0, col_st]), float(sd.loc[2, col_st])
                v0s.append(a0); v2s.append(a2)
                ax2.plot([x0, x2_], [a0, a2], color=col, lw=0.85, alpha=0.55, zorder=3)
        ax2.scatter([x0] * len(v0s), v0s, s=18, facecolors="white", edgecolors=col, lw=0.9, zorder=4, label="Day 0 (n=8)" if li == 0 else None)
        ax2.scatter([x2_] * len(v2s), v2s, s=20, color=col, edgecolors="white", lw=0.45, zorder=5, label="Day 2 (n=8)" if li == 0 else None)
        ax2.plot([x0, x2_], [np.mean(v0s), np.mean(v2s)], color="#0F172A", lw=1.7, zorder=6, label="Cohort mean" if li == 0 else None)
    ax2.set_xticks(range(len(lin_show))); ax2.set_xticklabels([x[1] for x in lin_show], fontsize=6.5)
    ax2.set_ylabel("Per-donor Pure 54-ADT proportion (%)", fontsize=7.0); ax2.set_ylim(0, 52)
    ax2.set_title("GSE164378 Paired Day 0 → Day 2 (8 Donors)", fontsize=7.7, pad=6); ax2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3)
    save_fig_exact(fig, SFIG_DIR, "Figure_S3", make_tif=False)

    mars_cpu = pd.read_csv(V30 / "V30_MARSseq66d_SingleThread_Official.tsv", sep="\t")
    mars_16 = pd.read_csv(PROSP / "V16_TableP1A_MARSseq_Myeloma66d_FullComparison.tsv", sep="\t")
    ms_c = mars_cpu[(mars_cpu["Regime"] == "Omit_BLineage_MalignantPlasma_Stress") & (mars_cpu["GeneSet"] == "AllExpressed")]
    ms_g = mars_16[(mars_16["Regime"] == "Omit_BLineage_MalignantPlasma_Stress") & (mars_16["GeneSet"] == "AllExpressed") & (mars_16["Method"].str.startswith("scANVI_"))]
    ms = pd.concat([ms_c, ms_g], ignore_index=True).sort_values("AURC_AllExpressed")
    wilk_cpu = pd.read_csv(V30 / "V30_Wilk13d_SingleThread_Official.tsv", sep="\t")
    wilk_16 = pd.read_csv(DEV / "V16_TableA1_Wilk44721_v2_FullComparison.tsv", sep="\t")
    wf20_c = wilk_cpu[(wilk_cpu["AuthorTruth"] == "AuthorFine20") & (wilk_cpu["GeneSet"] == "AllExpressed")]
    wf20_g = wilk_16[(wilk_16["AuthorTruth"] == "AuthorFine20") & (wilk_16["GeneSet"] == "AllExpressed") & (wilk_16["Method"].str.startswith("scANVI_"))]
    wf20 = pd.concat([wf20_c, wf20_g], ignore_index=True).sort_values("FAR_cov10")
    fig = plt.figure(figsize=(W_FULL, 122.0 * MM_TO_IN))
    ax1 = fig.add_axes([0.190, 0.110, 0.295, 0.785]); ax2 = fig.add_axes([0.670, 0.110, 0.305, 0.785])
    grid_label(fig, "A", 0.008, 0.985); grid_label(fig, "B", 0.505, 0.985)
    ym = np.arange(len(ms)); soft_grid(ax1, "x")
    ax1.barh(ym, ms["AURC_AllExpressed"], height=0.66, color=[PAL.get(m, "#64748B") for m in ms["Method"]], zorder=3)
    for yi, (_, r) in enumerate(ms.iterrows()):
        ax1.text(r["AURC_AllExpressed"] + 0.002, yi, f"{r['AURC_AllExpressed']:.4f}", va="center", fontsize=6.2, fontweight="bold" if r["Method"] == "OpenKit_v2_EB" else "normal")
    ax1.set_yticks(ym); ax1.set_yticklabels([SHORT.get(m, m) for m in ms["Method"]], fontsize=6.5); ax1.invert_yaxis()
    ax1.set_xlim(0, 0.122); ax1.set_xlabel("AURC (lower is better)", fontsize=7.0); ax1.set_title("MARS-seq 66d B-Omit (13 Methods; AURC)", fontsize=7.3, pad=6)
    yw = np.arange(len(wf20)); soft_grid(ax2, "x")
    ax2.barh(yw, wf20["FAR_cov10"] * 100, height=0.66, color=[PAL.get(m, "#64748B") for m in wf20["Method"]], zorder=3)
    for yi, (_, r) in enumerate(wf20.iterrows()):
        ax2.text(r["FAR_cov10"] * 100 + 1.0, yi, f"{r['FAR_cov10']*100:.1f}%", va="center", fontsize=6.2, fontweight="bold" if r["Method"] == "OpenKit_v2_EB" else "normal")
    ax2.set_yticks(yw); ax2.set_yticklabels([SHORT.get(m, m) for m in wf20["Method"]], fontsize=6.5); ax2.invert_yaxis()
    ax2.set_xlim(0, 86); ax2.set_xlabel("FAR@10% (%, lower is better)", fontsize=7.0); ax2.set_title("Wilk AuthorFine20 (13 Methods; FAR@10%)", fontsize=7.3, pad=6)
    save_fig_exact(fig, SFIG_DIR, "Figure_S4", make_tif=False)
    build_figure_s5_s6()


def build_figure_s5_s6():
    # ---- FIGURE S5 (UPGRADED v30!): Official SingleR/CellTypist + Post-Hoc min_group_prop=0.005 Diamonds ----
    em_ood = pd.read_csv(V17 / "V24_EMTAB10026_OOD_Enrichment_Pure192ADT.tsv", sep="\t").sort_values("v2_Union_OOD_pct", ascending=False)
    em_full = pd.read_csv(V17 / "V24_EMTAB10026_192ADT_FullComparison.tsv", sep="\t")
    em_can = em_full[(em_full["TruthDef"] == "Pure192ADT_CanonicalGate_12State") & (em_full["GeneSet"] == "AllExpressed")].set_index("Method")
    em_xs = em_full[(em_full["TruthDef"] == "Pure192ADT_CrossSite_12State") & (em_full["GeneSet"] == "AllExpressed")].set_index("Method")
    em_jk = pd.read_csv(V17 / "V24_EMTAB10026_192ADT_21BlockJK_Summary.tsv", sep="\t")
    em_jk_can = em_jk[(em_jk["TruthDef"] == "Pure192ADT_CanonicalGate_12State") & (em_jk["GeneSet"] == "AllExpressed")].set_index("Comparator")
    em_jk_xs = em_jk[(em_jk["TruthDef"] == "Pure192ADT_CrossSite_12State") & (em_jk["GeneSet"] == "AllExpressed")].set_index("Comparator")

    fig = plt.figure(figsize=(W_FULL, 158.0 * MM_TO_IN))
    axA = fig.add_axes([0.145, 0.568, 0.310, 0.370])
    axB = fig.add_axes([0.565, 0.568, 0.415, 0.370])
    axC = fig.add_axes([0.185, 0.080, 0.305, 0.365])
    axD = fig.add_axes([0.585, 0.080, 0.395, 0.365])
    grid_label(fig, "A", 0.008, 0.992); grid_label(fig, "B", 0.495, 0.992)
    grid_label(fig, "C", 0.008, 0.502); grid_label(fig, "D", 0.505, 0.502)

    # Panel A: Pure 192-ADT OOD Enrichment
    ya = np.arange(len(em_ood)); soft_grid(axA, "x")
    cols_a = ["#D95F02" if (not bool(r["Modeled_in_Hao8"])) else "#74ADD1" for _, r in em_ood.iterrows()]
    axA.barh(ya, em_ood["v2_Union_OOD_pct"], height=0.68, color=cols_a, zorder=3)
    axA.barh(ya, em_ood["v2_Dist_OOD_pct"], height=0.34, color="#0B4F6C", zorder=4)
    for yi, (_, r) in enumerate(em_ood.iterrows()):
        axA.text(r["v2_Union_OOD_pct"] + 0.8, yi, f"{r['v2_Union_OOD_pct']:.1f}%", va="center", fontsize=6.0,
                 fontweight="bold" if (not bool(r["Modeled_in_Hao8"])) else "normal")
    axA.set_yticks(ya)
    axA.set_yticklabels([f"{r['Pure192ADT_State']}*" if (not bool(r["Modeled_in_Hao8"])) else r["Pure192ADT_State"] for _, r in em_ood.iterrows()], fontsize=6.1)
    axA.invert_yaxis(); axA.set_xlim(0, 54)
    axA.set_xlabel("OpenKit OOD rate (%)", fontsize=6.9)
    axA.set_title("192-ADT OOD Enrichment (Top-3 Unmodeled*)", fontsize=7.2, pad=6)
    axA.legend(handles=[
        patches.Patch(color="#D95F02", label="Unmodeled* (Union)"),
        patches.Patch(color="#74ADD1", label="Modeled (Union)"),
        patches.Patch(color="#0B4F6C", label="Sph. dist gate"),
    ], loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=5.6)

    # Panel B: External comparators (incl. unified 3k official SingleR/CellTypist) + OpenKit open/closed + post-hoc min_group_prop=0.005 diamonds!
    em_off = pd.read_csv(V30 / "V31_EMTAB10026_Unified3000_Official_SingleR_CellTypist.tsv", sep="\t")
    em_off_can = em_off[em_off["Truth"] == "Pure192ADT_CanonicalGate"].set_index("Method")
    em_off_xs = em_off[em_off["Truth"] == "Pure192ADT_CrossSite"].set_index("Method")
    s57_b = pd.read_csv(V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv", sep="\t")
    s57_nat_can = s57_b[(s57_b["Scenario"] == "Natural_96d_CanGate") & (s57_b["GeneSet"] == "AllExpressed") & (s57_b["min_group_prop"] == 0.005)].set_index("RNA_Architecture")
    ord_b5 = [
        ("scAdam_1Bin_3Way_EB", "scAdam 1-Bin†", "v24", None, None),
        ("Harmony_Transfer_3Way_EB", "Harmony 3-Way", "v24", None, None),
        ("OpenKit_v2_Closed_EB", "OpenKit (closed)", "v24", "s57", "OpenKit_Closed"),
        ("scANVI_3Way_Closed_EB", "scANVI Closed†", "v24", None, None),
        ("Official_SingleR_minProp0", "SingleR 0.5", "v30", "v30", "Official_SingleR_minProp0005"),
        ("scAdam_OpenOOD_3Way_EB", "scAdam OpenOOD†", "v24", None, None),
        ("scANVI_3Way_OpenOOD_EB", "scANVI OpenOOD†", "v24", None, None),
        ("OpenKit_v2_EB", "OpenKit (open)", "v24", "s57", "OpenKit_Open"),
        ("Official_CellTypist_MV_minProp0", "CellTypist 1.7", "v30", "v30", "Official_CellTypist_MV_minProp0005"),
        ("scPoli_3Way_OpenOOD_EB", "scPoli OpenOOD†", "v24", None, None),
        ("Pseudobulk_EB_DE", "Whole-cohort PB", "v24", None, None),
    ]
    yb5 = np.arange(len(ord_b5)); soft_grid(axB, "x")
    v_can_f10, v_xs_f10 = [], []
    for m, _, src, _, _ in ord_b5:
        if src == "v24":
            v_can_f10.append(float(em_can.loc[m, "FAR_cov10"]) * 100.0)
            v_xs_f10.append(float(em_xs.loc[m, "FAR_cov10"]) * 100.0)
        else:
            v_can_f10.append(float(em_off_can.loc[m, "FAR_cov10"]) * 100.0)
            v_xs_f10.append(float(em_off_xs.loc[m, "FAR_cov10"]) * 100.0)
    axB.barh(yb5 - 0.18, v_can_f10, height=0.33, color="#0B4F6C", label="CanGate (0.0)", zorder=3)
    axB.barh(yb5 + 0.18, v_xs_f10, height=0.33, color="#74ADD1", edgecolor="#0B4F6C", lw=0.45, label="CrossSite (0.0)", zorder=3)
    first_dia = True
    for yi, (m, _, _, dsrc, dkey) in enumerate(ord_b5):
        vc, vx = v_can_f10[yi], v_xs_f10[yi]
        if dsrc == "s57":
            vc5 = float(s57_nat_can.loc[dkey, "FAR10"]) * 100.0
            axB.scatter([vc5], [yi - 0.18], s=32, marker="D", color="#F59E0B", edgecolors="#0F172A", lw=0.75, zorder=7,
                        label="Post-hoc 0.005" if first_dia else None)
            first_dia = False
        elif dsrc == "v30":
            vc5 = float(em_off_can.loc[dkey, "FAR_cov10"]) * 100.0
            axB.scatter([vc5], [yi - 0.18], s=32, marker="D", color="#F59E0B", edgecolors="#0F172A", lw=0.75, zorder=7,
                        label="Post-hoc 0.005" if first_dia else None)
            first_dia = False
        axB.text(max(vc, vx) + 0.8, yi, f"{vc:.1f} / {vx:.1f}%", va="center", ha="left",
                 fontsize=5.75, fontweight="bold" if "OpenKit" in m else "normal",
                 color="#0B4F6C" if "OpenKit" in m else "#1E293B")
    axB.set_yticks(yb5); axB.set_yticklabels([x[1] for x in ord_b5], fontsize=5.8); axB.invert_yaxis()
    axB.set_xlim(0, 65.0); axB.set_xticks([0, 10, 20, 30, 40, 50])
    axB.set_xlabel("FAR@10% (%; diamonds = post-hoc min_group_prop=0.005)", fontsize=5.9)
    axB.set_title("Both 192-ADT Truths (>92% Ref Coverage)", fontsize=7.0, pad=18)
    axB.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=5.55, handletextpad=0.18, columnspacing=0.35)

    # Panel C: 21-Block Stratified Paired Jackknife (Delta FAR@10%, BOTH truths, ±2pp equivalence band!)
    ord_c = [
        ("scPoli_3Way_OpenOOD_EB", "vs scPoli Open†"),
        ("scANVI_3Way_OpenOOD_EB", "vs scANVI Open†"),
        ("scAdam_OpenOOD_3Way_EB", "vs scAdam Open†"),
        ("scANVI_3Way_Closed_EB", "vs scANVI Closed†"),
        ("OpenKit_v2_Closed_EB", "vs OpenKit (closed)"),
        ("Harmony_Transfer_3Way_EB", "vs Harmony 3-Way"),
        ("OpenKit_v2_1Bin_EB", "vs OpenKit (1-bin)"),
        ("scAdam_1Bin_3Way_EB", "vs scAdam 1-Bin†"),
        ("Pseudobulk_EB_DE", "vs Whole-cohort PB"),
    ]
    yc = np.arange(len(ord_c)); soft_grid(axC, "x")
    axC.axvspan(-2.0, 2.0, color="#E2E8F0", alpha=0.65, zorder=1, label="±2 pp equivalence band")
    axC.axvline(0.0, color="#334155", ls="--", lw=0.9, zorder=2)
    for yi, (ck, clb) in enumerate(ord_c):
        rc = em_jk_can.loc[ck]; rx = em_jk_xs.loc[ck]
        ptc, loc, hic = float(rc["Delta_FAR10_pp"]), float(rc["CI95_FAR10_Lo_pp"]), float(rc["CI95_FAR10_Hi_pp"])
        ptx, lox, hix = float(rx["Delta_FAR10_pp"]), float(rx["CI95_FAR10_Lo_pp"]), float(rx["CI95_FAR10_Hi_pp"])
        axC.errorbar(ptc, yi - 0.16, xerr=[[max(ptc - loc, 0)], [max(hic - ptc, 0)]], fmt="o", color="#0B4F6C", ms=3.3, lw=1.05, capsize=1.6, zorder=5, label="CanonicalGate" if yi == 0 else None)
        axC.errorbar(ptx, yi + 0.16, xerr=[[max(ptx - lox, 0)], [max(hix - ptx, 0)]], fmt="s", color="#D95F02", ms=3.0, lw=1.05, capsize=1.6, zorder=5, label="CrossSite" if yi == 0 else None)
    axC.set_yticks(yc); axC.set_yticklabels([x[1] for x in ord_c], fontsize=5.8); axC.invert_yaxis()
    axC.set_xlim(-12.5, 31.0); axC.set_xlabel("Paired ΔFAR@10% (pp; <0 favors OpenKit; †GPU fixed)", fontsize=5.95)
    axC.set_title("21-Block JK: All CIs Cross ±2 pp", fontsize=7.0, pad=18)
    axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=5.65, handletextpad=0.18, columnspacing=0.35)

    # Panel D: Wall-Clock Compute (log10 s) vs Nominal FDR<=0.05 Empirical FAR (CPU vs GPU explicitly encoded!)
    lbl_map = {
        "OpenKit_v2_EB": ("OpenKit (open)", "#0B4F6C", "*", 95, "CPU"),
        "OpenKit_v2_1Bin_EB": ("OpenKit (1-bin)", "#B45309", "^", 44, "CPU"),
        "OpenKit_v2_Closed_EB": ("OpenKit (closed)", "#475569", "s", 38, "CPU"),
        "scANVI_3Way_OpenOOD_EB": ("scANVI Open†", "#0F766E", "o", 46, "GPU"),
        "scANVI_3Way_Closed_EB": ("scANVI Closed†", "#16A34A", "s", 40, "GPU"),
        "scPoli_3Way_OpenOOD_EB": ("scPoli Open†", "#7570B3", "o", 46, "GPU"),
        "scAdam_1Bin_3Way_EB": ("scAdam 1-Bin†", "#DB2777", "^", 48, "GPU"),
        "scAdam_OpenOOD_3Way_EB": ("scAdam Open†", "#4C1D95", "o", 46, "GPU"),
        "Harmony_Transfer_3Way_EB": ("Harmony 3-Way", "#EA580C", "s", 42, "CPU"),
        "Pseudobulk_EB_DE": ("Whole-cohort PB", "#B2182B", "X", 65, "CPU"),
    }
    frame_panel(axD); soft_grid(axD, "both")
    rt_meths = [
        "OpenKit_v2_EB", "OpenKit_v2_1Bin_EB", "OpenKit_v2_Closed_EB",
        "Harmony_Transfer_3Way_EB", "scAdam_1Bin_3Way_EB", "scAdam_OpenOOD_3Way_EB",
        "scANVI_3Way_OpenOOD_EB", "scANVI_3Way_Closed_EB", "scPoli_3Way_OpenOOD_EB", "Pseudobulk_EB_DE",
    ]
    off_d = {
        "OpenKit_v2_EB": (2.8, 52.3),
        "OpenKit_v2_1Bin_EB": (2.3, 49.0),
        "OpenKit_v2_Closed_EB": (2.3, 44.0),
        "Harmony_Transfer_3Way_EB": (7.5, 42.9),
        "scAdam_1Bin_3Way_EB": (50, 44.2),
        "scAdam_OpenOOD_3Way_EB": (46, 53.3),
        "scANVI_3Way_OpenOOD_EB": (210, 51.0),
        "scANVI_3Way_Closed_EB": (280, 46.2),
        "scPoli_3Way_OpenOOD_EB": (220, 55.2),
        "Pseudobulk_EB_DE": (5.5, 57.3),
    }
    for m in rt_meths:
        lb, col, mk, sz, hw = lbl_map[m]
        sec = float(em_can.loc[m, "Fit_Sec"]) + float(em_can.loc[m, "Query_Sec"])
        yv = float(em_can.loc[m, "FAR_FDR05"]) * 100.0
        ec = "#0F172A" if hw == "GPU" or m in ("OpenKit_v2_EB", "Pseudobulk_EB_DE") else "white"
        lw_m = 1.0 if hw == "GPU" else 0.55
        axD.scatter(sec, yv, s=sz, marker=mk, color=col, edgecolors=ec, lw=lw_m, zorder=6 if m == "OpenKit_v2_EB" else 4)
        tx, ty = off_d[m]
        sec_str = f"{sec:.1f}s" if sec < 100 else f"{sec:.0f}s"
        axD.annotate(f"{lb} ({sec_str})", xy=(sec, yv), xytext=(tx, ty), fontsize=5.65,
                     fontweight="bold" if m == "OpenKit_v2_EB" else "normal", color=col,
                     arrowprops=dict(arrowstyle="-", lw=0.48, color="#94A3B8"))
    axD.set_xscale("log"); axD.set_xlim(2.0, 2800); axD.set_ylim(42.0, 59.8)
    axD.set_xlabel("Total wall time on 214,362 cells (s, log; †RTX 5090 GPU)", fontsize=6.15)
    axD.set_ylabel("CanGate nominal FDR≤0.05 FAR (%)", fontsize=6.1)
    axD.set_title("Runtime Efficiency (CPU vs †GPU)", fontsize=7.0, pad=6)
    save_fig_exact(fig, SFIG_DIR, "Figure_S5", make_tif=False)

    # ---- FIGURE S6: CLEAN ≥5.2pt TYPOGRAPHY, ZERO VERSION LEAKS, EXACT TRUE-ABSENT SCOPE ----
    v26_main_p = V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv"
    if v26_main_p.exists():
        d26 = pd.read_csv(v26_main_p, sep="\t")
        d26a = d26[d26["GeneSet"] == "AllExpressed"].copy().set_index(["Scenario", "Method"])
        jk26 = pd.read_csv(V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv", sep="\t").set_index(["Scenario", "Comparator"])
        bm26 = pd.read_csv(V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv", sep="\t")
        bm_m = bm26.groupby(["Label_Source", "Method"])[
            ["Unident_FC_Cov20", "FAR10", "PureWithin_Rec20", "PureWithin_WTop20", "PureWithin_FDR05"]
        ].mean()

        fig = plt.figure(figsize=(W_FULL, 168.0 * MM_TO_IN))
        axA = fig.add_axes([0.232, 0.576, 0.275, 0.340])
        axB = fig.add_axes([0.618, 0.576, 0.362, 0.340])
        axC = fig.add_axes([0.232, 0.080, 0.275, 0.340])
        axD = fig.add_axes([0.618, 0.080, 0.362, 0.340])
        grid_label(fig, "A", 0.008, 0.994); grid_label(fig, "B", 0.548, 0.994)
        grid_label(fig, "C", 0.008, 0.498); grid_label(fig, "D", 0.548, 0.498)

        sc_ord = [
            ("EMTAB_Pure192ADT_CD169hi", "Nat: CD169hi (0 unid)"),
            ("EMTAB_Clinical_FullClustering", "Nat: Clinical 51-St (0)"),
            ("Wilk_Natural_ActivatedGranulocyte", "Nat: Wilk Act.Gran (0)"),
            ("Ctrl_Asym_Platelet_CD41_0Hlt", "Ctrl: Platelet (0 unid)"),
            ("Ctrl_Asym_Plasmablast_0Hlt", "Ctrl: Plasmablast (N=5)"),
            ("Ctrl_Asym_RBC_CD235ab_0Hlt", "Ctrl: RBC (N=2)"),
            ("Ctrl_Asym_CD14_Mono_0Hlt", "Ctrl: CD14 Mono (N=716)"),
            ("BMMC_RNA_EndToEnd", "BMMC CaseOnly RNA"),
            ("BMMC_134ADT", "BMMC CaseOnly 134-ADT"),
        ]
        ys = np.arange(len(sc_ord))

        def _get(sc_key, meth, col):
            if sc_key == "BMMC_RNA_EndToEnd":
                return float(bm_m.loc[("OpenKit_RNA_EndToEnd", meth), col])
            if sc_key == "BMMC_134ADT":
                return float(bm_m.loc[("Exact_134ADT_Labels", meth), col])
            v = d26a.loc[(sc_key, meth), col]
            return float(v) if pd.notna(v) else np.nan

        soft_grid(axA, "x")
        m_specs = [
            ("2W_Forced", "2W Forced", "#B2182B", "o", 25, -0.18),
            ("2W_DropReNorm", "2W Drop-ReNorm", "#D95F02", "^", 27, -0.06),
            ("2W_Shared2IUT", "2W Shared-2IUT", "#1B9E77", "s", 21, +0.06),
            ("OpenKit_3Way", "OpenKit 3-Way", "#0B4F6C", "D", 31, +0.18),
        ]
        for yi, (sk, _) in enumerate(sc_ord):
            vals = [_get(sk, mk, "PureWithin_WTop20") * 100.0 for mk, *_ in m_specs]
            axA.plot([min(vals), max(vals)], [yi, yi], color="#CBD5E1", lw=1.2, zorder=1)
        for mk, mlb, mcol, mmk, msz, dy in m_specs:
            vs = [_get(sk, mk, "PureWithin_WTop20") * 100.0 for sk, _ in sc_ord]
            axA.scatter(vs, ys + dy * 0.45, color=mcol, marker=mmk, s=msz, edgecolors="white", lw=0.35, label=mlb, zorder=5 if mk == "OpenKit_3Way" else 4)
        for yi, (sk, _) in enumerate(sc_ord):
            v3 = _get(sk, "OpenKit_3Way", "PureWithin_WTop20") * 100.0
            vd = _get(sk, "2W_DropReNorm", "PureWithin_WTop20") * 100.0
            dpp = v3 - vd
            axA.text(min(v3 + 3.2, 104.5), yi, (f"{dpp:+.1f}".replace("-", "\u2212")) if abs(dpp) >= 0.05 else "0.0",
                     va="center", ha="left", fontsize=5.75, fontweight="bold",
                     color="#0B4F6C" if dpp >= 0 else "#B2182B")
        axA.set_yticks(ys); axA.set_yticklabels([l for _, l in sc_ord], fontsize=5.8); axA.invert_yaxis()
        axA.axhline(2.5, color="#94A3B8", ls=":", lw=0.8)
        axA.axhline(6.5, color="#94A3B8", ls=":", lw=0.8)
        axA.set_xlim(44, 120); axA.set_xticks([50, 65, 80, 100])
        axA.set_xlabel("Pure Within-State Recall @20% (WTop20, %; Δ vs Drop)", fontsize=5.95)
        axA.set_title("Pure Within-State Recall @20%", fontsize=7.0, pad=22)
        axA.legend(loc="lower center", bbox_to_anchor=(0.46, 1.01), ncol=2, frameon=False, fontsize=5.7, handletextpad=0.2, columnspacing=0.45)

        soft_grid(axB, "x")
        bar_m = [
            ("2W_Forced", "#E69F9F", "#B2182B", -0.27, "2W Forced"),
            ("2W_DropReNorm", "#FDBA74", "#C2410C", -0.09, "2W Drop-ReNorm"),
            ("2W_Shared2IUT", "#6EE7B7", "#0F766E", +0.09, "2W Shared-2IUT"),
            ("OpenKit_3Way", "#0B4F6C", "#0B4F6C", +0.27, "OpenKit 3-Way"),
        ]
        for yi, (sk, _) in enumerate(sc_ord):
            if sk in ("EMTAB_Pure192ADT_CD169hi", "EMTAB_Clinical_FullClustering", "Wilk_Natural_ActivatedGranulocyte", "Ctrl_Asym_Platelet_CD41_0Hlt"):
                axB.text(1.0, yi, "N/E — N_Unident = 0 (not estimable)",
                         va="center", ha="left", fontsize=5.7, style="italic", color="#64748B",
                         bbox=dict(boxstyle="round,pad=0.14", fc="#F8FAFC", ec="#CBD5E1", lw=0.45))
                continue
            vals_b = []
            for mk, fcol, ecol, dy, mlb in bar_m:
                v = _get(sk, mk, "Unident_FC_Cov20") * 100.0
                vals_b.append(v)
                axB.barh(yi + dy, v, height=0.17, color=fcol, edgecolor=ecol, lw=0.4,
                         label=mlb if yi == 6 else None, zorder=4 if mk == "OpenKit_3Way" else 3)
            if sk == "Ctrl_Asym_Plasmablast_0Hlt":
                axB.text(1.0, yi, "0.0% all 4 methods (N_Unid = 5)", va="center", ha="left", fontsize=5.7, color="#334155")
            elif sk == "Ctrl_Asym_RBC_CD235ab_0Hlt":
                axB.text(1.0, yi, f"0.0% (Shared: {vals_b[2]:.2f}%; N_Unid = 2)", va="center", ha="left", fontsize=5.7, color="#334155")
            else:
                axB.text(max(vals_b) + 0.9, yi, f"{vals_b[0]:.1f}/{vals_b[1]:.1f}/{vals_b[2]:.1f}% → {vals_b[3]:.1f}%",
                         va="center", ha="left", fontsize=5.75, fontweight="bold", color="#0B4F6C")
        axB.set_yticks(ys); axB.set_yticklabels(["" for _ in sc_ord]); axB.invert_yaxis()
        axB.axhline(2.5, color="#94A3B8", ls=":", lw=0.8)
        axB.axhline(6.5, color="#94A3B8", ls=":", lw=0.8)
        axB.set_xlim(0, 41.5); axB.set_xticks([0, 5, 10, 15, 20, 25])
        axB.set_xlabel("Unidentifiable false calls in top-20% (% of calls; lower better)", fontsize=6.0)
        axB.set_title("Endpoint 1: Unidentifiable Calls & Explicit N/E", fontsize=6.9, pad=22)
        axB.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=5.7, handletextpad=0.22, columnspacing=0.45)

        cd_ord = [
            ("EMTAB_Pure192ADT_CD169hi", "Nat: CD169hi"),
            ("EMTAB_Clinical_FullClustering", "Nat: Clinical 51-St"),
            ("Wilk_Natural_ActivatedGranulocyte", "Nat: Wilk Act.Gran"),
            ("Ctrl_Asym_Platelet_CD41_0Hlt", "Ctrl: Platelet"),
            ("Ctrl_Asym_Plasmablast_0Hlt", "Ctrl: Plasmablast"),
            ("Ctrl_Asym_RBC_CD235ab_0Hlt", "Ctrl: RBC"),
            ("Ctrl_Asym_CD14_Mono_0Hlt", "Ctrl: CD14 Mono"),
        ]
        ycd = np.arange(len(cd_ord)); soft_grid(axC, "x")
        v_2f_05 = [float(d26a.loc[(k, "2W_Forced"), "PureWithin_FDR05"]) * 100.0 for k, _ in cd_ord]
        v_2d_05 = [float(d26a.loc[(k, "2W_DropReNorm"), "PureWithin_FDR05"]) * 100.0 for k, _ in cd_ord]
        v_2s_05 = [float(d26a.loc[(k, "2W_Shared2IUT"), "PureWithin_FDR05"]) * 100.0 for k, _ in cd_ord]
        v_3w_05 = [float(d26a.loc[(k, "OpenKit_3Way"), "PureWithin_FDR05"]) * 100.0 for k, _ in cd_ord]
        axC.barh(ycd - 0.27, v_2f_05, height=0.17, color="#E69F9F", edgecolor="#B2182B", lw=0.40, label="2W Forced", zorder=3)
        axC.barh(ycd - 0.09, v_2d_05, height=0.17, color="#FDBA74", edgecolor="#C2410C", lw=0.40, label="2W Drop-ReNorm", zorder=3)
        axC.barh(ycd + 0.09, v_2s_05, height=0.17, color="#6EE7B7", edgecolor="#0F766E", lw=0.40, label="2W Shared-2IUT", zorder=3)
        axC.barh(ycd + 0.27, v_3w_05, height=0.17, color="#0B4F6C", label="OpenKit 3-Way", zorder=4)
        for yi, (k, _) in enumerate(cd_ord):
            a, b, s_, c_ = v_2f_05[yi], v_2d_05[yi], v_2s_05[yi], v_3w_05[yi]
            if k == "Wilk_Natural_ActivatedGranulocyte":
                txt = "0% all (n=13d)"
                col_t = "#64748B"
            elif k == "Ctrl_Asym_CD14_Mono_0Hlt":
                txt = f"{a:.0f}/{b:.0f}/{s_:.1f}→0%\n(Drop:190 FP)"
                col_t = "#991B1B"
            elif k == "Ctrl_Asym_RBC_CD235ab_0Hlt":
                txt = f"{a:.0f}/{b:.0f}/{s_:.0f}→{c_:.1f}%\n(Drop:1/2 FP)"
                col_t = "#991B1B"
            else:
                txt = f"{a:.0f}/{b:.0f}/{s_:.0f}→{c_:.1f}%"
                col_t = "#334155" if c_ >= a else "#991B1B"
            axC.text(max(a, b, s_, c_) + 1.8, yi, txt, va="center", ha="left", fontsize=5.65, fontweight="bold", color=col_t)
        axC.set_yticks(ycd); axC.set_yticklabels([l for _, l in cd_ord], fontsize=5.8); axC.invert_yaxis()
        axC.axhline(2.5, color="#94A3B8", ls=":", lw=0.8)
        axC.set_xlim(0, 174); axC.set_xticks([0, 25, 50, 75, 100])
        axC.set_xlabel("Pure Within Recall at nominal BH FDR ≤ 0.05 (%)", fontsize=5.95)
        axC.set_title("Nominal FDR ≤ 0.05 Trade-Off", fontsize=6.9, pad=22)
        axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=5.65, handletextpad=0.2, columnspacing=0.45)

        soft_grid(axD, "x"); axD.axvline(0.0, color="#334155", ls="--", lw=0.9)
        for yi, (k, _) in enumerate(cd_ord):
            r_dr = jk26.loc[(k, "2W_DropReNorm")]
            r_sh = jk26.loc[(k, "2W_Shared2IUT")]
            pt1, lo1, hi1 = float(r_dr["Delta_WTop20_pp"]), float(r_dr["CI95_WTop20_Lo"]), float(r_dr["CI95_WTop20_Hi"])
            pt2, lo2, hi2 = float(r_sh["Delta_WTop20_pp"]), float(r_sh["CI95_WTop20_Lo"]), float(r_sh["CI95_WTop20_Hi"])
            axD.errorbar(pt1, yi - 0.16, xerr=[[max(pt1 - lo1, 0)], [max(hi1 - pt1, 0)]], fmt="D", color="#0B4F6C", ms=3.4, lw=1.10, capsize=1.6, zorder=5,
                         label="vs 2W Drop-ReNorm (ΔWTop20)" if yi == 0 else None)
            axD.errorbar(pt2, yi + 0.16, xerr=[[max(pt2 - lo2, 0)], [max(hi2 - pt2, 0)]], fmt="s", color="#1B9E77", ms=3.1, lw=1.10, capsize=1.6, zorder=6,
                         label="vs 2W Shared-2IUT (ΔWTop20)" if yi == 0 else None)
            sig1 = "*" if lo1 > 0 else ""
            s1 = f"{pt1:+.1f}".replace("-", "\u2212")
            s2 = f"{pt2:+.1f}".replace("-", "\u2212")
            axD.text(max(hi1, hi2) + 1.8, yi, f"{s1}{sig1} / {s2}", va="center", ha="left", fontsize=5.65, color="#0F172A")
        axD.set_yticks(ycd); axD.set_yticklabels(["" for _ in cd_ord]); axD.invert_yaxis()
        axD.axhline(2.5, color="#94A3B8", ls=":", lw=0.8)
        axD.set_xlim(-18, 212); axD.set_xticks([0, 25, 50, 75, 100])
        axD.set_xlabel("3-Way minus Abstaining 2-Way (ΔWTop20 pp; *CI > 0)", fontsize=5.95)
        axD.set_title("Symmetric JK: Both Abstaining Baselines", fontsize=6.9, pad=22)
        axD.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=1, frameon=False, fontsize=5.65, handletextpad=0.22)
        axD.text(0.980, 0.960,
                 "CD14 Mono vs Shared-2IUT:\n"
                 "• ΔUnident FC@20% = −14.3 pp*\n"
                 "• Indep. OLS: +9.7* / −4.5 pp\n"
                 "True-absent RNA (S57, 0.005):\n"
                 "→ 0% unident (6/6 RNA)",
                 transform=axD.transAxes, ha="right", va="top", fontsize=5.55, color="#1E293B",
                 bbox=dict(boxstyle="round,pad=0.15", fc="#F0FDF4", ec="#0F766E", lw=0.55))

        save_fig_exact(fig, SFIG_DIR, "Figure_S6", make_tif=False)


def audit_generated_pdfs():
    import pymupdf
    print("\n=== AUTOMATED PDF GEOMETRY, FONT & <=173mm HEIGHT AUDIT ===", flush=True)
    for d in (FIG_DIR, SFIG_DIR):
        for p in sorted(d.glob("*.pdf")):
            doc = pymupdf.open(str(p)); pg = doc[0]
            w_mm, h_mm = pg.rect.width * 25.4 / 72.0, pg.rect.height * 25.4 / 72.0
            fonts = sorted({f[3] for f in pg.get_fonts() if len(f) > 3})
            bad_dejavu = [f for f in fonts if "dejavu" in f.lower() or "lastresort" in f.lower()]
            doc.close()
            assert abs(w_mm - 170.0) < 0.25, f"{p.name}: width {w_mm:.2f} != 170.0 mm"
            assert not bad_dejavu, f"{p.name}: Prohibited fallback font detected: {bad_dejavu}"
            if d == FIG_DIR:
                assert h_mm <= 173.0, f"{p.name}: height {h_mm:.1f} > 173 mm budget!"
            print(f"  [AUDIT OK] {d.name}/{p.name:20s} | {w_mm:5.1f} x {h_mm:5.1f} mm | 0 DejaVu", flush=True)


if __name__ == "__main__":
    print("Generating OpenKit v26 (*Genome Biology* Pure-Vector Final Edition) Figures...")
    build_figure_1(no_ai=True)
    build_figure_2(); build_figure_3(); build_figure_4(); build_figure_5()
    build_figure_6(no_ai=True)
    build_figure_7()
    build_supplementary_figures()
    audit_generated_pdfs()
    print("[ALL v26 PURE-VECTOR <=225mm BUDGET FIGURES COMPLETE]")
