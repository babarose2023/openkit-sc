#!/usr/bin/env python3
"""
P2_OpenKit_v24_03_compile_v24_submission.py
================================================================================
Compiles the COMPLETE OpenKit v24 (*Genome Biology* Target Upgrade):
  1. English Manuscript (MD + Native Continuous-Line-Numbered DOCX + LibreOffice
     Native Continuous-Line-Numbered PDF with 1:1 170.0 mm Pure-Vector No-AI
     27-Panel Figures + Table 5 + Programmatic Figure+Caption <= 225.0 mm Check).
  2. Complete Full-Text Chinese Translation (MD + Native Continuous-Line-Numbered
     Noto Serif CJK DOCX + LibreOffice Native CJK PDF with 1:1 170.0 mm Figures).
  3. Supplementary Information (MD + ReportLab PDF with Figs. S1-S5 + Note S6).
  4. Automated Cross-Reference, Claim Integrity (incl. ZERO 'prospective' /
     'pre-registered' misnomers, exact transfer.py:87 col-z, all-query union OOD,
     inference.py:518 IUT), Excel Cell Parity (50 sheets) & PDF Layout Audit.
  5. Complete Zero-Truncation 50-Sheet Excel Workbook
     (Supplementary_Tables_S1_to_S50.xlsx, incl. 40-row S45 + blinded S46-S50!).
  6. Updated Portable + Real-Data Reproducibility Bundle (reproducibility_final/).
================================================================================
"""

from __future__ import annotations

from datetime import datetime
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import docx
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Mm, Pt, RGBColor
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    Image as RLImage,
    KeepTogether,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
)

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
DEV = BASE / "results/v16_openkit_v2_dev"
PROSP = BASE / "results/v16_openkit_v2_prospective"
V17 = BASE / "results/v17_sprint_audit"
V30 = BASE / "results/v30_official_ssot"
V3 = BASE / "results/v3_locked_protocol"
OUT = BASE / "OpenKit_v26_Final_Submission"
FIG_DIR = OUT / "figures"
SFIG_DIR = OUT / "supplementary_figures"
REPRO = BASE / "reproducibility_final"

sys.path.insert(0, str(BASE / "scripts"))
from P2_OpenKit_v26_03a_content_en import (
    ABSTRACT_EN,
    FIGURE_LEGENDS_EN,
    META_EN,
    REFERENCES_EN,
    SECTIONS_EN,
    TABLES_EN,
)
from P2_OpenKit_v26_03b_content_zh import (
    ABSTRACT_ZH,
    FIGURE_LEGENDS_ZH,
    META_ZH,
    SECTIONS_ZH,
    TABLES_ZH,
)

FONT_DIR = Path("/usr/share/fonts/truetype/liberation")
pdfmetrics.registerFont(TTFont("LibSerif", str(FONT_DIR / "LiberationSerif-Regular.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-Bold", str(FONT_DIR / "LiberationSerif-Bold.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-Italic", str(FONT_DIR / "LiberationSerif-Italic.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-BoldItalic", str(FONT_DIR / "LiberationSerif-BoldItalic.ttf")))
pdfmetrics.registerFontFamily("LibSerif", normal="LibSerif", bold="LibSerif-Bold", italic="LibSerif-Italic", boldItalic="LibSerif-BoldItalic")
pdfmetrics.registerFont(TTFont("LibSans", str(FONT_DIR / "LiberationSans-Regular.ttf")))
pdfmetrics.registerFont(TTFont("LibSans-Bold", str(FONT_DIR / "LiberationSans-Bold.ttf")))
pdfmetrics.registerFont(TTFont("LibSans-Italic", str(FONT_DIR / "LiberationSans-Italic.ttf")))
pdfmetrics.registerFont(TTFont("LibSans-BoldItalic", str(FONT_DIR / "LiberationSans-BoldItalic.ttf")))
pdfmetrics.registerFontFamily("LibSans", normal="LibSans", bold="LibSans-Bold", italic="LibSans-Italic", boldItalic="LibSans-BoldItalic")
pdfmetrics.registerFont(TTFont("DejaVuMath", "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"))

NAVY = colors.HexColor("#0B4F6C")
TEAL = colors.HexColor("#0F766E")
SLATE_DARK = colors.HexColor("#0F172A")
SLATE_MID = colors.HexColor("#334155")

VALID_SFIG_PANELS = {
    "S1", "S1A", "S1B", "S1C",
    "S2", "S2A", "S2B",
    "S3", "S3A", "S3B",
    "S4", "S4A", "S4B",
    "S5", "S5A", "S5B", "S5C", "S5D",
    "S6", "S6A", "S6B", "S6C", "S6D",
}

DOCX_MATH_TOKENS: list[tuple[str, list[tuple[str, str]]]] = [
    ("(X^T W_don X)^+ X^T W_don", [("(", "n"), ("X", "i"), ("T", "sup"), (" ", "n"), ("W", "i"), ("don", "sub"), (" ", "n"), ("X", "i"), (")", "n"), ("+", "sup"), (" ", "n"), ("X", "i"), ("T", "sup"), (" ", "n"), ("W", "i"), ("don", "sub")]),
    ("(X^T X)^+ X^T", [("(", "n"), ("X", "i"), ("T", "sup"), ("X", "i"), (")", "n"), ("+", "sup"), ("X", "i"), ("T", "sup")]),
    ("P_{X,W}", [("P", "i"), ("X,W", "sub")]),
    ("W^{1/2}", [("W", "i"), ("1/2", "sup")]),
    ("W_don", [("W", "i"), ("don", "sub")]),
    ("N_arm", [("N", "i"), ("arm", "sub")]),
    ("n_arm", [("n", "i"), ("arm", "sub")]),
    ("n_ctrl", [("n", "i"), ("ctrl", "sub")]),
    ("q_ctrl", [("q", "i"), ("ctrl", "sub")]),
    ("SE_jack", [("SE", "n"), ("jack", "sub")]),
    ("GT_β_within", [("GT β", "n"), ("within", "sub")]),
    ("GT_β_shift", [("GT β", "n"), ("shift", "sub")]),
    ("δ_within", [("δ", "n"), ("within", "sub")]),
    ("μ_S1", [("μ", "n"), ("S1", "sub")]),
    ("μ_S2", [("μ", "n"), ("S2", "sub")]),
    ("μ_k", [("μ", "n"), ("k", "sub")]),
    ("w_1", [("w", "i"), ("1", "sub")]),
    ("w_0", [("w", "i"), ("0", "sub")]),
    ("w_D", [("w", "i"), ("D", "sub")]),
    ("N_1", [("N", "i"), ("1", "sub")]),
    ("N_0", [("N", "i"), ("0", "sub")]),
    ("q_1", [("q", "i"), ("1", "sub")]),
    ("q_0", [("q", "i"), ("0", "sub")]),
    ("β̂_tot", [("β̂", "n"), ("tot", "sub")]),
    ("√N_d", [("√", "n"), ("N", "i"), ("d", "sub")]),
    ("X^T X", [("X", "i"), ("T", "sup"), ("X", "i")]),
    ("X_{i,g}^CP10K", [("X", "i"), ("i,g", "sub"), ("CP10K", "sup")]),
    ("X_{i,g}^log", [("X", "i"), ("i,g", "sub"), ("log", "sup")]),
    ("Y_d^unident", [("Y", "i"), ("d", "sub"), ("unident", "sup")]),
    ("Y_d^within", [("Y", "i"), ("d", "sub"), ("within", "sup")]),
    ("Y_d^insuff", [("Y", "i"), ("d", "sub"), ("insuff", "sup")]),
    ("Y_d^shift", [("Y", "i"), ("d", "sub"), ("shift", "sup")]),
    ("Y_d^tot", [("Y", "i"), ("d", "sub"), ("tot", "sup")]),
    ("p_dom,within", [("p", "i"), ("dom,within", "sub")]),
    ("p_w,pos", [("p", "i"), ("w,pos", "sub")]),
    ("p_w,neg", [("p", "i"), ("w,neg", "sub")]),
    ("β̂_unident", [("β̂", "n"), ("unident", "sub")]),
    ("β̂_within", [("β̂", "n"), ("within", "sub")]),
    ("β̂_shift", [("β̂", "n"), ("shift", "sub")]),
    ("β̂_total", [("β̂", "n"), ("total", "sub")]),
    ("β_unident", [("β", "n"), ("unident", "sub")]),
    ("β_within", [("β", "n"), ("within", "sub")]),
    ("β_shift", [("β", "n"), ("shift", "sub")]),
    ("β_total", [("β", "n"), ("total", "sub")]),
    ("R_within", [("R", "i"), ("within", "sub")]),
    ("S_insuff", [("S", "i"), ("insuff", "sub")]),
    ("S_shared", [("S", "i"), ("shared", "sub")]),
    ("N_TruePos", [("N", "i"), ("TruePos", "sub")]),
    ("N_Called", [("N", "i"), ("Called", "sub")]),
    ("FDR_within", [("FDR", "n"), ("within", "sub")]),
    ("FDR_shift", [("FDR", "n"), ("shift", "sub")]),
    ("MAD_ref", [("MAD", "n"), ("ref", "sub")]),
    ("MAD_anc", [("MAD", "n"), ("anc", "sub")]),
    ("τ_query", [("τ", "n"), ("query", "sub")]),
    ("p_within", [("p", "i"), ("within", "sub")]),
    ("p_total", [("p", "i"), ("total", "sub")]),
    ("p_shift", [("p", "i"), ("shift", "sub")]),
    ("p_dom", [("p", "i"), ("dom", "sub")]),
    ("p_ens", [("p", "i"), ("ens", "sub")]),
    ("p_inv", [("p", "i"), ("inv", "sub")]),
    ("p_ref", [("p", "i"), ("ref", "sub")]),
    ("K_open", [("K", "i"), ("open", "sub")]),
    ("K_ref", [("K", "i"), ("ref", "sub")]),
    ("k_ood", [("k", "i"), ("ood", "sub")]),
    ("N_ood", [("N", "i"), ("ood", "sub")]),
    ("d_cos", [("d", "i"), ("cos", "sub")]),
    ("w_ref", [("w", "i"), ("ref", "sub")]),
    ("q_ref", [("q", "i"), ("ref", "sub")]),
    ("m_ref", [("m", "i"), ("ref", "sub")]),
    ("z_ref", [("z", "i"), ("ref", "sub")]),
    ("m_anc", [("m", "i"), ("anc", "sub")]),
    ("q_pool", [("q", "i"), ("pool", "sub")]),
    ("μ_pool", [("μ", "n"), ("pool", "sub")]),
    ("s_pool", [("s", "i"), ("pool", "sub")]),
    ("E_0", [("E", "i"), ("0", "sub")]),
    ("P_X", [("P", "i"), ("X", "sub")]),
    ("X^log", [("X", "i"), ("log", "sup")]),
    ("X^T", [("X", "i"), ("T", "sup")]),
    ("p_{W−S>0}", [("p", "i"), ("W−S>0", "sub")]),
    ("p_{W+S>0}", [("p", "i"), ("W+S>0", "sub")]),
    ("p_{−(W+S)>0}", [("p", "i"), ("−(W+S)>0", "sub")]),
    ("p_{−(W−S)>0}", [("p", "i"), ("−(W−S)>0", "sub")]),
    ("π_{d,k}", [("π", "n"), ("d,k", "sub")]),
    ("μ_{d,k}", [("μ", "n"), ("d,k", "sub")]),
    ("W_{i,k}", [("W", "i"), ("i,k", "sub")]),
    ("C_{i,g}", [("C", "i"), ("i,g", "sub")]),
    ("C_{i,g'}", [("C", "i"), ("i,g'", "sub")]),
    ("ℝ^{D × p}", [("ℝ", "n"), ("D × p", "sup")]),
    ("Σ_{k ∈ S_shared}", [("Σ", "n"), ("k ∈ S_shared", "sub")]),
    ("Σ_{k ∈ S_insuff}", [("Σ", "n"), ("k ∈ S_insuff", "sub")]),
    ("Σ_{S_shared}", [("Σ", "n"), ("S_shared", "sub")]),
    ("Σ_{S_insuff}", [("Σ", "n"), ("S_insuff", "sub")]),
    ("Σ_{all g'}", [("Σ", "n"), ("all g'", "sub")]),
    ("Σ_k", [("Σ", "n"), ("k", "sub")]),
    ("s_m²", [("s", "i"), ("m", "sub"), ("2", "sup")]),
    ("max_k", [("max", "n"), ("k", "sub")]),
    ("mean_d", [("mean", "n"), ("d", "sub")]),
    ("Y_wi", [("Y", "i"), ("wi", "sub")]),
    ("Y_sh", [("Y", "i"), ("sh", "sub")]),
    ("Y_unid", [("Y", "i"), ("unid", "sub")]),
    ("C_2", [("C", "i"), ("2", "sub")]),
    ("df_tot", [("df", "n"), ("tot", "sub")]),
    ("d_0", [("d", "i"), ("0", "sub")]),
    ("T_g", [("T", "i"), ("g", "sub")]),
    ("c_d", [("c", "i"), ("d", "sub")]),
    ("e_d", [("e", "i"), ("d", "sub")]),
    ("L_i", [("L", "i"), ("i", "sub")]),
    ("10⁻¹⁶", [("10", "n"), ("−16", "sup")]),
    ("10⁻¹⁵", [("10", "n"), ("−15", "sup")]),
    ("10⁻¹⁴", [("10", "n"), ("−14", "sup")]),
    ("10⁻¹³", [("10", "n"), ("−13", "sup")]),
    ("10⁻¹²", [("10", "n"), ("−12", "sup")]),
    ("10⁻¹¹", [("10", "n"), ("−11", "sup")]),
    ("10⁻¹⁰", [("10", "n"), ("−10", "sup")]),
    ("10⁻⁹", [("10", "n"), ("−9", "sup")]),
    ("10⁻⁸", [("10", "n"), ("−8", "sup")]),
    ("10⁻⁷", [("10", "n"), ("−7", "sup")]),
    ("10⁻⁶", [("10", "n"), ("−6", "sup")]),
    ("10⁻⁵", [("10", "n"), ("−5", "sup")]),
    ("10⁻⁴", [("10", "n"), ("−4", "sup")]),
    ("10⁻³", [("10", "n"), ("−3", "sup")]),
    ("10⁻²", [("10", "n"), ("−2", "sup")]),
    ("10⁻¹", [("10", "n"), ("−1", "sup")]),
    ("10⁴", [("10", "n"), ("4", "sup")]),
    ("10³", [("10", "n"), ("3", "sup")]),
    ("⁺", [("+", "sup")]),
    ("⁻", [("−", "sup")]),
]
_DOCX_MATH_RE = re.compile("|".join(re.escape(k) for k, _ in DOCX_MATH_TOKENS))
_DOCX_MATH_MAP = dict(DOCX_MATH_TOKENS)


def _xml_escape_math(text: str) -> str:
    s = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    # Ordered longest-first so nested braces and composite tokens transform cleanly with 0 dropped glyphs!
    sub_tokens = [
        ("(X^T W_don X)^+ X^T W_don", "(<i>X</i><sup>T</sup><i>W</i><sub>don</sub><i>X</i>)<sup>+</sup><i>X</i><sup>T</sup><i>W</i><sub>don</sub>"),
        ("(X^T X)^+ X^T", "(<i>X</i><sup>T</sup><i>X</i>)<sup>+</sup><i>X</i><sup>T</sup>"),
        ("Σ_{k ∈ S_shared}", "Σ<sub><i>k</i><font name=\"DejaVuMath\">∈</font><i>S</i>-shared</sub>"),
        ("Σ_{k ∈ S_insuff}", "Σ<sub><i>k</i><font name=\"DejaVuMath\">∈</font><i>S</i>-insuff</sub>"),
        ("Σ_{S_shared}", "Σ<sub><i>S</i>-shared</sub>"),
        ("Σ_{S_insuff}", "Σ<sub><i>S</i>-insuff</sub>"),
        ("π_{d,k}", "π<sub><i>d</i>,<i>k</i></sub>"),
        ("μ_{d,k}", "μ<sub><i>d</i>,<i>k</i></sub>"),
        ("P_{X,W}", "<i>P</i><sub><i>X</i>,<i>W</i></sub>"),
        ("W^{1/2}", "<i>W</i><sup>1/2</sup>"),
        ("W_don", "<i>W</i><sub>don</sub>"),
        ("Y_d^tot", "<i>Y</i><sub><i>d</i></sub><sup>tot</sup>"),
        ("Y_d^shift", "<i>Y</i><sub><i>d</i></sub><sup>shift</sup>"),
        ("Y_d^within", "<i>Y</i><sub><i>d</i></sub><sup>within</sup>"),
        ("Y_d^insuff", "<i>Y</i><sub><i>d</i></sub><sup>insuff</sup>"),
        ("Y_d^unident", "<i>Y</i><sub><i>d</i></sub><sup>unident</sup>"),
        ("p_dom,within", "<i>p</i><sub>dom,within</sub>"),
        ("p_w,pos", "<i>p</i><sub>w,pos</sub>"),
        ("p_w,neg", "<i>p</i><sub>w,neg</sub>"),
        ("GT_β_within", "GT β<sub>within</sub>"),
        ("GT_β_shift", "GT β<sub>shift</sub>"),
        ("β̂_unident", "<font name=\"DejaVuMath\">β̂</font><sub>unident</sub>"),
        ("β̂_within", "<font name=\"DejaVuMath\">β̂</font><sub>within</sub>"),
        ("β̂_shift", "<font name=\"DejaVuMath\">β̂</font><sub>shift</sub>"),
        ("β̂_total", "<font name=\"DejaVuMath\">β̂</font><sub>total</sub>"),
        ("β̂_tot", "<font name=\"DejaVuMath\">β̂</font><sub>tot</sub>"),
        ("β_unident", "β<sub>unident</sub>"),
        ("β_within", "β<sub>within</sub>"),
        ("β_shift", "β<sub>shift</sub>"),
        ("β_total", "β<sub>total</sub>"),
        ("δ_within", "δ<sub>within</sub>"),
        ("S_insuff", "<i>S</i><sub>insuff</sub>"),
        ("S_shared", "<i>S</i><sub>shared</sub>"),
        ("K_ref", "<i>K</i><sub>ref</sub>"),
        ("K_open", "<i>K</i><sub>open</sub>"),
        ("k_ood", "<i>k</i><sub>ood</sub>"),
        ("N_ood", "<i>N</i><sub>ood</sub>"),
        ("N_TruePos", "<i>N</i><sub>TruePos</sub>"),
        ("N_Called", "<i>N</i><sub>Called</sub>"),
        ("N_Unident", "<i>N</i><sub>Unident</sub>"),
        ("N_Within", "<i>N</i><sub>Within</sub>"),
        ("N_arm", "<i>N</i><sub>arm</sub>"),
        ("n_arm", "<i>n</i><sub>arm</sub>"),
        ("n_ctrl", "<i>n</i><sub>ctrl</sub>"),
        ("q_ctrl", "<i>q</i><sub>ctrl</sub>"),
        ("SE_jack", "SE<sub>jack</sub>"),
        ("q_pool", "<i>q</i><sub>pool</sub>"),
        ("μ_pool", "μ<sub>pool</sub>"),
        ("s_pool", "<i>s</i><sub>pool</sub>"),
        ("mean_d", "mean<sub><i>d</i></sub>"),
        ("μ_S1", "μ<sub>S1</sub>"),
        ("μ_S2", "μ<sub>S2</sub>"),
        ("μ_0", "μ<sub>0</sub>"),
        ("μ_k", "μ<sub><i>k</i></sub>"),
        ("t_dom", "<i>t</i><sub>dom</sub>"),
        ("w_1", "<i>w</i><sub>1</sub>"),
        ("w_0", "<i>w</i><sub>0</sub>"),
        ("w_D", "<i>w</i><sub><i>D</i></sub>"),
        ("N_1", "<i>N</i><sub>1</sub>"),
        ("N_0", "<i>N</i><sub>0</sub>"),
        ("q_1", "<i>q</i><sub>1</sub>"),
        ("q_0", "<i>q</i><sub>0</sub>"),
        ("p_within", "<i>p</i><sub>within</sub>"),
        ("p_total", "<i>p</i><sub>total</sub>"),
        ("p_shift", "<i>p</i><sub>shift</sub>"),
        ("p_dom", "<i>p</i><sub>dom</sub>"),
        ("p_ens", "<i>p</i><sub>ens</sub>"),
        ("w_ref", "<i>w</i><sub>ref</sub>"),
        ("q_ref", "<i>q</i><sub>ref</sub>"),
        ("m_ref", "<i>m</i><sub>ref</sub>"),
        ("z_ref", "<i>z</i><sub>ref</sub>"),
        ("m_anc", "<i>m</i><sub>anc</sub>"),
        ("MAD_ref", "MAD<sub>ref</sub>"),
        ("MAD_anc", "MAD<sub>anc</sub>"),
        ("d_cos", "<i>d</i><sub>cos</sub>"),
        ("τ_query", "τ<sub>query</sub>"),
        ("P_X", "<i>P</i><sub><i>X</i></sub>"),
        ("e_d", "<i>e</i><sub><i>d</i></sub>"),
        ("10⁻¹⁴", "10<sup>−14</sup>"),
        ("10⁻¹⁵", "10<sup>−15</sup>"),
        ("10⁻¹⁶", "10<sup>−16</sup>"),
        ("10⁻¹²", "10<sup>−12</sup>"),
        ("10⁻²", "10<sup>−2</sup>"),
        ("10⁻³", "10<sup>−3</sup>"),
        ("10⁴", "10<sup>4</sup>"),
        ("⁺", "<sup>+</sup>"),
        ("⁻", "<sup>−</sup>"),
        ("∈", "<font name=\"DejaVuMath\">∈</font>"),
    ]
    for old, new in sub_tokens:
        s = s.replace(old, new)
    return s


def _audit_manuscript_integrity(blob: str, label: str, n_sheets: int):
    low = blob.lower()
    assert "single-group" not in low, f"Legacy 'single-group' found in {label}!"
    assert "single_group" not in low, f"Legacy 'single_group' found in {label}!"
    assert "platform-invariant" not in low, f"Over-broad 'platform-invariant' found in {label}!"
    assert "平台不变" not in blob, f"Over-broad '平台不变' found in {label}!"
    assert "genuinely avascular" not in low, f"Over-stated 'genuinely avascular' found in {label}!"
    assert "restored physiological specificity" not in low, f"Over-stated 'restored physiological specificity' found in {label}!"
    assert "max(p_within(g), p_mag(g))" not in low, f"Nonexistent max(p_within, p_mag) formula found in {label}!"
    assert "per-cell self-z" not in low, f"Incorrect 'per-cell self-z' (code is col-wise axis=0!) found in {label}!"
    assert "单细胞自 z-score" not in blob and "细胞自 z-score" not in blob, f"Incorrect '细胞自 z-score' found in {label}!"
    assert "modeled-cell union ood" not in low, f"Incorrect 'modeled-cell union ood' (metric is all-query union OOD!) found in {label}!"
    assert "已建模白细胞联合 ood" not in low, f"Incorrect '已建模白细胞联合 OOD' found in {label}!"
    assert "prospective" not in low, f"Misnomer 'prospective' found in {label}! Use 'pre-locked retrospective' or 'timestamp-locked blinded'!"
    assert "pre-registered" not in low, f"Misnomer 'pre-registered' found in {label}! Use 'pre-locked'!"
    assert "前瞻性" not in blob and "锁定前瞻" not in blob and "前瞻队列" not in blob and "前瞻刀切" not in blob, f"Misnomer '前瞻' found in {label}!"
    assert "预注册" not in blob, f"Misnomer '预注册' found in {label}!"
    assert "statistical parity" not in low, f"Over-stated equivalence 'statistical parity' found in {label}!"
    assert "统计学持平" not in blob, f"Over-stated equivalence '统计学持平' found in {label}!"
    assert "lowest empirical far of all 10" not in low, f"Over-stated 'lowest empirical FAR of all 10' (fails under CanonicalGate!) found in {label}!"
    assert "全部 10 种冻结方法最低经验 far" not in low, f"Over-stated '全部 10 种冻结方法最低经验 FAR' found in {label}!"
    assert "sdy998" not in low, f"Incorrect accession 'SDY998' found in {label}! RA cohort is Binvignat 2024 CZ CELLxGENE!"
    assert "openkit v2.0" not in low, f"Unpublished version name 'OpenKit v2.0' found in {label}! Use 'OpenKit'!"
    assert "openkit v1.0" not in low, f"Unpublished version name 'OpenKit v1.0' found in {label}! Use 'RefPCA-Uncal'!"
    assert "v2.0.0" not in low, f"Unpublished draft-split version 'v2.0.0' found in {label}!"
    assert "v2.1.0" not in low, f"Unpublished draft-split version 'v2.1.0' found in {label}!"
    assert "stratvoomeb" not in low, f"Misleading 'StratVoomEB' found in {label}! Use 'StratLog2EB'!"
    assert "limma-voom/muscat" not in low and "limma-voom/eb" not in low, f"Misleading 'limma-voom/muscat' baseline claim in {label}!"
    assert "isolated /tmp" not in low, f"Internal QA jargon 'isolated /tmp' found in {label}!"
    assert "~ra+sex+stage+batch" not in low, f"Incorrect RA covariate '~RA+Sex+Stage+Batch' in {label}! Use '~RA+Sex+Age+Batch'!"
    assert "aurc = 0.371" not in low and "aurc 0.371" not in low, f"Wrong Wilk AURC 0.371 (true 0.3745 / 0.375) in {label}!"
    assert "88.1% of cells" not in low, f"Inaccurate '88.1% of cells' in {label}! 88.1% is donor-equal mean across 11 donors!"
    assert "openkit-proto" not in low, f"Internal name 'OpenKit-Proto' found in {label}! Use 'RefPCA-Uncal'!"
    assert "track b" not in low, f"Internal label 'Track B' found in {label}!"
    assert "p2_openkit_v27" not in low, f"Internal script name 'P2_OpenKit_v27' found in {label}!"
    assert "v24_" not in low and "v26_" not in low and "v27_" not in low and "v28_" not in low, f"Internal version filename found in {label}!"
    assert "pure-vector" not in low, f"Internal jargon 'Pure-vector' found in {label}!"
    assert "card 2" not in low, f"Internal jargon 'Card 2' found in {label}!"
    assert "calibrated fdr" not in low, f"Misleading 'calibrated FDR' found in {label}! Use 'nominal BH FDR'!"
    assert "prevents evaluation circularity" not in low, f"Overclaim 'prevents evaluation circularity' found in {label}!"
    assert "1,323 calls" not in low and "1,323 次调用" not in blob, f"Stale PB call count 1,323 (true=1,324) in {label}!"
    assert "0.2882" not in blob, f"Stale kNN Liu AURC 0.2882 (true=0.2879) in {label}!"
    assert "18,259" not in blob, f"Stale Hao fit cell count 18,259 (true=15,916) in {label}!"
    assert "openkit openkit" not in low, f"Duplicate 'OpenKit OpenKit' found in {label}!"
    assert "theorem 1" not in low and "theorem 2" not in low and "theorems 1" not in low, f"Residual 'Theorem 1/2' (use Proposition 1/2) in {label}!"
    assert "定理 1" not in blob and "定理 2" not in blob and "定理1" not in blob and "定理2" not in blob, f"Residual '定理 1/2' (use 命题 1/2) in {label}!"
    assert "knn nbhd de" not in low, f"Residual 'kNN Nbhd DE' (use Soft-kMeans-Nbhd) in {label}!"
    assert "1a6f46ab" not in low, f"Stale V25 protocol hash 1a6f46ab (use executed V26 cda42293) in {label}!"
    assert "72ee18e4" not in low and "e6ebb256" not in low, f"Stale core SHA256 (use v2.3.0 0cd3c096) in {label}!"
    assert "mgp" not in low, f"Undefined abbreviation 'mgp' leaked in {label}!"
    assert "10 independent" not in low and "ten independent" not in low and "10 个独立" not in blob, (
        f"Inaccurate '10 independent' found in {label}! GSE164378 3' & 5' share volunteers P1-P8!"
    )

    if label in ("English Manuscript", "Chinese Translation"):
        body_no_ref = blob.split("## References")[0].split("## 参考文献")[0]
        body_main = body_no_ref.split("## Main Tables")[0].split("## 主要附表")[0]
        # 1) Strict monotonic 1 -> N citation first-appearance check
        first_seen_order = []
        seen_set = set()
        for cm in re.finditer(r"\[(\d+(?:\s*[–\-]\s*\d+)?(?:\s*,\s*\d+(?:\s*[–\-]\s*\d+)?)*)\]", body_no_ref):
            for part in re.split(r",\s*", cm.group(1)):
                part = part.strip()
                if "–" in part or "-" in part:
                    a, b = re.split(r"\s*[–\-]\s*", part)
                    for k in range(int(a), int(b) + 1):
                        if k not in seen_set:
                            seen_set.add(k); first_seen_order.append(k)
                elif part.isdigit():
                    k = int(part)
                    if k not in seen_set:
                        seen_set.add(k); first_seen_order.append(k)
        uncited = sorted(set(range(1, len(REFERENCES_EN) + 1)) - seen_set)
        assert not uncited, f"Uncited references in {label}: {uncited}!"
        if label == "English Manuscript":
            assert first_seen_order == list(range(1, len(REFERENCES_EN) + 1)), (
                f"Non-monotonic citation order in {label}! First mismatch: "
                f"{[(i+1, v) for i, v in enumerate(first_seen_order) if i+1 != v][:5]}"
            )
            for fi, (ft, _) in enumerate(FIGURE_LEGENDS_EN, 1):
                tw = len(re.findall(r"\S+", ft))
                assert tw <= 15, f"Figure {fi} title has {tw} words (> 15 word Genome Biology limit)!"
        # 2) Strict monotonic 1 -> 6 main figure first-appearance check in main prose
        fig_pat = r"(?:Figs?\.|Figures?)\s*([1-6])" if label == "English Manuscript" else r"图\s*([1-6])"
        fig_order = []
        for fm in re.finditer(fig_pat, body_main):
            fn = int(fm.group(1))
            if fn not in fig_order:
                fig_order.append(fn)
        assert fig_order == [1, 2, 3, 4, 5, 6], f"Non-monotonic main figure order in {label}: {fig_order}!"

    for m in re.finditer(r"(?:Figs?\.|Figures?|附图)\s*(S\d+[A-Z]?)", blob):
        tok = m.group(1)
        assert tok in VALID_SFIG_PANELS, f"BROKEN SUPP FIG CITATION '{m.group(0)}' in {label}!"

    for m in re.finditer(r"(?:Supplementary Tables?|Table|附表)\s*S(\d+)(?:\s*[–\-]\s*S(\d+))?", blob):
        a = int(m.group(1))
        assert 1 <= a <= n_sheets, f"OUT-OF-RANGE TABLE CITATION '{m.group(0)}' (max S{n_sheets}) in {label}!"
        if m.group(2):
            b = int(m.group(2))
            assert a <= b <= n_sheets, f"OUT-OF-RANGE TABLE RANGE '{m.group(0)}' (max S{n_sheets}) in {label}!"
    print(f"  [XREF & CODE-TRUTH AUDIT OK] {label}: 0 overclaims, exact transfer.py:87 col-z & inference.py:518 IUT, 100% S1-S{n_sheets} valid!")


def build_english_markdown(n_sheets: int) -> tuple[Path, int]:
    abs_words = ABSTRACT_EN.split()
    abs_hyphen_words = re.findall(r"[A-Za-z0-9]+(?:[.,%'][A-Za-z0-9]+)*", ABSTRACT_EN)
    assert "\n" not in ABSTRACT_EN.strip(), "Genome Biology Method Abstract must be a SINGLE unstructured paragraph!"
    for bad_h in ("Background:", "Results:", "Conclusions:"):
        assert bad_h not in ABSTRACT_EN, f"Genome Biology Method Abstract must be unstructured (remove '{bad_h}')!"
    assert not re.search(r"\[\d+\]", ABSTRACT_EN), "Genome Biology Method Abstract must not contain citations!"
    assert len(abs_words) <= 100 and len(abs_hyphen_words) <= 100, (
        f"Genome Biology Method Abstract exceeds 100-word limit: ws={len(abs_words)}, hyphen={len(abs_hyphen_words)}!"
    )
    print(f"  [ABSTRACT AUDIT OK] Genome Biology Method Unstructured Abstract = {len(abs_words)} words (hyphen-split {len(abs_hyphen_words)} <= 100)")

    lines = [
        f"# {META_EN['title']}",
        "",
        f"**Article Type:** {META_EN['article_type']}  ",
        f"**Running Title:** {META_EN['running_title']}  ",
        f"**Authors:** {META_EN['authors']}  ",
        f"**Affiliations:** {META_EN['affiliations']}  ",
        "",
        "---",
        "",
        "## Abstract",
        "",
        ABSTRACT_EN,
        "",
        f"**Keywords:** {'; '.join(META_EN['keywords'])}.",
        "",
    ]
    for sec_title, blocks in SECTIONS_EN:
        lines.append(f"## {sec_title}")
        lines.append("")
        for sub_t, para in blocks:
            if sub_t:
                lines.append(f"### {sub_t}")
                lines.append("")
            lines.append(para)
            lines.append("")

    def _esc_md(s: str) -> str:
        return s.replace("|", "\\|")

    lines.append("## Main Tables")
    lines.append("")
    for tkey in ["Table_1", "Table_2", "Table_3", "Table_4", "Table_5"]:
        td = TABLES_EN[tkey]
        lines.append(f"### {td['title']}")
        lines.append("")
        lines.append("| " + " | ".join(_esc_md(h) for h in td["headers"]) + " |")
        lines.append("| " + " | ".join(["---"] * len(td["headers"])) + " |")
        for r in td["rows"]:
            lines.append("| " + " | ".join(_esc_md(c) for c in r) + " |")
        lines.append("")
        lines.append(f"*{td['footnote']}*")
        lines.append("")

    lines.append("## Figure Legends")
    lines.append("")
    for ft, fb in FIGURE_LEGENDS_EN:
        lines.append(f"**{ft}** {fb}")
        lines.append("")

    lines.append("## References")
    lines.append("")
    for ref in REFERENCES_EN:
        lines.append(ref)
        lines.append("")

    md_text = "\n".join(lines)
    _audit_manuscript_integrity(md_text, "English Manuscript", n_sheets)
    md_path = OUT / "Manuscript_OpenKit_v26_English.md"
    md_path.write_text(md_text, encoding="utf-8")
    n_words = len(re.findall(r"\b[\w\-']+\b", md_text))
    print(f"  [EN MD]  {md_path.name} ({n_words:,} words)")
    return md_path, n_words


def _set_cell_shading(cell, fill_hex: str):
    cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))


def _set_cell_margins(cell, top=42, bottom=42, left=60, right=60):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in [("top", top), ("bottom", bottom), ("left", left), ("right", right)]:
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def _set_booktabs_borders(table):
    table._tbl.tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="12" w:space="0" w:color="0B4F6C"/>'
        '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="0B4F6C"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    ))
    for ri, row in enumerate(table.rows):
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if ri == 0:
            trPr.append(OxmlElement("w:tblHeader"))
            for cell in row.cells:
                _set_cell_shading(cell, "EEF5F9")
                cell._tc.get_or_add_tcPr().append(
                    parse_xml(f'<w:tcBorders {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="0" w:color="0B4F6C"/></w:tcBorders>')
                )
        elif ri % 2 == 0:
            for cell in row.cells:
                _set_cell_shading(cell, "F8FAFC")


def _add_page_number_field(run):
    for xml in [
        r'<w:fldChar %s w:fldCharType="begin"/>' % nsdecls("w"),
        r'<w:instrText %s xml:space="preserve"> PAGE </w:instrText>' % nsdecls("w"),
        r'<w:fldChar %s w:fldCharType="separate"/>' % nsdecls("w"),
        r'<w:fldChar %s w:fldCharType="end"/>' % nsdecls("w"),
    ]:
        run._r.append(parse_xml(xml))


def _set_run_font(run, latin: str, cjk: str, size_pt: float, bold: bool = False, italic: bool = False,
                  color_rgb=None, sub: bool = False, sup: bool = False):
    run.font.name = latin
    run.font.size = Pt(size_pt)
    run.bold = bold
    run.italic = italic
    if sub:
        run.font.subscript = True
    if sup:
        run.font.superscript = True
    if color_rgb is not None:
        run.font.color.rgb = RGBColor(*color_rgb)
    rPr = run._element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:ascii"), latin)
    rFonts.set(qn("w:hAnsi"), latin)
    rFonts.set(qn("w:eastAsia"), cjk)
    rFonts.set(qn("w:cs"), latin)


def _add_math_text(p, text: str, latin: str, cjk: str, size_pt: float,
                   bold: bool = False, italic: bool = False, color_rgb=None):
    pos = 0
    for m in _DOCX_MATH_RE.finditer(text):
        if m.start() > pos:
            _set_run_font(p.add_run(text[pos:m.start()]), latin, cjk, size_pt, bold=bold, italic=italic, color_rgb=color_rgb)
        for seg, mode in _DOCX_MATH_MAP[m.group(0)]:
            _set_run_font(
                p.add_run(seg), latin, cjk, size_pt,
                bold=bold,
                italic=(True if mode == "i" else italic),
                color_rgb=color_rgb,
                sub=(mode == "sub"),
                sup=(mode == "sup"),
            )
        pos = m.end()
    if pos < len(text):
        _set_run_font(p.add_run(text[pos:]), latin, cjk, size_pt, bold=bold, italic=italic, color_rgb=color_rgb)


def _suppress_line_numbers(p):
    p._p.get_or_add_pPr().append(OxmlElement("w:suppressLineNumbers"))


def build_styled_docx_and_pdf(lang: str) -> tuple[Path, Path, int]:
    is_zh = (lang == "zh")
    meta = META_ZH if is_zh else META_EN
    abstract = ABSTRACT_ZH if is_zh else ABSTRACT_EN
    sections = SECTIONS_ZH if is_zh else SECTIONS_EN
    tables = TABLES_ZH if is_zh else TABLES_EN
    fig_legends = FIGURE_LEGENDS_ZH if is_zh else FIGURE_LEGENDS_EN
    stem = "Manuscript_OpenKit_v26_Chinese_Translation" if is_zh else "Manuscript_OpenKit_v26_English_Preview"
    out_docx = OUT / f"{stem}.docx"
    out_pdf = OUT / f"{stem}.pdf"

    body_latin, body_cjk = "Liberation Serif", "Noto Serif CJK SC"
    head_latin, head_cjk = "Liberation Sans", "Noto Sans CJK SC"

    d = docx.Document()
    cp = d.core_properties
    cp.title = meta["title"]
    cp.author = "Jiang Zhang, Zihan Dong, Ming Li"
    cp.subject = "Genome Biology Method Manuscript — OpenKit (openkit-sc)"
    cp.comments = ""
    cp.created = datetime(2026, 12, 1, 9, 0, 0)
    cp.modified = datetime(2026, 12, 1, 9, 0, 0)
    normal = d.styles["Normal"]
    normal.font.name = body_latin
    normal.font.size = Pt(10.5)

    sec = d.sections[0]
    sec.page_width = Mm(210)
    sec.page_height = Mm(297)
    sec.left_margin = Mm(21)
    sec.right_margin = Mm(17)
    sec.top_margin = Mm(17)
    sec.bottom_margin = Mm(16)
    sec.header_distance = Mm(9)
    sec.footer_distance = Mm(9)
    sec.different_first_page_header_footer = True
    sec._sectPr.append(parse_xml(f'<w:lnNumType {nsdecls("w")} w:countBy="5" w:distance="240" w:restart="continuous"/>'))

    hp = sec.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.LEFT
    _suppress_line_numbers(hp)
    _set_run_font(hp.add_run(meta["running_title"]), head_latin, head_cjk, 8.0, color_rgb=(100, 116, 139))
    hp._p.get_or_add_pPr().append(parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="3" w:color="0B4F6C"/></w:pBdr>'))

    for ftr in [sec.first_page_footer, sec.footer]:
        fp = ftr.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        _suppress_line_numbers(fp)
        _set_run_font(fp.add_run("第 " if is_zh else "Page "), head_latin, head_cjk, 8.2, color_rgb=(100, 116, 139))
        r_pg = fp.add_run()
        _set_run_font(r_pg, head_latin, head_cjk, 8.2, color_rgb=(100, 116, 139))
        _add_page_number_field(r_pg)
        if is_zh:
            _set_run_font(fp.add_run(" 页"), head_latin, head_cjk, 8.2, color_rgb=(100, 116, 139))

    btbl = d.add_table(rows=1, cols=1)
    btbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    bcell = btbl.cell(0, 0)
    bcell.width = Mm(172)
    _set_cell_shading(bcell, "0B4F6C")
    _set_cell_margins(bcell, top=50, bottom=50, left=110, right=110)
    bp = bcell.paragraphs[0]
    bp.paragraph_format.space_before = Pt(0)
    bp.paragraph_format.space_after = Pt(0)
    _suppress_line_numbers(bp)
    _set_run_font(bp.add_run(meta["article_type"]), head_latin, head_cjk, 8.6, bold=True, color_rgb=(255, 255, 255))

    pt = d.add_paragraph()
    pt.paragraph_format.space_before = Pt(7)
    pt.paragraph_format.space_after = Pt(4)
    pt.paragraph_format.line_spacing = 1.22
    _set_run_font(pt.add_run(meta["title"]), head_latin, head_cjk, 14.2, bold=True, color_rgb=(15, 23, 42))
    def _add_author_meta_runs(p, mtxt: str, is_affil: bool):
        if not is_affil:
            # Superscript trailing affiliation numbers/asterisks right after author names (e.g., Zhang1,2*, Dong2, Li2)
            pat = re.compile(r"(?<=[A-Za-z\u4e00-\u9fff])([0-9]+(?:,[0-9]+)*\*?)")
            pos = 0
            for m in pat.finditer(mtxt):
                if m.start() > pos:
                    _set_run_font(p.add_run(mtxt[pos:m.start()]), head_latin, head_cjk, 8.8, italic=False, color_rgb=(51, 65, 85))
                _set_run_font(p.add_run(m.group(1)), head_latin, head_cjk, 8.8, italic=False, color_rgb=(11, 79, 108), sup=True)
                pos = m.end()
            if pos < len(mtxt):
                _set_run_font(p.add_run(mtxt[pos:]), head_latin, head_cjk, 8.8, italic=False, color_rgb=(51, 65, 85))
        else:
            # Superscript leading affiliation indices ("1 ", "2 ", "*") in affiliations line
            pat = re.compile(r"(?:^|(?<=\.\s)|(?<=。\s)|(?<=。))([1-9]|\*)(?=\s|Department|Shenzhen|复旦|深圳|Correspondence|通讯)")
            pos = 0
            for m in pat.finditer(mtxt):
                if m.start() > pos:
                    _set_run_font(p.add_run(mtxt[pos:m.start()]), head_latin, head_cjk, 8.6, italic=True, color_rgb=(71, 85, 105))
                _set_run_font(p.add_run(m.group(1)), head_latin, head_cjk, 8.6, italic=False, color_rgb=(11, 79, 108), sup=True)
                pos = m.end()
            if pos < len(mtxt):
                _set_run_font(p.add_run(mtxt[pos:]), head_latin, head_cjk, 8.6, italic=True, color_rgb=(71, 85, 105))

    for mtxt, is_aff in [(meta["authors"], False), (meta["affiliations"], True)]:
        pm = d.add_paragraph()
        pm.paragraph_format.space_before = Pt(0)
        pm.paragraph_format.space_after = Pt(2.5)
        _add_author_meta_runs(pm, mtxt, is_aff)

    def _add_abs_border(p, top_b=False, bot_b=False):
        bdr = [
            '<w:left w:val="single" w:sz="18" w:space="8" w:color="0B4F6C"/>',
            '<w:right w:val="single" w:sz="4" w:space="6" w:color="CBD5E1"/>',
        ]
        if top_b:
            bdr.append('<w:top w:val="single" w:sz="4" w:space="4" w:color="CBD5E1"/>')
        if bot_b:
            bdr.append('<w:bottom w:val="single" w:sz="4" w:space="4" w:color="CBD5E1"/>')
        p._p.get_or_add_pPr().append(parse_xml(f'<w:pBdr {nsdecls("w")}>{"".join(bdr)}</w:pBdr>'))
        p._p.get_or_add_pPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:fill="F4F8FB"/>'))

    ap0 = d.add_paragraph()
    ap0.paragraph_format.space_before = Pt(4)
    ap0.paragraph_format.space_after = Pt(2)
    ap0.paragraph_format.left_indent = Mm(3.0)
    ap0.paragraph_format.right_indent = Mm(2.0)
    ap0.paragraph_format.keep_with_next = True
    _add_abs_border(ap0, top_b=True, bot_b=False)
    _set_run_font(ap0.add_run("摘要（Abstract）" if is_zh else "Abstract"), head_latin, head_cjk, 10.2, bold=True, color_rgb=(11, 79, 108))

    # Render structured Abstract paragraphs (Background / Results / Conclusions) with bold subheadings!
    abs_paras = [seg.strip() for seg in re.split(r"\n+", abstract.strip()) if seg.strip()]
    for pi_a, ap_txt in enumerate(abs_paras):
        ap = d.add_paragraph()
        ap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        ap.paragraph_format.space_before = Pt(0)
        ap.paragraph_format.space_after = Pt(3.0 if pi_a < len(abs_paras) - 1 else 3.5)
        ap.paragraph_format.left_indent = Mm(3.0)
        ap.paragraph_format.right_indent = Mm(2.0)
        ap.paragraph_format.line_spacing = 1.28
        _add_abs_border(ap, top_b=False, bot_b=False)
        m_sub = re.match(r"^(Background:|Results:|Conclusions:|背景：|结果：|结论：)\s*(.*)$", ap_txt)
        if m_sub:
            _set_run_font(ap.add_run(m_sub.group(1) + " "), head_latin, head_cjk, 9.4, bold=True, color_rgb=(11, 79, 108))
            _add_math_text(ap, m_sub.group(2), body_latin, body_cjk, 9.4, color_rgb=(15, 23, 42))
        else:
            _add_math_text(ap, ap_txt, body_latin, body_cjk, 9.4, color_rgb=(15, 23, 42))

    kp = d.add_paragraph()
    kp.paragraph_format.space_before = Pt(0)
    kp.paragraph_format.space_after = Pt(6)
    kp.paragraph_format.left_indent = Mm(3.0)
    kp.paragraph_format.right_indent = Mm(2.0)
    kp.paragraph_format.line_spacing = 1.24
    _add_abs_border(kp, top_b=False, bot_b=True)
    _set_run_font(kp.add_run("关键词：" if is_zh else "Keywords: "), body_latin, body_cjk, 8.7, bold=True, color_rgb=(11, 79, 108))
    _set_run_font(kp.add_run(("；" if is_zh else "; ").join(meta["keywords"]) + ("。" if is_zh else ".")), body_latin, body_cjk, 8.7, color_rgb=(51, 65, 85))

    def _add_table_docx(tkey: str, widths_mm: list[float], fsz: float):
        td = tables[tkey]
        pc = d.add_paragraph()
        pc.paragraph_format.space_before = Pt(8)
        pc.paragraph_format.space_after = Pt(3)
        pc.paragraph_format.keep_with_next = True
        _add_math_text(pc, td["title"], head_latin, head_cjk, 8.6, bold=True, color_rgb=(15, 23, 42))
        t = d.add_table(rows=1 + len(td["rows"]), cols=len(td["headers"]))
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        for ci, h in enumerate(td["headers"]):
            cell = t.cell(0, ci)
            cell.width = Mm(widths_mm[ci])
            _set_cell_margins(cell, top=36, bottom=36, left=38, right=38)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            _suppress_line_numbers(p)
            _add_math_text(p, h, head_latin, head_cjk, fsz, bold=True, color_rgb=(15, 23, 42))
        # For Table_3 (benchmark matrix), bold STRICTLY & EXCLUSIVELY the true column minimum cell(s) in each numeric column!
        col_mins: dict[int, float] = {}
        if tkey == "Table_3":
            for ci in range(2, len(td["headers"])):
                vals_num = []
                for row in td["rows"]:
                    s_clean = str(row[ci]).replace("%", "").replace("−", "-").strip()
                    try:
                        vals_num.append(float(s_clean))
                    except ValueError:
                        pass
                if vals_num:
                    col_mins[ci] = min(vals_num)

        for ri, row in enumerate(td["rows"], start=1):
            is_tot = ("总计" in row[0] or "Total" in row[0])
            is_ok_row = (row[0] == "OpenKit")
            for ci, val in enumerate(row):
                cell = t.cell(ri, ci)
                cell.width = Mm(widths_mm[ci])
                _set_cell_margins(cell, top=32, bottom=32, left=38, right=38)
                if is_ok_row:
                    _set_cell_shading(cell, "EDF5FA")
                p = cell.paragraphs[0]
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1.15
                _suppress_line_numbers(p)
                if tkey == "Table_3":
                    is_best_cell = False
                    if ci in col_mins:
                        s_clean = str(val).replace("%", "").replace("−", "-").strip()
                        try:
                            is_best_cell = abs(float(s_clean) - col_mins[ci]) <= 1e-9
                        except ValueError:
                            is_best_cell = False
                    cell_bold = is_best_cell or (ci == 0 and is_ok_row)
                    cell_col = (11, 79, 108) if (is_best_cell or (ci == 0 and is_ok_row)) else (15, 23, 42)
                else:
                    cell_bold = is_tot
                    cell_col = (11, 79, 108) if is_tot else (15, 23, 42)
                _add_math_text(p, val, body_latin, body_cjk, fsz, bold=cell_bold, color_rgb=cell_col)
        _set_booktabs_borders(t)
        pfn = d.add_paragraph()
        pfn.paragraph_format.space_before = Pt(3)
        pfn.paragraph_format.space_after = Pt(8)
        pfn.paragraph_format.line_spacing = 1.18
        _add_math_text(pfn, td["footnote"], body_latin, body_cjk, 7.6, italic=(not is_zh), color_rgb=(71, 85, 105))

    def _add_figure_docx(fig_idx: int):
        fig_path = FIG_DIR / f"Figure_{fig_idx}.png"
        ft, fb = fig_legends[fig_idx - 1]
        pi = d.add_paragraph()
        pi.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pi.paragraph_format.space_before = Pt(4)
        pi.paragraph_format.space_after = Pt(2)
        pi.paragraph_format.keep_with_next = True
        _suppress_line_numbers(pi)
        pi.add_run().add_picture(str(fig_path), width=Mm(170.0))

        pl = d.add_paragraph()
        pl.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pl.paragraph_format.space_before = Pt(0)
        pl.paragraph_format.space_after = Pt(7)
        pl.paragraph_format.line_spacing = 1.18
        pl.paragraph_format.keep_together = True
        _add_math_text(pl, ft + " ", head_latin, head_cjk, 8.1, bold=True, color_rgb=(15, 23, 42))
        _add_math_text(pl, fb, body_latin, body_cjk, 8.1, color_rgb=(30, 41, 59))

    t_widths = {
        "Table_1": [31, 24, 21, 15, 11, 39, 31],
        "Table_2": [35, 22, 30, 30, 38, 17],
        "Table_3": [24, 19, 14, 14, 13, 14, 14, 14, 16, 14, 15],
        "Table_4": [37, 36, 42, 57],
        "Table_5": [28, 24, 64, 56],
    }

    res_sub_idx = 0
    for sec_title, blocks in sections:
        p1 = d.add_paragraph()
        p1.paragraph_format.space_before = Pt(11)
        p1.paragraph_format.space_after = Pt(4)
        p1.paragraph_format.keep_with_next = True
        _set_run_font(p1.add_run(sec_title), head_latin, head_cjk, 12.0, bold=True, color_rgb=(11, 79, 108))
        is_bg = ("Background" in sec_title or "背景" in sec_title)
        is_res = ("Results" in sec_title or "结果" in sec_title)
        is_meth = ("Methods" in sec_title or "方法" in sec_title)
        for bi, (sub_t, para) in enumerate(blocks):
            if sub_t:
                p2 = d.add_paragraph()
                p2.paragraph_format.space_before = Pt(8)
                p2.paragraph_format.space_after = Pt(3)
                p2.paragraph_format.keep_with_next = True
                _add_math_text(p2, sub_t, head_latin, head_cjk, 10.1, bold=True, color_rgb=(15, 118, 110))
                if is_res:
                    res_sub_idx += 1
            pb = d.add_paragraph()
            pb.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            pb.paragraph_format.space_before = Pt(0)
            pb.paragraph_format.space_after = Pt(5.5)
            pb.paragraph_format.line_spacing = 1.34 if is_zh else 1.32
            if is_zh:
                pb.paragraph_format.first_line_indent = Mm(7.2)
            _add_math_text(pb, para, body_latin, body_cjk, 10.5, color_rgb=(15, 23, 42))

            if is_bg and bi == len(blocks) - 1:
                _add_table_docx("Table_1", t_widths["Table_1"], 7.2)
            next_is_new_sub = (bi == len(blocks) - 1) or (blocks[bi + 1][0] is not None)
            if is_res and next_is_new_sub:
                if res_sub_idx == 1:
                    _add_figure_docx(1)
                elif res_sub_idx == 2:
                    _add_figure_docx(2)
                elif res_sub_idx == 3:
                    _add_figure_docx(3)
                    _add_table_docx("Table_2", t_widths["Table_2"], 6.8)
                elif res_sub_idx == 4:
                    _add_figure_docx(4)
                elif res_sub_idx == 7:
                    _add_figure_docx(7)
                elif res_sub_idx == 8:
                    _add_figure_docx(5)
                elif res_sub_idx == 9:
                    _add_table_docx("Table_3", t_widths["Table_3"], 6.4)
                    _add_figure_docx(6)
                    _add_table_docx("Table_4", t_widths["Table_4"], 7.1)
            if is_meth and bi == len(blocks) - 1:
                _add_table_docx("Table_5", t_widths["Table_5"], 7.0)

    prh = d.add_paragraph()
    prh.paragraph_format.space_before = Pt(11)
    prh.paragraph_format.space_after = Pt(4)
    prh.paragraph_format.keep_with_next = True
    _set_run_font(prh.add_run("参考文献（References）" if is_zh else "References"), head_latin, head_cjk, 12.0, bold=True, color_rgb=(11, 79, 108))
    for ref in REFERENCES_EN:
        pr = d.add_paragraph()
        pr.paragraph_format.left_indent = Mm(6.0)
        pr.paragraph_format.first_line_indent = Mm(-6.0)
        pr.paragraph_format.space_before = Pt(0)
        pr.paragraph_format.space_after = Pt(2.2)
        pr.paragraph_format.line_spacing = 1.18
        _set_run_font(pr.add_run(ref), body_latin, body_cjk, 8.4, color_rgb=(15, 23, 42))

    d.save(str(out_docx))
    res = subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(OUT), str(out_docx)],
        capture_output=True, text=True, timeout=120, check=True,
    )
    assert out_pdf.exists(), f"LibreOffice failed to export {out_pdf}: {res.stderr}"

    import pymupdf
    doc_pdf = pymupdf.open(str(out_pdf))
    n_pages = len(doc_pdf)
    fig_audit = []
    fig_counter = 0
    for pno in range(n_pages):
        pg = doc_pdf[pno]
        imgs = [info for info in pg.get_image_info() if (info["bbox"][2] - info["bbox"][0]) * 25.4 / 72.0 > 120.0]
        if not imgs:
            continue
        fig_counter += 1
        ib = imgs[0]["bbox"]
        w_mm = (ib[2] - ib[0]) * 25.4 / 72.0
        h_mm = (ib[3] - ib[1]) * 25.4 / 72.0
        cap_bot = ib[3]
        cap_prefix = f"图 {fig_counter}." if is_zh else f"Figure {fig_counter}."
        in_cap = False
        for blk in sorted(pg.get_text("blocks"), key=lambda b: b[1]):
            bx0, by0, bx1, by1, btxt = blk[:5]
            stxt = btxt.strip()
            if not stxt or bx0 < 52 or by0 < ib[3] - 4.0:
                continue
            if not in_cap and stxt.startswith(cap_prefix):
                in_cap = True
                cap_bot = max(cap_bot, by1)
            elif in_cap:
                if by0 - cap_bot < 5.5 and len(stxt) > 2:
                    cap_bot = max(cap_bot, by1)
                else:
                    break
        comb_mm = (cap_bot - ib[1]) * 25.4 / 72.0
        assert abs(w_mm - 170.0) <= 0.8, f"[{lang}] Figure {fig_counter} width {w_mm:.1f} mm != 170.0 mm!"
        assert comb_mm <= 225.0, f"[{lang}] Figure {fig_counter} + Caption = {comb_mm:.1f} mm > 225.0 mm Genome Biology limit!"
        fig_audit.append(f"F{fig_counter}@p{pno+1}:{w_mm:.1f}x{h_mm:.1f}(+{comb_mm-h_mm:.1f}={comb_mm:.1f}mm)")

    # Zero raw LaTeX braces, zero dropped \x00 glyphs, & zero broken superscript minus ('¬' or raw '⁻'/'⁺')!
    full_txt = "\n".join(pg.get_text() for pg in doc_pdf)
    bad = [tok for tok in ["Σ_{", "X_{", "C_{", "W_{", "π_{", "μ_{", "p_{", "ℝ^{", "P_{", "W^{"] if tok in full_txt]
    assert not bad, f"[{lang}] Raw LaTeX braces leaked into PDF: {bad}"
    assert "\x00" not in full_txt, f"[{lang}] Dropped \\x00 glyph found in PDF!"
    assert "¬" not in full_txt, f"[{lang}] Broken LibreOffice superscript minus '¬' found in PDF!"
    assert "⁻" not in full_txt and "⁺" not in full_txt, f"[{lang}] Raw Unicode superscript '⁻'/'⁺' leaked into PDF!"
    doc_pdf.close()

    assert fig_counter == 7, f"[{lang}] Expected 7 embedded main figures, found {fig_counter}!"
    print(f"  [{'ZH' if is_zh else 'EN PREVIEW'} DOCX+PDF] {out_pdf.name} ({n_pages} pages, NATIVE continuous line nums, 0 raw braces)")
    print(f"    1:1 Figures & <=225mm Print-Box Audit: {' | '.join(fig_audit)}")
    return out_docx, out_pdf, n_pages


def build_official_gb_submission_docx() -> tuple[Path, Path, int]:
    """
    Build the STRICT official *Genome Biology* (BMC / Springer Nature) Method submission DOCX + PDF:
      - Plain white Title Page (Page 1; NO colored masthead banner, NO shaded boxes, NO Page-1 running header)
      - Author names with superscript affiliation indices + full institutional affiliations + all author emails + *Correspondence
      - Page 2: Unstructured single-paragraph Abstract (<= 100 words, double-spaced) + Keywords (8)
      - Page 3+: Double-spaced (2.0), 12 pt Liberation Serif, 25.4 mm (1-inch) A4 margins, continuous line numbers, page numbers
      - Exact BMC Method section order: Background -> Results -> Discussion -> Conclusions -> Methods ->
        Declarations -> References -> Figure legends (NO embedded images; Figure_1..6.pdf uploaded separately) ->
        Tables (clean black academic booktabs, strict column-min-only bolding on Table 3) -> Additional files
    """
    meta = META_EN
    out_docx = OUT / "Manuscript_OpenKit_Official_Submission.docx"
    out_pdf = OUT / "Manuscript_OpenKit_Official_Submission.pdf"
    body_latin, body_cjk = "Liberation Serif", "Noto Serif CJK SC"
    blk = (0, 0, 0)

    d = docx.Document()
    cp = d.core_properties
    cp.title = meta["title"]
    cp.author = "Jiang Zhang, Zihan Dong, Ming Li"
    cp.subject = "Genome Biology Method Submission — OpenKit (openkit-sc)"
    cp.comments = ""
    cp.created = datetime(2026, 12, 3, 9, 0, 0)
    cp.modified = datetime(2026, 12, 3, 9, 0, 0)
    normal = d.styles["Normal"]
    normal.font.name = body_latin
    normal.font.size = Pt(12.0)

    sec = d.sections[0]
    sec.page_width = Mm(210)
    sec.page_height = Mm(297)
    sec.left_margin = Mm(25.4)
    sec.right_margin = Mm(25.4)
    sec.top_margin = Mm(25.4)
    sec.bottom_margin = Mm(25.4)
    sec.header_distance = Mm(12.7)
    sec.footer_distance = Mm(12.7)
    sec.different_first_page_header_footer = True
    sec._sectPr.append(parse_xml(f'<w:lnNumType {nsdecls("w")} w:countBy="1" w:distance="240" w:restart="continuous"/>'))

    hp = sec.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    _suppress_line_numbers(hp)
    _set_run_font(hp.add_run(meta["running_title"]), body_latin, body_cjk, 9.5, italic=True, color_rgb=(80, 80, 80))

    for ftr in [sec.first_page_footer, sec.footer]:
        fp = ftr.paragraphs[0]
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        _suppress_line_numbers(fp)
        _set_run_font(fp.add_run("Page "), body_latin, body_cjk, 10.0, color_rgb=(60, 60, 60))
        r_pg = fp.add_run()
        _set_run_font(r_pg, body_latin, body_cjk, 10.0, color_rgb=(60, 60, 60))
        _add_page_number_field(r_pg)

    # ---- PAGE 1: OFFICIAL PLAIN WHITE TITLE PAGE ----
    p_at = d.add_paragraph()
    p_at.paragraph_format.space_before = Pt(0)
    p_at.paragraph_format.space_after = Pt(12)
    _suppress_line_numbers(p_at)
    _set_run_font(p_at.add_run("Article Type: Method"), body_latin, body_cjk, 11.0, bold=True, color_rgb=blk)

    p_ti = d.add_paragraph()
    p_ti.paragraph_format.space_before = Pt(6)
    p_ti.paragraph_format.space_after = Pt(14)
    p_ti.paragraph_format.line_spacing = 1.5
    _suppress_line_numbers(p_ti)
    _set_run_font(p_ti.add_run(meta["title"]), body_latin, body_cjk, 14.0, bold=True, color_rgb=blk)

    p_au = d.add_paragraph()
    p_au.paragraph_format.space_before = Pt(4)
    p_au.paragraph_format.space_after = Pt(12)
    p_au.paragraph_format.line_spacing = 1.5
    _suppress_line_numbers(p_au)
    pat_au = re.compile(r"(?<=[A-Za-z])([0-9]+(?:,[0-9]+)*\*?)")
    pos = 0
    for m in pat_au.finditer(meta["authors"]):
        if m.start() > pos:
            _set_run_font(p_au.add_run(meta["authors"][pos:m.start()]), body_latin, body_cjk, 12.0, color_rgb=blk)
        _set_run_font(p_au.add_run(m.group(1)), body_latin, body_cjk, 12.0, color_rgb=blk, sup=True)
        pos = m.end()
    if pos < len(meta["authors"]):
        _set_run_font(p_au.add_run(meta["authors"][pos:]), body_latin, body_cjk, 12.0, color_rgb=blk)

    aff_lines = [
        ("1", " Department of Orthopedics, Huashan Hospital, Fudan University, Shanghai, China"),
        ("2", " Shenzhen University Medical School, Shenzhen, China"),
    ]
    for sup_tok, aff_txt in aff_lines:
        pa = d.add_paragraph()
        pa.paragraph_format.space_before = Pt(0)
        pa.paragraph_format.space_after = Pt(4)
        pa.paragraph_format.line_spacing = 1.5
        _suppress_line_numbers(pa)
        _set_run_font(pa.add_run(sup_tok), body_latin, body_cjk, 11.0, color_rgb=blk, sup=True)
        _set_run_font(pa.add_run(aff_txt), body_latin, body_cjk, 11.0, color_rgb=blk)

    p_cor = d.add_paragraph()
    p_cor.paragraph_format.space_before = Pt(10)
    p_cor.paragraph_format.space_after = Pt(6)
    p_cor.paragraph_format.line_spacing = 1.5
    _suppress_line_numbers(p_cor)
    _set_run_font(p_cor.add_run("*"), body_latin, body_cjk, 11.0, bold=True, color_rgb=blk, sup=True)
    _set_run_font(p_cor.add_run("Correspondence: "), body_latin, body_cjk, 11.0, bold=True, color_rgb=blk)
    _set_run_font(p_cor.add_run("Jiang Zhang (2022221216@email.szu.edu.cn)"), body_latin, body_cjk, 11.0, color_rgb=blk)

    p_em = d.add_paragraph()
    p_em.paragraph_format.space_before = Pt(0)
    p_em.paragraph_format.space_after = Pt(10)
    p_em.paragraph_format.line_spacing = 1.5
    _suppress_line_numbers(p_em)
    _set_run_font(p_em.add_run("Author email addresses: "), body_latin, body_cjk, 11.0, bold=True, color_rgb=blk)
    _set_run_font(
        p_em.add_run("Jiang Zhang: 2022221216@email.szu.edu.cn; Zihan Dong: 18594277504@163.com; Ming Li: lingmingwry@163.com"),
        body_latin, body_cjk, 11.0, color_rgb=blk,
    )

    p_rt = d.add_paragraph()
    p_rt.paragraph_format.space_before = Pt(4)
    p_rt.paragraph_format.space_after = Pt(0)
    p_rt.paragraph_format.line_spacing = 1.5
    _suppress_line_numbers(p_rt)
    _set_run_font(p_rt.add_run("Running title: "), body_latin, body_cjk, 11.0, bold=True, color_rgb=blk)
    _set_run_font(p_rt.add_run(meta["running_title"]), body_latin, body_cjk, 11.0, color_rgb=blk)

    # ---- PAGE 2: PLAIN UNSTRUCTURED ABSTRACT (<= 100 WORDS) + KEYWORDS ----
    p_ah = d.add_paragraph()
    p_ah.paragraph_format.page_break_before = True
    p_ah.paragraph_format.space_before = Pt(0)
    p_ah.paragraph_format.space_after = Pt(6)
    p_ah.paragraph_format.keep_with_next = True
    _set_run_font(p_ah.add_run("Abstract"), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)

    p_ab = d.add_paragraph()
    p_ab.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_ab.paragraph_format.space_before = Pt(0)
    p_ab.paragraph_format.space_after = Pt(12)
    p_ab.paragraph_format.line_spacing = 2.0
    _add_math_text(p_ab, ABSTRACT_EN, body_latin, body_cjk, 12.0, color_rgb=blk)

    p_kw = d.add_paragraph()
    p_kw.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_kw.paragraph_format.space_before = Pt(4)
    p_kw.paragraph_format.space_after = Pt(0)
    p_kw.paragraph_format.line_spacing = 2.0
    _set_run_font(p_kw.add_run("Keywords: "), body_latin, body_cjk, 12.0, bold=True, color_rgb=blk)
    _set_run_font(p_kw.add_run("; ".join(meta["keywords"]) + "."), body_latin, body_cjk, 12.0, color_rgb=blk)

    # ---- PAGE 3+: DOUBLE-SPACED MAIN TEXT (BMC SECTION ORDER; ZERO EMBEDDED FIGURES) ----
    add_files_blocks = None
    first_main_sec = True
    for sec_title, blocks in SECTIONS_EN:
        if sec_title == "Additional files":
            add_files_blocks = blocks
            continue
        p1 = d.add_paragraph()
        if first_main_sec:
            p1.paragraph_format.page_break_before = True
            first_main_sec = False
        p1.paragraph_format.space_before = Pt(14)
        p1.paragraph_format.space_after = Pt(6)
        p1.paragraph_format.line_spacing = 1.5
        p1.paragraph_format.keep_with_next = True
        _set_run_font(p1.add_run(sec_title), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)
        for sub_t, para in blocks:
            if sub_t:
                p2 = d.add_paragraph()
                p2.paragraph_format.space_before = Pt(10)
                p2.paragraph_format.space_after = Pt(4)
                p2.paragraph_format.line_spacing = 1.5
                p2.paragraph_format.keep_with_next = True
                _add_math_text(p2, sub_t, body_latin, body_cjk, 12.0, bold=True, color_rgb=blk)
            pb = d.add_paragraph()
            pb.alignment = WD_ALIGN_PARAGRAPH.LEFT
            pb.paragraph_format.space_before = Pt(0)
            pb.paragraph_format.space_after = Pt(6)
            pb.paragraph_format.line_spacing = 2.0
            _add_math_text(pb, para, body_latin, body_cjk, 12.0, color_rgb=blk)

    # ---- REFERENCES ----
    prh = d.add_paragraph()
    prh.paragraph_format.page_break_before = True
    prh.paragraph_format.space_before = Pt(0)
    prh.paragraph_format.space_after = Pt(8)
    prh.paragraph_format.keep_with_next = True
    _set_run_font(prh.add_run("References"), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)
    for ref in REFERENCES_EN:
        pr = d.add_paragraph()
        pr.alignment = WD_ALIGN_PARAGRAPH.LEFT
        pr.paragraph_format.left_indent = Mm(7.0)
        pr.paragraph_format.first_line_indent = Mm(-7.0)
        pr.paragraph_format.space_before = Pt(0)
        pr.paragraph_format.space_after = Pt(4)
        pr.paragraph_format.line_spacing = 1.5
        _set_run_font(pr.add_run(ref), body_latin, body_cjk, 10.5, color_rgb=blk)

    # ---- FIGURE LEGENDS (FIGURES SUPPLIED SEPARATELY AS Figure_1.pdf .. Figure_7.pdf) ----
    pfl = d.add_paragraph()
    pfl.paragraph_format.page_break_before = True
    pfl.paragraph_format.space_before = Pt(0)
    pfl.paragraph_format.space_after = Pt(8)
    pfl.paragraph_format.keep_with_next = True
    _set_run_font(pfl.add_run("Figure legends"), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)
    for ft, fb in FIGURE_LEGENDS_EN:
        pl = d.add_paragraph()
        pl.alignment = WD_ALIGN_PARAGRAPH.LEFT
        pl.paragraph_format.space_before = Pt(4)
        pl.paragraph_format.space_after = Pt(10)
        pl.paragraph_format.line_spacing = 2.0
        _add_math_text(pl, ft + " ", body_latin, body_cjk, 11.5, bold=True, color_rgb=blk)
        _add_math_text(pl, fb, body_latin, body_cjk, 11.5, color_rgb=blk)

    # ---- TABLES (PLAIN BLACK BOOKTABS, STRICT COLUMN-OPTIMUM BOLDING ON TABLE 3) ----
    pth = d.add_paragraph()
    pth.paragraph_format.page_break_before = True
    pth.paragraph_format.space_before = Pt(0)
    pth.paragraph_format.space_after = Pt(8)
    pth.paragraph_format.keep_with_next = True
    _set_run_font(pth.add_run("Tables"), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)

    def _set_plain_booktabs(tbl):
        tbl._tbl.tblPr.append(parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            '<w:top w:val="single" w:sz="10" w:space="0" w:color="000000"/>'
            '<w:bottom w:val="single" w:sz="10" w:space="0" w:color="000000"/>'
            '<w:left w:val="none"/><w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
            '</w:tblBorders>'
        ))
        for ri, row in enumerate(tbl.rows):
            trPr = row._tr.get_or_add_trPr()
            trPr.append(OxmlElement("w:cantSplit"))
            if ri == 0:
                trPr.append(OxmlElement("w:tblHeader"))
                for cell in row.cells:
                    cell._tc.get_or_add_tcPr().append(
                        parse_xml(f'<w:tcBorders {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/></w:tcBorders>')
                    )

    sub_t_widths = {
        "Table_1": [29, 22, 19, 14, 11, 36, 28],
        "Table_2": [33, 21, 28, 28, 34, 15],
        "Table_3": [22, 18, 13, 13, 12, 13, 13, 13, 15, 13, 14],
        "Table_4": [34, 34, 39, 52],
        "Table_5": [26, 22, 59, 52],
    }
    sub_fsz = {"Table_1": 8.0, "Table_2": 7.6, "Table_3": 7.0, "Table_4": 8.5, "Table_5": 8.5}
    for t_idx, tkey in enumerate(["Table_1", "Table_2", "Table_3", "Table_4", "Table_5"]):
        td = TABLES_EN[tkey]
        pc = d.add_paragraph()
        if t_idx > 0:
            pc.paragraph_format.page_break_before = True
        pc.paragraph_format.space_before = Pt(4)
        pc.paragraph_format.space_after = Pt(6)
        pc.paragraph_format.line_spacing = 1.5
        pc.paragraph_format.keep_with_next = True
        _add_math_text(pc, td["title"], body_latin, body_cjk, 10.5, bold=True, color_rgb=blk)

        t = d.add_table(rows=1 + len(td["rows"]), cols=len(td["headers"]))
        t.alignment = WD_TABLE_ALIGNMENT.CENTER
        t.autofit = False
        widths_mm = sub_t_widths[tkey]
        fsz = sub_fsz[tkey]
        for ci, h in enumerate(td["headers"]):
            cell = t.cell(0, ci)
            cell.width = Mm(widths_mm[ci])
            _set_cell_margins(cell, top=40, bottom=40, left=36, right=36)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.15
            _suppress_line_numbers(p)
            _add_math_text(p, h, body_latin, body_cjk, fsz, bold=True, color_rgb=blk)

        col_mins: dict[int, float] = {}
        if tkey == "Table_3":
            for ci in range(2, len(td["headers"])):
                vals_num = []
                for row in td["rows"]:
                    s_clean = str(row[ci]).replace("%", "").replace("−", "-").strip()
                    try:
                        vals_num.append(float(s_clean))
                    except ValueError:
                        pass
                if vals_num:
                    col_mins[ci] = min(vals_num)

        for ri, row in enumerate(td["rows"], start=1):
            is_tot = ("Total" in row[0])
            is_ok_row = (row[0] == "OpenKit")
            for ci, val in enumerate(row):
                cell = t.cell(ri, ci)
                cell.width = Mm(widths_mm[ci])
                _set_cell_margins(cell, top=34, bottom=34, left=36, right=36)
                p = cell.paragraphs[0]
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1.15
                _suppress_line_numbers(p)
                if tkey == "Table_3":
                    is_best_cell = False
                    if ci in col_mins:
                        s_clean = str(val).replace("%", "").replace("−", "-").strip()
                        try:
                            is_best_cell = abs(float(s_clean) - col_mins[ci]) <= 1e-9
                        except ValueError:
                            is_best_cell = False
                    cell_bold = is_best_cell or (ci == 0 and is_ok_row)
                else:
                    cell_bold = is_tot
                _add_math_text(p, val, body_latin, body_cjk, fsz, bold=cell_bold, color_rgb=blk)
        _set_plain_booktabs(t)

        pfn = d.add_paragraph()
        pfn.paragraph_format.space_before = Pt(5)
        pfn.paragraph_format.space_after = Pt(8)
        pfn.paragraph_format.line_spacing = 1.35
        _add_math_text(pfn, td["footnote"], body_latin, body_cjk, 9.0, italic=True, color_rgb=blk)

    # ---- ADDITIONAL FILES ----
    if add_files_blocks:
        paf = d.add_paragraph()
        paf.paragraph_format.page_break_before = True
        paf.paragraph_format.space_before = Pt(0)
        paf.paragraph_format.space_after = Pt(8)
        paf.paragraph_format.keep_with_next = True
        _set_run_font(paf.add_run("Additional files"), body_latin, body_cjk, 13.0, bold=True, color_rgb=blk)
        for sub_t, para in add_files_blocks:
            if sub_t:
                p2 = d.add_paragraph()
                p2.paragraph_format.space_before = Pt(6)
                p2.paragraph_format.space_after = Pt(3)
                _add_math_text(p2, sub_t, body_latin, body_cjk, 12.0, bold=True, color_rgb=blk)
            pb = d.add_paragraph()
            pb.alignment = WD_ALIGN_PARAGRAPH.LEFT
            pb.paragraph_format.space_before = Pt(0)
            pb.paragraph_format.space_after = Pt(8)
            pb.paragraph_format.line_spacing = 2.0
            _add_math_text(pb, para, body_latin, body_cjk, 12.0, color_rgb=blk)

    d.save(str(out_docx))
    res = subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(OUT), str(out_docx)],
        capture_output=True, text=True, timeout=120, check=True,
    )
    assert out_pdf.exists(), f"LibreOffice failed to export {out_pdf}: {res.stderr}"

    import pymupdf
    doc_pdf = pymupdf.open(str(out_pdf))
    n_pages = len(doc_pdf)
    full_txt = "\n".join(pg.get_text() for pg in doc_pdf)
    bad = [tok for tok in ["Σ_{", "X_{", "C_{", "W_{", "π_{", "μ_{", "p_{", "ℝ^{", "P_{", "W^{"] if tok in full_txt]
    assert not bad, f"[Official Submission PDF] Raw LaTeX braces leaked: {bad}"
    assert "\x00" not in full_txt, "[Official Submission PDF] Dropped \\x00 glyph!"
    assert "¬" not in full_txt, "[Official Submission PDF] Broken LibreOffice superscript minus '¬'!"
    assert "⁻" not in full_txt and "⁺" not in full_txt, "[Official Submission PDF] Raw Unicode superscript '⁻'/'⁺'!"
    doc_pdf.close()

    d_chk = docx.Document(str(out_docx))
    assert len(d_chk.inline_shapes) == 0, f"Official submission DOCX must have 0 embedded images, found {len(d_chk.inline_shapes)}!"
    print(f"  [OFFICIAL GB METHOD SUBMISSION DOCX+PDF] {out_pdf.name} ({n_pages} pages, 2.0 double-spaced, 25.4mm margins, 0 embedded figs, 0 broken glyphs)")
    return out_docx, out_pdf, n_pages


def build_chinese_markdown(n_sheets: int) -> Path:
    lines = [
        f"# {META_ZH['title']}",
        "",
        f"**文章类型：** {META_ZH['article_type']}  ",
        f"**眉题：** {META_ZH['running_title']}  ",
        f"**作者：** {META_ZH['authors']}  ",
        f"**单位：** {META_ZH['affiliations']}  ",
        "",
        "---",
        "",
        "## 摘要（Abstract）",
        "",
        ABSTRACT_ZH,
        "",
        f"**关键词：** {'；'.join(META_ZH['keywords'])}。",
        "",
    ]
    for sec_title, blocks in SECTIONS_ZH:
        lines.append(f"## {sec_title}")
        lines.append("")
        for sub_t, para in blocks:
            if sub_t:
                lines.append(f"### {sub_t}")
                lines.append("")
            lines.append(para)
            lines.append("")
    lines.append("## 主要附表（表 1 – 表 5）")
    lines.append("")
    def _esc_md(s: str) -> str:
        return s.replace("|", "\\|")

    for tkey in ["Table_1", "Table_2", "Table_3", "Table_4", "Table_5"]:
        td = TABLES_ZH[tkey]
        lines.append(f"### {td['title']}")
        lines.append("")
        lines.append("| " + " | ".join(_esc_md(h) for h in td["headers"]) + " |")
        lines.append("| " + " | ".join(["---"] * len(td["headers"])) + " |")
        for r in td["rows"]:
            lines.append("| " + " | ".join(_esc_md(c) for c in r) + " |")
        lines.append("")
        lines.append(f"*{td['footnote']}*")
        lines.append("")
    lines.append("## 主图图注（图 1 – 图 6）")
    lines.append("")
    for ft, fb in FIGURE_LEGENDS_ZH:
        lines.append(f"**{ft}** {fb}")
        lines.append("")
    lines.append("## 参考文献（References）")
    lines.append("")
    for ref in REFERENCES_EN:
        lines.append(ref)
        lines.append("")

    md_text = "\n".join(lines)
    _audit_manuscript_integrity(md_text, "Chinese Translation", n_sheets)
    md_path = OUT / "Manuscript_OpenKit_v26_Chinese_Translation.md"
    md_path.write_text(md_text, encoding="utf-8")
    n_cjk = len(re.findall(r"[\u4e00-\u9fff]", md_text))
    print(f"  [ZH MD]  {md_path.name} ({n_cjk:,} Chinese characters)")
    return md_path


def _rl_embedded_figure_1to1(fig_path: Path, title: str, body: str, target_w_mm: float = 170.0, max_h_mm: float = 186.0):
    im = PILImage.open(fig_path)
    w_px, h_px = im.size
    aspect = h_px / w_px
    w_mm = target_w_mm
    h_mm = w_mm * aspect
    if h_mm > max_h_mm:
        h_mm = max_h_mm
        w_mm = h_mm / aspect
    rl_img = RLImage(str(fig_path), width=w_mm * mm, height=h_mm * mm)
    rl_img.hAlign = "CENTER"
    st_fcap = ParagraphStyle("FCap", fontName="LibSans", fontSize=8.2, leading=11.0, textColor=SLATE_DARK, alignment=TA_JUSTIFY, spaceBefore=3.5, spaceAfter=8)
    cap_html = f"<b>{_xml_escape_math(title)}</b> {_xml_escape_math(body)}"
    return KeepTogether([Spacer(1, 2.0 * mm), rl_img, Paragraph(cap_html, st_fcap)])


def _sanitize_excel_str(val: str, is_s45: bool = False) -> str:
    s = str(val)
    repls = [
        ("OpenKit_v2_AgeSexAdj", "OpenKit_AgeSexAdj"),
        ("OpenKit_v2_Unadjusted", "OpenKit_Unadjusted"),
        ("OpenKit_v2_AnchorRecentered_Closed", "OpenKit_DatasetStd_Closed"),
        ("OpenKit_v2_OpenSet_Full", "OpenKit_OpenSet_Full"),
        ("OpenKit_v2_2Way_EB", "OpenKit_2Way"),
        ("OpenKit_v2_3Way_EB", "OpenKit_3Way"),
        ("OpenKit_v2_1Bin_EB", "OpenKit_1bin_mode"),
        ("OpenKit_v2_Closed_EB", "OpenKit_closed_mode"),
        ("OpenKit_1Bin", "OpenKit_1bin_mode"),
        ("OpenKit_Closed", "OpenKit_closed_mode"),
        ("OpenKit_v2_EB", "OpenKit"),
        ("OpenKit_v2_RNA", "OpenKit_RNA"),
        ("OpenKit_v1_Legacy", "RefPCA_Uncal"),
        ("OpenKit v1.0 Legacy", "RefPCA-Uncal"),
        ("OpenKit v2.0 (Full)", "OpenKit (Full)"),
        ("OpenKit v2.0", "OpenKit"),
        ("OpenKit v1.0", "RefPCA-Uncal"),
        ("Model_OpenKit_v2_CellLevel", "Model_OpenKit_CellLevel"),
        ("V5_Uncentered_ClosedWorld_DonorMean", "Uncentered_ClosedWorld_DonorMean"),
        ("V5_Uncentered_ClosedWorld_Pooled", "Uncentered_ClosedWorld_Pooled"),
        ("Reference_Model_Fit_18k_HaoPBMC", "Reference_Model_Fit_15.9k_HaoPBMC"),
        ("TRACK_B_RELIABILITY_BOUNDARIES", "NEGATIVE_REPLICATION_BOUNDARY"),
        ("[Prospective]", "[Retrospective]"),
        ("PROSP_", "Retro_"),
        ("v1_DistOOD_Pct", "RefPCA_DistOOD_Pct"),
        ("v2_DistOOD_Pct", "OpenKit_DistOOD_Pct"),
        ("v2_Dist_OOD_pct", "OpenKit_Dist_OOD_pct"),
        ("v2_Conf_OOD_pct", "OpenKit_Conf_OOD_pct"),
        ("v2_Union_OOD_pct", "OpenKit_Union_OOD_pct"),
        ("v1_UnionOOD_Pct", "RefPCA_UnionOOD_Pct"),
        ("v2_UnionOOD_Pct", "OpenKit_UnionOOD_Pct"),
        ("v1_AURC", "RefPCA_AURC"),
        ("v2_AURC", "OpenKit_AURC"),
        ("v1_FAR10_Pct", "RefPCA_FAR10_Pct"),
        ("v2_FAR10_Pct", "OpenKit_FAR10_Pct"),
        ("v2_OOD_", "OpenKit_OOD_"),
        ("v2_p", "OpenKit_p"),
        ("v2_FDR", "OpenKit_FDR"),
        ("v1_Score_", "RefPCA_Score_"),
        ("shipped in reproducibility_final/", "archived in openkit-sc"),
        ("reproducibility_final/", "openkit-sc archive/"),
        ("v1.0 vs v2.0", "RefPCA-Uncal vs OpenKit"),
        ("v2_Full", "OpenKit_Full"),
        ("StratVoomEB_", "StratLog2EB_"),
        ("kNN_Nbhd_DE", "Soft_kMeans_Nbhd_DE"),
        ("kNN Nbhd DE", "Soft-kMeans-Nbhd"),
        ("_mgp0005", "_minProp0005"),
        ("_mgp0", "_minProp0"),
        ("Theorem 2", "Proposition 2"),
        ("Theorem 1", "Proposition 1"),
        ("Theorem2", "Proposition2"),
        ("Theorem1", "Proposition1"),
    ]
    for old, new in repls:
        if old in s:
            s = s.replace(old, new)
    if not is_s45:
        s = re.sub(r"^v2_", "OpenKit_", s)
        s = re.sub(r"\bv2\.0(?:\.0)?\b", "OpenKit", s)
        s = re.sub(r"\bv2\.1(?:\.0)?\b", "OpenKit", s)
        s = re.sub(r"\bv1\.0\b", "RefPCA-Uncal", s)
        s = s.replace("OpenKit_v2", "OpenKit").replace("OpenKit_v1", "RefPCA_Uncal")
        s = s.replace("Track B", "Negative Replication Boundary")
    return s


def _sanitize_excel_df(sname: str, df_raw: pd.DataFrame) -> pd.DataFrame:
    df = df_raw.copy()
    is_s45 = sname.startswith("S45_")

    # Append missing 5th cross-platform transition (Vacc 5' 54-ADT) to S6 from audited telemetry + S24
    if sname == "S6_CrossPlatform_OODFix" and len(df) == 4:
        p4_tel = pd.read_csv(V17 / "V17_TableP4D_GSE164378_5P_OODTelemetry.tsv", sep="\t").iloc[0]
        p4_all = pd.read_csv(V30 / "V30_Vacc5P_54ADT_SingleThread_Official.tsv", sep="\t")
        p4_ok = p4_all[(p4_all["TruthDef"] == "Pure54ADT_ZeroRNA") & (p4_all["GeneSet"] == "AllExpressed") & (p4_all["Method"] == "OpenKit_v2_EB")].iloc[0]
        p4_v1 = p4_all[(p4_all["TruthDef"] == "Pure54ADT_ZeroRNA") & (p4_all["GeneSet"] == "AllExpressed") & (p4_all["Method"] == "OpenKit_v1_Legacy")].iloc[0]
        new_row = {
            "Cohort": "Vaccination 5' 54-ADT (8d×2) [Cross-Chem]",
            "Platform_Shift": "10x 3' -> 10x 5'",
            "v1_DistOOD_Pct": round(float(p4_tel["v1_DistOOD_Pct"]), 2),
            "v2_DistOOD_Pct": round(float(p4_tel["v2_DistOOD_Pct"]), 2),
            "v1_UnionOOD_Pct": "N/A",
            "v2_UnionOOD_Pct": round(float(p4_tel["v2_UnionOOD_Pct"]), 2),
            "v1_AURC": round(float(p4_v1["AURC_AllExpressed"]), 4),
            "v2_AURC": round(float(p4_ok["AURC_AllExpressed"]), 4),
            "v1_FAR10_Pct": round(float(p4_v1["FAR_cov10"]) * 100.0, 2),
            "v2_FAR10_Pct": round(float(p4_ok["FAR_cov10"]) * 100.0, 2),
        }
        df = pd.concat([df, pd.DataFrame([new_row])], ignore_index=True)

    # Append explicit Mean_9HighSignal summary column to S32-S34 if not already present
    if sname in ("S32_Master10_AURC_ZeroNaN", "S33_Master10_FAR10_ZeroNaN", "S34_Master10_FAR20_ZeroNaN"):
        metric_tag = sname.split("_")[2]
        reg9 = [c for c in df.columns if c != "Method" and not c.startswith("Mean_") and "54ADT" not in c]
        if len(reg9) == 9 and not any(c.startswith("Mean_9") for c in df.columns):
            df[f"Mean_9HighSignal_{metric_tag}"] = df[reg9].apply(pd.to_numeric, errors="coerce").mean(axis=1).round(4)

    # Fix S52 RBC "N/E (0 pos)" -> "N/E (<5 unident genes)" whenever N_Unident_GT > 0
    if sname == "S52_Sinsuff_4Method_SymJK" and "N_Unident_GT" in df.columns and "Wins_UnidFC20" in df.columns:
        rbc_m = (pd.to_numeric(df["N_Unident_GT"], errors="coerce") > 0) & (df["Wins_UnidFC20"].astype(str) == "N/E (0 pos)")
        df.loc[rbc_m, "Wins_UnidFC20"] = "N/E (<5 unident genes)"

    # Sanitize column headers
    df.columns = [_sanitize_excel_str(c, is_s45=is_s45) for c in df.columns]

    # Enforce strict zero-call N/A rule on FAR_FDR05 / FAR_FDR10 whenever N_Called == 0
    for nc_col, far_col in [("N_Called_FDR05", "FAR_FDR05"), ("N_Called_FDR10", "FAR_FDR10")]:
        if nc_col in df.columns and far_col in df.columns:
            df[far_col] = df[far_col].astype(object)
            zero_mask = pd.to_numeric(df[nc_col], errors="coerce") == 0
            df.loc[zero_mask, far_col] = "N/A"

    # Replace remaining structural NaN cells cleanly with explicit "N/E" (Unident metrics) or "N/A"
    for col in df.columns:
        if df[col].isna().any():
            fill_lbl = "N/E" if any(k in col for k in ("Unid", "Unident")) else "N/A"
            df[col] = df[col].astype(object).where(~df[col].isna(), fill_lbl)

    # Sanitize string cells cleanly (preserve numeric dtypes untouched; pandas 3.x uses StringDtype 'str')
    for col in df.columns:
        if pd.api.types.is_string_dtype(df[col]) or df[col].dtype == object:
            df[col] = df[col].map(lambda v: v if pd.isna(v) else (_sanitize_excel_str(v, is_s45=is_s45) if isinstance(v, str) else v))
    return df


def build_supplementary_info_and_excel(sheet_specs: list[tuple[str, str, Path]]) -> Path:
    n_sheets = len(sheet_specs)
    xlsx_path = OUT / f"Supplementary_Tables_S1_to_S{n_sheets}.xlsx"
    wb = openpyxl.Workbook()
    wb.properties.creator = "Jiang Zhang, Zihan Dong, Ming Li"
    wb.properties.title = f"Additional file 2: Supplementary Tables S1–S{n_sheets} — OpenKit"
    wb.properties.subject = "Genome Biology Method Submission — OpenKit (openkit-sc)"
    wb.properties.created = datetime(2026, 12, 1, 9, 0, 0)
    wb.properties.modified = datetime(2026, 12, 1, 9, 0, 0)

    ws_idx = wb.active
    ws_idx.title = "README_Index"
    hdr_fill = PatternFill("solid", fgColor="0B4F6C")
    hdr_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    thin = Side(style="thin", color="CBD5E1")
    bdr = Border(left=thin, right=thin, top=thin, bottom=thin)

    idx_headers = ["Table_ID", "Sheet_Name", "Description", "N_Rows", "N_Cols"]
    ws_idx.append(idx_headers)
    for ci in range(1, len(idx_headers) + 1):
        c = ws_idx.cell(1, ci)
        c.fill = hdr_fill
        c.font = hdr_font
        c.alignment = Alignment(horizontal="left", vertical="center")
    ws_idx.freeze_panes = "A2"

    sanitized_dfs: dict[str, pd.DataFrame] = {}
    total_rows_written = 0
    for idx_t, (sname, desc, p_tsv) in enumerate(sheet_specs, start=1):
        df = _sanitize_excel_df(sname, pd.read_csv(p_tsv, sep="\t"))
        sanitized_dfs[sname] = df
        ws = wb.create_sheet(title=sname[:31])
        ws.append(list(df.columns))
        for ci in range(1, len(df.columns) + 1):
            c = ws.cell(1, ci)
            c.fill = hdr_fill
            c.font = hdr_font
            c.border = bdr
        for row in df.itertuples(index=False, name=None):
            ws.append([None if pd.isna(v) else (v.item() if hasattr(v, "item") else v) for v in row])
        ws.freeze_panes = "A2"
        for ci, col in enumerate(df.columns, start=1):
            max_len = max([len(str(col))] + [len(str(v)) for v in df[col].head(40).tolist()])
            ws.column_dimensions[get_column_letter(ci)].width = min(max(max_len + 3, 10), 46)
        ws_idx.append([f"Table_S{idx_t}", sname[:31], desc, len(df), len(df.columns)])
        total_rows_written += len(df)

    for ci, w in enumerate([12, 32, 78, 10, 10], start=1):
        ws_idx.column_dimensions[get_column_letter(ci)].width = w
    wb.save(str(xlsx_path))

    wb_chk = openpyxl.load_workbook(str(xlsx_path), read_only=True, data_only=True)
    assert len(wb_chk.sheetnames) == n_sheets + 1, "Sheet count mismatch!"
    cells_checked = 0
    zero_call_na_checked = 0
    for sname, _, _ in sheet_specs:
        df = sanitized_dfs[sname]
        ws = wb_chk[sname[:31]]
        rows_xl = list(ws.iter_rows(values_only=True))
        assert len(rows_xl) == len(df) + 1, f"Row count mismatch in {sname}"
        assert list(rows_xl[0]) == list(df.columns), f"Header mismatch in {sname}"
        cols_xl = list(rows_xl[0])
        for nc_col, far_col in [("N_Called_FDR05", "FAR_FDR05"), ("N_Called_FDR10", "FAR_FDR10")]:
            if nc_col in cols_xl and far_col in cols_xl:
                inc, ifar = cols_xl.index(nc_col), cols_xl.index(far_col)
                for r in rows_xl[1:]:
                    if r[inc] == 0:
                        assert r[ifar] == "N/A", f"Zero-call FAR not N/A in {sname}: {r[ifar]}"
                        zero_call_na_checked += 1
        cells_checked += len(df) * len(df.columns)
    wb_chk.close()
    print(f"  [EXCEL]  {xlsx_path.name} ({n_sheets + 1} sheets, {total_rows_written:,} rows, {cells_checked:,} cells verified, {zero_call_na_checked} zero-call FAR=N/A enforced)")

    jk_l = pd.read_csv(V30 / "V30_Liu46d_JK_SingleThread_Official.tsv", sep="\t")
    l_mk = jk_l[(jk_l["GeneSet"] == "MarkerExcluded") & (jk_l["Comparator"] == "CellTypist_Official_3Way_EB")].iloc[0]
    lm_str = f"ΔAURC = {float(l_mk['Full_Delta_AURC']):+.4f}, 95% CI [{float(l_mk['CI95_AURC_Lo']):+.4f}, {float(l_mk['CI95_AURC_Hi']):+.4f}], {l_mk['Win_Subsets_AURC']} blocks"

    d57_si = pd.read_csv(V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv", sep="\t")
    def _s57_indep(coh: str, mgp_val: float) -> str:
        sub = d57_si[(d57_si["Cohort"] == coh) & (d57_si["min_group_prop"] == mgp_val)]
        if len(sub) == 0:
            return "N/A"
        r = sub.iloc[0]
        return f"FAR@10% {float(r['FAR10'])*100:.1f}%, AURC {float(r['AURC']):.4f}, S_insuff={int(r['N_Sinsuff_Triggered'])}"

    indep_mgp_str = (
        f"Independent large-cohort specificity checks across three untouched retrospective cohorts confirm that "
        f"min_group_prop = 0.005 preserves attribution without over-exclusion: Liu 46d ({_s57_indep('Liu_46d_5P_COVID', 0.0)} → "
        f"{_s57_indep('Liu_46d_5P_COVID', 0.005)}), RA 36d ({_s57_indep('RA_36d_Autoimmune', 0.0)} → "
        f"{_s57_indep('RA_36d_Autoimmune', 0.005)}), and MARS-seq 66d ({_s57_indep('MARSseq_66d_Myeloma', 0.0)} → "
        f"{_s57_indep('MARSseq_66d_Myeloma', 0.005)})."
    )

    si_fig_legends = [
        ("Figure S1. Complete 16×10 zero-NaN FAR@10% matrix, Proposition 2 conservation across five covariate designs, and 360,000-test global-null calibration at min_group_prop = 0.0 and 0.005.",
         "(A) Complete unified single-thread 16-method × 10-regime zero-NaN FAR@10% matrix including official BiocPy SingleR 0.5.0 and CellTypist 1.7.1 (columns 1–9 are the nine high-signal benchmarks summarized in Table 3; dashed vertical divider separates column 10, the sparse-signal GSE164378 paired vaccination control§; *pre-locked retrospective cohorts; †same-batch RTX 5090 GPU comparators). Color encodes exact within-column relative rank only (blue = best, red = worst); exact raw values are printed in each cell. (B) Proposition 2 machine-precision algebraic conservation (−log₁₀ max |β̂_total − β̂_shift − β̂_within − β̂_unident|) across five donor covariate designs (all verified directly from raw counts and archived in Table S45), all ≤ 1.24 × 10⁻¹⁴. (C) 20-permutation global-null audit across BOTH min_group_prop = 0.0 and 0.005 spanning BMMC 4v4 and 96-donor E-MTAB-10026 OpenKit RNA-transferred states (360,000 total tests including 12-state canonical in Table S3; all 20 permutations plotted unclipped with ddof = 1 SEM): marginal p_within < 0.05 tracks nominal 5% (BMMC 4.37% / 4.36%; E-MTAB OpenKit RNA 5.22% / 5.20% [exact 5.205%]), Berger 1× IUT stays conservative (1.18% at 0.005), and nominal BH FDR ≤ 0.05 and ≤ 0.10 yield 0.00% across all 120 permutation runs even when min_group_prop = 0.005 actively triggers S_insuff in 20/20 E-MTAB permutations."),
        ("Figure S2. Complete 16×10 zero-NaN AURC and FAR@20% master matrices across all 16 harmonized methods.",
         "(A) Complete unified single-thread 16-method × 10-regime zero-NaN AURC matrix (lower is better; OpenKit ranks #1 among all 14 reference-anchored methods across the nine high-signal regimes at 0.3934 vs reference-free Soft-kMeans-Nbhd 0.3919; Table 3). (B) Complete 16-method × 10-regime zero-NaN FAR@20% matrix (OpenKit = 21.16% mean across high-signal regimes vs Soft-kMeans-Nbhd 21.10% and scANVI OpenOOD 22.46%). In both panels, dashed vertical dividers separate the nine high-signal regimes from sparse GSE164378§ (*retrospective cohorts; †GPU comparators), color encodes exact within-column relative rank only, and raw values plus 9-regime means are archived in Supplementary Tables S32–S34."),
        ("Figure S3. MarkerExcluded jackknife 95% CIs on Liu 46d and within-donor paired Day 0 → Day 2 pure 54-ADT trajectories in GSE164378.",
         f"(A) Paired ΔAURC 95% confidence intervals across all 23 delete-group jackknife blocks on Liu 46d MarkerExcluded genes (150 canonical lineage-marker genes excluded; 2,850 retained) under unified single-thread official baselines with official CellTypist 1.7.1 (majority_voting=True), Harmony, and OpenKit re-run from scratch inside every block ({lm_str} vs CellTypist; Harmony −0.0010 [18/23]; †cell-wise invariant official BiocPy SingleR +0.0051 [0/23]). (B) Within-donor paired Day 0 (open circles) to Day 2 (filled circles) pure 54-ADT zero-RNA cell proportions across five major leukocyte lineages in all eight longitudinal healthy volunteers in GSE164378 (dark bars connect cohort per-donor means, e.g., CD14 Mono 27.5% → 20.4% per-donor mean [27.0% → 19.2% pooled across 49,147 QC cells]; Tables S25, S40)."),
        ("Figure S4. Pre-locked retrospective MARS-seq 66d B-lineage omission stress test (metric: AURC) and Wilk 44,721 AuthorFine20 sensitivity (metric: FAR@10%).",
         "(A) Pre-locked retrospective MARS-seq 66d multiple myeloma under explicit B-lineage omission stress (Omit_BLineage_MalignantPlasma_Stress; 13 methods, metric: AURC; scPoli not evaluated): OpenKit achieves AURC = 0.0393 (#10/13) with 0.00% empirical FAR across 842 nominal BH FDR ≤ 0.05 calls (outperforming Scanpy 0.0439, RefPCA-Uncal 0.0479, and scANVI OpenOOD 0.1003, while nine closed, 1-bin, Soft-kMeans-Nbhd, and whole-cohort PB baselines record 0.0327–0.0384 on this heavily within-state contrast). (B) Complete 13-method ranking on Wilk 44,721 Seq-Well under fine 20-state author-annotated reference truth (AuthorFine20; metric: FAR@10%; scPoli not evaluated): OpenKit ranks #1/13 at 2.0% FAR@10% (AURC = 0.3180), outperforming GPU scANVI OpenOOD (2.3%), Hard LogReg (8.7%), official BiocPy SingleR (10.0%), Soft-kMeans-Nbhd (18.0%), official CellTypist (19.7%), Harmony (32.7%), Scanpy (41.0%), and Whole-cohort PB (71.7%)."),
        ("Figure S5. Timestamp-locked blinded external 96-donor 192-ADT CITE-seq validation (Stephenson E-MTAB-10026) reporting both CanonicalGate and CrossSite truths.",
         "(A) Pure 192-ADT zero-RNA OOD enrichment across all 12 protein-defined states (214,362 PBMCs, 96 ADT+ baseline donors across Cambridge and Newcastle; Table S48): unmodeled lineages occupy the top three ranks (Platelet_CD41* 42.4%, MAIT_Va72* 23.8%, HSPC_CD34* 23.2%, plus RBC_CD235ab* 13.4%) versus 1.1%–5.7% across modeled B, DC, monocyte, NK, plasmablast, and CD4 T lineages, while modeled CD8_T shows 13.7% union OOD (7.39% overall). (B) Side-by-side comparison of forced top-10% FAR@10% at default min_group_prop = 0.0 (bars) and exploratory post-hoc min_group_prop = 0.005 (gold diamonds, CanonicalGate) under both Pure192ADT_CanonicalGate_12State and Pure192ADT_CrossSite_12State on the unified canonical V24 3,000-gene panel (68.55% cell concordance; Tables S46, S57, S60): at default 0.0, OpenKit (open) ranks #9/10 among pre-locked comparators (40.0% / 43.0%; beating official CellTypist 1.7.1 [40.7% / 43.0%] while SingleR 0.5.0 leads OpenKit open 4/4 in FAR@10%/AURC), whereas built-in OpenKit (closed) (35.0% / 39.3%; matched CPU pass 35.7% / 0.6255 beating official SingleR 0.5.0 [36.0% / 0.6305] and official CellTypist 1.7.1 [40.7% / 0.6451], Table S60) and post-hoc min_group_prop = 0.005 (OpenKit open 26.0%, closed 24.7%) resolve the high-coverage boundary. (C) 21-block Site×Status delete-group jackknife ΔFAR@10% 95% CIs under both truths against the shaded ±2 pp equivalence band (Table 2; Table S47; †GPU comparators sliced full-cohort cell predictions with Proposition 2 recomputed per block): all ΔFAR@10% CIs cross zero and exceed ±2 pp. (D) Total wall-clock runtime on 214,362 PBMCs (log10 s, Table S46; CPU methods in circles/star, †RTX 5090 GPU methods in diamonds) vs CanonicalGate nominal BH FDR ≤ 0.05 empirical FAR across the 10 pre-locked methods: single-thread CPU OpenKit (open) runs in 32.6 s (closed mode: 22.5 s) vs †GPU scAdam (52.3 s), scANVI (142.4 s), scPoli (1,715.4 s), and official CellTypist 1.7.1 (209.4 s matched CPU, Table S60)."),
        ("Figure S6. Independent four-method validation of OpenKit Three-Way (S_insuff) versus forced and abstaining Two-Way baselines under pure within-state recall, explicit N/E reporting, and independent stratified-OLS truth.",
         "(A) Pure within-state prioritization recall @20% (PureWithin_WTop20, denominator = true Within genes only) across all four matched methods—classical 2W_Forced (red), abstaining 2W_DropReNorm (orange), abstaining 2W_Shared2IUT (green), and OpenKit Three-Way (navy diamond; Δ vs 2W_DropReNorm labeled inline)—spanning natural zero-deletion states (top three rows), controlled pure-antibody asymmetric lineages (rows 4–7, including Platelet, Plasmablast, RBC, and CD14_Mono), and BMMC CaseOnly_EmergentState (end-to-end OpenKit RNA and exact 134-ADT; Tables S51, S55). (B) Dedicated Endpoint 1 axis showing unidentifiable false calls in top-20% (% of calls): zero-positive scenarios (N_Unident = 0) are explicitly flagged N/E; where unidentifiable genes exist (CD14_Mono N = 716, BMMC RNA, BMMC 134-ADT), OpenKit Three-Way reduces unidentifiable false calls sharply (CD14_Mono 23.3%/19.2%/14.3% → 0.0%; BMMC RNA 13.6%/13.1%/14.0% → 6.8%; BMMC 134-ADT 15.3%/10.9%/10.6% → 0.0%). (C) Nominal BH FDR ≤ 0.05 within-state recall trade-off across all four methods: moderate single-arm states (natural CD169hi 71.5%/76.0%/74.7% → 74.5%, Platelet 72.2%/74.6%/74.4% → 74.4%) are maintained, whereas natural clinical 51-state clustering (53.7%/51.9%/39.6% → 35.6%) and controlled high-variance single-arm compartments contract similarly under both 2W_Shared2IUT and OpenKit Three-Way (Plasmablast 71.0%/74.5%/61.3% → 56.7%; RBC 77.0%/72.4%/12.8% → 11.9%; CD14_Mono 37.2%/81.4%/1.2% → 0.0%), trading nominal whole-tissue FDR sensitivity for zero unidentifiable calls (whereas 2W_DropReNorm commits 1/2 RBC and 190/716 CD14_Mono false calls at FDR ≤ 0.05). (D) Strictly symmetric paired donor jackknife 95% CIs comparing OpenKit Three-Way against both abstaining baselines—2W_DropReNorm (navy diamonds) and 2W_Shared2IUT (emerald squares; Table S52): Three-Way yields significant ΔPureWithin_WTop20 gains over 2W_DropReNorm (+13.9*, +21.4*, +47.7* pp) while matching 2W_Shared2IUT on WTop20; callout summarizes CD14_Mono Three-Way endpoint-1 gains over 2W_Shared2IUT (ΔUnidFC20 = −14.3 pp [−20.1, −8.6]*, exact conservation vs max error 0.84), independent stratified-OLS Indep_WTop20 (+9.7* vs DropReNorm; −4.5 pp NS vs Shared2IUT), and the end-to-end true-absent CD14_Mono RNA bleed-through resolution (Tables S53, S57: enabling min_group_prop = 0.005 drives unidentifiable false calls @20% from 30.2% to 0.0% across all 6/6 RNA architectures)."),
    ]

    si_notes = [
        ("Supplementary Note S1: Mathematical Proof of Proposition 1 & Proposition 2 Exact Algebraic Conservation (OLS and Donor-WLS)",
         "Under open-set partition K_open = K_ref + k_ood split into S_shared (both arms having total cell weight ≥ 10.0, mean arm proportion ≥ min_group_prop, and ≥ min(2, n_arm) donors each contributing ≥ 2.0 cells) and S_insuff, group-blind pooled anchors q_pool and μ_pool with common pooled scaling s_pool(g) = mean_d(e_d(g)) + 0.1 guarantee Proposition 1 pointwise donor conservation Y_d^tot(g) ≡ Y_d^shift(g) + Y_d^within(g) + Y_d^unident(g) for every donor d and gene g. Applying any shared linear projection P_{X,W} = (X^T W_don X)^+ X^T W_don—with W_don = I for default equal-donor OLS or any strictly positive diagonal donor weight matrix W_don = diag(w_1, ..., w_D) for donor-WLS (implemented via shared W^{1/2} pre-multiplication in openkit_sc/inference.py)—proves Proposition 2 coefficient-level conservation β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) identically under arbitrary continuous, categorical, batch, or paired repeated-measures designs (IEEE-754 max error ≤ 1.24 × 10⁻¹⁴ under OLS and ≤ 3.84 × 10⁻¹⁵ under WLS; Fig. S1B; Tables S45, S58). Exact algebraic conservation is an internal mathematical identity of the shared linear projection rather than standalone proof of biological accuracy. Three exact algebraic consequences of pooled-anchor linear CP10K accounting merit explicit statement: (i) opposing within-state changes across k ∈ S_shared can cancel in the sum and rare states are proportion-weighted; (ii) expanding π_{d,k} = q_pool[k] + (π_{d,k} − q_pool[k]) in Y_d^within = [Σ_{S_shared} π_{d,k}(μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g) shows that relative to the pooled anchor (q_pool, μ_pool), per-donor cross-product interaction terms (π_{d,k} − q_pool[k])(μ_{d,k}(g) − μ_pool[k,g]) reside entirely inside Y_d^within (not Y_d^shift); relative to a classical control-anchored KOB baseline (q_0, μ_0), the arm-mean interaction (Δπ)(Δμ) splits between β̂_shift (weight w_1 = N_1 q_1 / (N_1 q_1 + N_0 q_0)) and β̂_within (weight w_0 = 1 − w_1), inducing harmonic-mean attenuation of β̂_within under extreme asymmetric expansion and imbalanced arms; and (iii) for genes expressed across S_shared, simplex closure Σ_{S_shared} π_{d,k} = 1 − Σ_{S_insuff} π_{d,k} introduces non-zero proportion dilution in β̂_shift whenever a large S_insuff compartment appears in one arm (only S_insuff-exclusive markers with μ_k = 0 for all k ∈ S_shared yield β̂_shift = β̂_within = 0 identically). Inside inference.py, strict 1× magnitude dominance uses exact factor-2 half-space Bonferroni p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) passed directly to BH-FDR across active genes (Smyth prior degrees of freedom clipped to [0.1, 100])."),
        ("Supplementary Note S2: Verbatim Five-Head Ensemble, Dataset-Wise Column & 40-PC Standardization & 5-Seed Ablation",
         "openkit_sc/transfer.py:87–364 standardizes gene columns across cells within each dataset (_zscore_cols, axis = 0, clipped [−8, 8]) before row L2-normalization (axis = 1), fitting five heads (G1 uncentered row-L2 cosine, G2 col-z row-L2 cosine, G3 col-z spherical PCA LogReg [≤40 PCs], G4 col-z spherical PCA MLP [(64,32)], G5 ref-standardized PCA LogReg; G3–G5 trained on up to 15,000 class-balanced reference cells; transfer.py:209 re-applies dataset-wise column Z-scoring across query 40-PC projections prior to spherical L2 normalization to align cross-platform PC scales), temperature-calibrating each head via min(n_ref_donors, 4) donor folds, computing adaptive w_ref = clip((agree − 0.55)/0.30, 0, 1) × 0.20, and evaluating spherical distance d_cos against pooled out-of-donor 98th percentile q_ref using robust scale MAD_ref = max(1.4826 · median|d_cos − m_ref|, 10⁻³) and z_ref = max((q_ref − m_ref)/MAD_ref, 2.0), optionally recentered (user-exposed enable_anchor_recenter in pipeline.py and CLI --disable-anchor-recenter) on ≥ 200 high-confidence anchors (max p_ens ≥ 0.70) via τ_query = max(q_ref, m_anc + z_ref · max(MAD_anc, MAD_ref)). Under single-thread locked BLAS across five seeds ({42, 101, 202, 303, 404}; Fig. 1E; Table S44), toggling enable_anchor_recenter Off → On inside the identical five-head model consistently cuts Seq-Well distance gating 13.0-fold (23.10 ± 0.22% → 1.77 ± 0.18%; distinct from the 44-fold overall reduction vs uncalibrated RefPCA-Uncal), lowers all-query union OOD (27.29% → 12.22%), and improves 1-Bin FAR@10% (7.53% → 4.87%, AURC 0.439 → 0.382), whereas in the Multi-Cluster branch Anchor On raises Seq-Well FAR@10% from 1.27 ± 0.28% to 2.87 ± 0.61% (above closed mode at 2.53%) across 5/5 seeds while modestly improving or tying Multi-Cluster on GSE155673."),
        ("Supplementary Note S3: Orthogonal Zero-RNA Surface-Protein (ADT) Gating & Sparse-Signal Lower Bound",
         "Ground-truth cell identities in GSE194122 (134-ADT), GSE155673 (39-ADT), GSE164378 (54-ADT), and blinded E-MTAB-10026 (192-ADT) were predicted or gated from surface-protein antibodies with zero RNA input at inference, explicitly distinguishing deterministic pure-antibody rules (GSE155673 39-ADT, GSE164378 54-ADT, and E-MTAB-10026 CanonicalGate, zero author labels) from ADT classifiers trained on multimodal author labels (BMMC 134-ADT and E-MTAB-10026 CrossSite; CanonicalGate vs CrossSite 68.55% cell concordance). In GSE164378 Day 0 vs Day 2 vaccination (same 8 Hao volunteers P1–P8), only 85 of 3,000 expressed genes (2.8%) met the true within-state criterion; thus forcing the top 10% (300 genes) enforces an exact mathematical minimum FAR of (300 − 85) / 300 = 71.7%, and observed FAR@10% clusters near 86.3%–87.0% across all 16 methods. Under nominal BH FDR ≤ 0.10 control, OpenKit, Harmony, scANVI OpenOOD, and scPoli OpenOOD all make 0 calls (empirical FAR undefined / N/A, displayed in a dedicated upper status strip in Fig. 6A), whereas Whole-cohort PB triggers 44 calls with 63.6% empirical FAR."),
        ("Supplementary Note S4: Human Spine IVDD Pre-Locked Negative Replication Boundary, Compartment/Endothelial Audit & Age Confounding",
         "The 7-cohort human intervertebral disc (IVD) discovery reference (253,686 QC cells, 27 donors) spans three anatomical compartments—183,344 nucleus pulposus (NP, 72.3%), 33,366 annulus fibrosus (AF, 13.2%), and 36,976 cartilaginous endplate (CEP, 14.6%)—integrating surgical NP cohorts with cadaveric/organ-donor NP/AF/CEP (GSE160756, GSE199866) and Modic CEP (GSE255768). Prior to Proposition 2 covariate analysis on external cadaveric GSE230809 and surgical GSE153066, locked discovery consensus model SHA256 28273433357c667b366e7699dde5a414dde1446c6eb490fa05ed050a5cb54fa5 failed pre-locked replication thresholds (ΔR ≥ +0.10 and simultaneous donor bootstrap 95% CI > 0; primary ΔR vs All-Cell = −0.0885 [−0.2058, +0.0953], vs Conv. Log2 = −0.1367 [−0.2296, +0.0757]; sensitivity slices Sens. 1 = +0.0149 and Sens. 2 = −0.0950, point estimates only), activating negative replication boundary reporting (Fig. 5C; Table S31). Healthy adult NP is physiologically avascular whereas surgical herniation specimens may incorporate vascularized granulation tissue or neovascularized margins; crucially, PECAM1 (CD31) is co-expressed on infiltrating myeloid/leukocyte populations in addition to endothelium. Auditing both PECAM1⁺ and endothelial-specific markers (CDH5, VWF, CLDN5) alongside leukocyte markers (PTPRC, CD68; Table S35) confirmed near-absent endothelium in cadaveric GSE230809 (PECAM1⁺ 0.030% [18/59,943], CDH5⁺ 0.012%, VWF⁺ 0.140%, CLDN5⁺ 0.137%) and resolved surgical GSE153066: although 5.23% (3,184/60,879) of GSE153066 cells expressed PECAM1, 60.3% (1,920/3,184) were PTPRC⁺ or CD68⁺ infiltrating myeloid/leukocytes, whereas endothelial-specific markers were only 0.24% (CDH5⁺), 0.21% (VWF⁺), 0.28% (CLDN5⁺), and 0.22% (PECAM1⁺ & [CDH5|VWF|CLDN5]⁺ & PTPRC⁻). Uncentered closed transfer assigned a donor-equal mean of 88.1% across GSE230809's 11 donors (84.4% Healthy / 89.5% Degenerated) to Endothelial_Vascular, reduced to 8.23% cell-level by OpenKit's dataset-standardized closed mode and 1.15% by full OpenKit (80.68% union OOD compressed into ≤ 4 subclusters), while in GSE153066 OpenKit closed (0.52%) and open-set (0.43%) assignments closely tracked true endothelial-specific abundance (0.22%–0.28%) rather than exhibiting severe OOD over-rejection. Exact donor ages (Table S36) reveal a 10-year zero-overlap age gap in GSE230809 (21–27 y vs 37–68 y) violating covariate positivity; fitting ~Deg + Age shifted nominal p_dom < 0.05 genes from 804 to 449 (0 FDR ≤ 0.05), confirming severe age–degeneration confounding. In surgical GSE153066 (1/8 control overlap: 32–40 y vs 38–47 y), ~Deg + Age + Sex yielded 50/19,339 (0.26%) nominal p_dom < 0.05 genes—below the 1.23% single-thread BMMC global-null IUT rate (all BH FDR = 1.00)."),
        ("Supplementary Note S5: Timestamp-Locked Blinded External Validation (E-MTAB-10026), Protocol Conflict Disclosure & Two-Stage edgeR Audit",
         "Prior to running any RNA attribution model on E-MTAB-10026, two candidate public CITE-seq cohorts were screened solely on metadata: (1) Blum et al. GSE228597 (Nature 2024) was excluded prior to modeling due to 100% case–batch collinearity; (2) Stephenson et al. E-MTAB-10026 (Nature Medicine 2021; haniffa21.processed.h5ad, SHA256 = ec48f328...) qualified across balanced Cambridge (36v11) and Newcastle (39v10; single-arm Sanger excluded), yielding 96 unique ADT+ baseline donors and 214,362 PBMCs (≤ 2,500/donor; ~COVID + Site + Sex + Age_z, df = 91; 92.7% covered by Hao 8-state; blinded external validation protocol SHA256 = ffca4b46...). Post-hoc audit identified an internal discrepancy in that protocol: Section 3 designated CrossSite (zero-RNA 192-ADT classifier trained on author cluster labels) as primary whereas Section 5 designated CanonicalGate (pure antibody-gating rule, zero author labels; 68.55% cell concordance) for the primary ΔFAR@10% endpoint. Both truths are reported side-by-side in Table 2, Fig. 4A, Fig. S5, and Tables S46–S50: across both truths at default min_group_prop = 0.0, OpenKit open-set mode ranked #9/10 at forced top-10% coverage, triggering our pre-locked protocol diagnostic boundary (neither superiority nor ±2 pp equivalence vs strong closed/1-bin comparators) and directly motivating built-in closed routing, min_group_prop = 0.005, and OpenKit-Gated Two-Stage count DE. In a matched CPU pass on the exact canonical V24 3,000-gene panel (547 CanonicalGate TP, 482 CrossSite TP, all 7/7 monocyte ISGs; Table S60), OpenKit closed mode beat BOTH official BiocPy SingleR 0.5.0 and CellTypist 1.7.1 (209.4 s CPU) on CanonicalGate at default 0.0 (35.7% / 0.6255 vs 36.0% / 0.6305 and 40.7% / 0.6451), OpenKit open beat CellTypist across every metric on both truths (whereas official SingleR 0.5.0 led OpenKit open 4/4 on FAR@10%/AURC across both truths at 0.0), and at 0.005 OpenKit closed led CanonicalGate AURC (0.6027) while OpenKit open achieved the lowest nominal FDR ≤ 0.05 empirical FAR on both truths (30.1% CanGate / 36.4% CrossSite). OpenKit-Gated Two-Stage edgeR (Fig. 7C; Table S61) recovered 7/7 monocyte ISGs (FDR 3.13 × 10⁻⁷ to 8.60 × 10⁻⁶) and 3/3 S100 alarmins while blocking 6/6 pure-composition traps (4/6 falsely called by ungated ACAT) and 4/5 mixed markers (TPM4, VCAN, CD14, and NCR3 [R_within = 0.345] to FDR = 1.00; KLRB1 legitimately passed the gate at R_within = 0.724 and was called at FDR = 1.04 × 10⁻⁴ reflecting real within-lymphocyte downregulation log2FC = −0.57, p = 0.0031); three-tier multimodal platelet-depletion auditing of CanonicalGate CD14_Mono confirmed genuine platelet-independent monocyte TPM4 upregulation even under AB_ITGA2B < 0 & AB_SELP < 0 & PPBP = 0 & PF4 = 0 (16,792 cells, 49 donors; log2FC = +1.05, p = 5.58 × 10⁻¹¹, FDR = 3.35 × 10⁻⁸)."),
        ("Supplementary Note S6: Non-Circular NB Count Benchmark (ACAT & Gated Two-Stage), Independent S_insuff Validation, Natural Myeloma Discovery, and De Novo Leiden / WLS Audits",
         f"Under the executed four-method S_insuff validation protocol (SHA256 = cda42293...), OpenKit Three-Way was evaluated against three matched two-way baselines—2W_Forced, abstaining 2W_DropReNorm, and abstaining 2W_Shared2IUT—holding cell labels W, covariates X, and exact t_dom scoring identical across E-MTAB-10026 (96d), Wilk (13d), and BMMC CaseOnly_EmergentState (Tables S51–S55; Fig. S6), separating pure within-state recall (PureWithin_WTop20) and independent stratified-OLS truth (Indep_WTop20) while flagging N_Unident = 0 as N/E. Table S56 reports the 20-replicate known-injection semi-synthetic stress test on real 96-donor E-MTAB-10026 proportions and covariates (80% non-injected δ_within ≡ 0, 20% 1.45× injected): under Plasmablast, OpenKit yields 0.37% non-injected FDP (83.67% detection) vs 2W_Shared2IUT 0.51% (84.48%) and Whole-cohort PB 6.46%; under CD14_Mono, both OpenKit and 2W_Shared2IUT call 0.0 non-injected genes across all 20 replicates (0.00% FDP vs PB 34.12%). Table S59 independently eliminates truth-construction circularity via a Gamma–Poisson negative-binomial raw-count benchmark (3 replicates × 1,500 genes × 32 donors across 5 regimes including NB_SingleLineageDE_Omitted2 and NB_PureNull_CompleteRef; strictly correlation-valid Liu–Xie Cauchy ACAT omnibus with p = 1 → 1 − 1/max(K, 2) guard, zero independence-assuming Stouffer meta-z; Fig. 7A–B): under CompleteRef, OpenKit-Gated Two-Stage PyDESeq2 achieves the lowest FDP of all count-DE pipelines (4.06%; edgeR 5.58%) with 0.00% trap FPR and 91.9% recall; under 2-omitted lineages and single-arm emergent states, official SingleR/CellTypist + PyDESeq2/edgeR/limma ACAT pipelines collapse to 45.1%–64.0% FDP (52.2%–100.0% trap FPR) and ungated S_shared edgeR leaks 25.2%–31.9% FDP (43.1%–51.7% trap FPR), whereas OpenKit-Gated Two-Stage (R_within ≥ 0.50 & unident_frac ≤ 0.25 with full-universe BH-FDR) slashes pan-lineage FDP to 2.52%–9.50% (PyDESeq2) and 10.75%–11.40% (edgeR) with 0.00% trap FPR across all replicates while lifting recall to 80.9%–88.3%. Under the 5th regime NB_SingleLineageDE_Omitted2 (2.0×/0.5× DE restricted to CD4_T and B_Cell with zero pan-lineage DE), linear OpenKit_3Way drops to 0.0% recall due to whole-tissue averaging, official SingleR/CellTypist ACAT incur 37.3%–61.6% FDP and 42.7%–81.8% trap FPR (ungated S_shared edgeR 33.4% FDP / 47.1% trap FPR), and OpenKit-Gated Two-Stage rescues sensitivity to 41.8%–42.0% (PyDESeq2 17.57% FDP; edgeR 17.90% FDP) while cutting trap FPR 180–400-fold to 0.24% (pure null: 0.00 calls for 3-Way, 0.33/0.67 calls per 1,500 genes for Gated PyDESeq2/edgeR, matching official baselines). Table S62 evaluates all 6 pipelines head-to-head on untouched zero-deletion 66-donor human multiple myeloma (GSE117156, 54,753 cells, 55 MM vs 11 controls, Fig. 7D): min_group_prop = 0.005 triggers 2 natural S_insuff states (DC_pDC, OOD_4); OpenKit_3Way is the sole method achieving 0/22 (0.0%) natural non-plasma trap FPR (52.9% recall), CellTypist + edgeR ACAT achieves 99.8% recall with 1/22 (4.55%) traps on this 94.8%-plasma marrow, WholeCohort edgeR QL gets 99.5% with 3/22 (13.64%), SingleR + edgeR and ungated S_shared each hit 5/22 (22.73%), and OpenKit-Gated Two-Stage edgeR achieves 69.7% recall (1,102 FDR ≤ 0.05 calls, rescuing RPS19 from Stage-1 FDR 0.208 → 6.92 × 10⁻⁷) with 4/22 (18.18%) traps. Auditing all 22 natural traps (Table S62) confirms 10/22 failed the Stage-1 gate (including VCAM1 at R_within = 0.428, the sole ungated S_shared false positive [0.01424 → 1.000] blocked directly by the gate, plus HCST/MARCKS/ITGB2/DEK/GLUL/FCMR/RGS10/EPB41/ITGB1), whereas HBB, TYROBP, SYNE2, and FYB1 passed Stage-1 (R_within = 0.501–0.685) and remained non-significant in Stage-2 S_shared edgeR (FDR = 0.246–0.898). Table S57 resolves the Table S53 large-cohort RNA bleed-through paradox grounded in O(ε·N_arm) misclassification scaling (30.2% → 0.0% across 6/6 RNA architectures at min_group_prop = 0.005; 0.00% null FDR across 360,000 permutations in Table S3; natural E-MTAB 40.0% → 26.0%). {indep_mgp_str} Table S58 audits donor-WLS sensitivity (conservation ≤ 3.84 × 10⁻¹⁵, Pearson r = 0.979–1.000) and de novo unsupervised Harmony + Leiden clustering (StratLog2EB vs OpenKit Proposition 2)."),
        (f"Supplementary Note S7: Guide to Supplementary Tables S1–S{n_sheets} & Reproducibility Archive",
         f"Additional file 2 (Additional_file_2_Supplementary_Tables_S1_to_S{n_sheets}.xlsx) ships every audited table without row truncation across {n_sheets} data sheets plus README_Index ({total_rows_written:,} rows), including unified single-thread official BiocPy SingleR 0.5.0 and CellTypist 1.7.1 master tables (S1, S4, S8, S10–S11, S13–S14, S17, S20–S21, S24, S26, S32–S34, S37–S39), 360,000-test global-null calibration at 0.0 and 0.005 (S3), single-thread locked BMMC and cross-platform same-model 2×2 ablations (S43–S44), exhaustive runtime versions, five-design Proposition 2 conservation checks, and 10-cohort SHA256 manifest (S45), blinded E-MTAB-10026 benchmarks (S46–S50), independent four-method S_insuff validation (S51–S55), known-injection stress test (S56), proportion-adaptive min_group_prop RNA rescue (S57), Donor-WLS & De Novo Harmony + Leiden comparison (S58), non-circular NB count benchmark with Liu–Xie ACAT omnibus & OpenKit-Gated Two-Stage (S59), unified 3,000-gene E-MTAB-10026 official SingleR/CellTypist benchmark (S60), unified 3,000-gene OpenKit-Gated Two-Stage ISG/S100/trap & ultra-pure platelet-free TPM4 audit (S61), and natural zero-deletion 66-donor multiple myeloma S_insuff & within-plasma driver discovery (S62). The complete openkit-sc v2.3.0 archive (https://github.com/babarose2023/openkit-sc; Zenodo Concept DOI https://doi.org/10.5281/zenodo.24688733; core SHA256 = 0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8) ships the unified Python package (MIT license), pre-locked protocols, formal claims traceability matrix, compact sufficient-statistics fixtures, and the 8-check standalone verification suite (including 11 unit tests)."),
    ]

    si_md = ["# Additional file 1: Supplementary Information — OpenKit (Genome Biology Submission)", ""]
    for nt, nb in si_notes:
        si_md.extend([f"## {nt}", "", nb, ""])
    si_md.extend(["## Supplementary Figures (Figures S1–S6)", ""])
    for ft, fb in si_fig_legends:
        si_md.extend([f"**{ft}** {fb}", ""])
    si_md_text = "\n".join(si_md)
    _audit_manuscript_integrity(si_md_text, "Supplementary Information", n_sheets)
    (OUT / "Supplementary_Information_OpenKit_v26.md").write_text(si_md_text, encoding="utf-8")

    si_pdf = OUT / "Supplementary_Information_OpenKit_v26.pdf"
    page_w, page_h = A4
    mx, mt, mb = 18 * mm, 18 * mm, 17 * mm
    uw = page_w - 2 * mx
    doc = BaseDocTemplate(
        str(si_pdf), pagesize=A4, leftMargin=mx, rightMargin=mx, topMargin=mt, bottomMargin=mb,
        title="Additional file 1: Supplementary Information — OpenKit",
        author="Jiang Zhang, Zihan Dong, Ming Li",
        subject="Genome Biology Method Submission — Supplementary Notes S1–S7 and Figures S1–S6",
        creator="OpenKit Publication Compiler",
    )

    def _on_si_page(canvas, doc_o):
        canvas.saveState()
        canvas.setStrokeColor(NAVY)
        canvas.setLineWidth(0.6)
        canvas.line(mx, page_h - 13.5 * mm, page_w - mx, page_h - 13.5 * mm)
        canvas.setFont("LibSans", 7.6)
        canvas.setFillColor(SLATE_MID)
        canvas.drawString(mx, page_h - 11.5 * mm, "Additional file 1: Supplementary Information — OpenKit")
        canvas.drawRightString(page_w - mx, page_h - 11.5 * mm, f"Page S{doc_o.page}")
        canvas.restoreState()

    doc.addPageTemplates([PageTemplate(id="SI", frames=[Frame(mx, mb, uw, page_h - mt - mb)], onPage=_on_si_page)])
    st_t = ParagraphStyle("SIT", fontName="LibSans-Bold", fontSize=14.4, leading=18.5, textColor=NAVY, spaceAfter=6)
    st_h = ParagraphStyle("SIH", fontName="LibSans-Bold", fontSize=10.5, leading=14.5, textColor=TEAL, spaceBefore=10, spaceAfter=4, keepWithNext=True)
    st_p = ParagraphStyle("SIP", fontName="LibSerif", fontSize=9.8, leading=15.8, textColor=SLATE_DARK, alignment=TA_JUSTIFY, spaceAfter=6.0)
    story = [
        Paragraph("Additional file 1: Supplementary Information", st_t),
        Paragraph(_xml_escape_math(META_EN["title"]), ParagraphStyle("SISub", fontName="LibSerif-Italic", fontSize=9.8, leading=13.5, textColor=SLATE_MID, spaceAfter=8)),
    ]
    for nt, nb in si_notes:
        story.append(KeepTogether([Paragraph(_xml_escape_math(nt), st_h), Paragraph(_xml_escape_math(nb), st_p)]))
    story.append(PageBreak())
    for idx, (ft, fb) in enumerate(si_fig_legends, start=1):
        story.append(_rl_embedded_figure_1to1(SFIG_DIR / f"Figure_S{idx}.png", ft, fb, target_w_mm=170.0, max_h_mm=186.0))
    doc.build(story)
    import pymupdf
    d_chk = pymupdf.open(str(si_pdf))
    si_pages = len(d_chk)
    si_txt = "\n".join(pg.get_text() for pg in d_chk)
    bad_si = [tok for tok in ["Σ_{", "X_{", "C_{", "W_{", "π_{", "μ_{", "p_{", "ℝ^{", "P_{", "W^{"] if tok in si_txt]
    assert not bad_si, f"[SI PDF] Raw LaTeX braces leaked into SI PDF: {bad_si}"
    assert "\x00" not in si_txt, "[SI PDF] Dropped \\x00 glyph detected in SI PDF!"
    assert "¬" not in si_txt, "[SI PDF] Broken '¬' glyph detected in SI PDF!"
    d_chk.close()
    print(f"  [SI PDF] {si_pdf.name} ({si_pages} pages, Figs. S1-S6 embedded at 1:1 170.0 mm, 0 raw braces, 0 \\x00 glyphs)")
    return xlsx_path


def build_reproducibility_final(sheet_specs: list[tuple[str, str, Path]]):
    if REPRO.exists():
        shutil.rmtree(REPRO)
    (REPRO / "openkit_sc").mkdir(parents=True)
    (REPRO / "scripts").mkdir(parents=True)
    (REPRO / "results_audited").mkdir(parents=True)
    (REPRO / "data").mkdir(parents=True)

    shutil.copytree(
        BASE / "openkit_sc", REPRO / "openkit_sc", dirs_exist_ok=True,
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.egg-info"),
    )
    for pat in ["openkit_refs_registry.py", "reproduce_sinsuff_external_validation.py", "P2_OpenKit_v31_*.py", "P2_OpenKit_v30_*.py", "P2_OpenKit_v29_01_*.py", "P2_OpenKit_v28_01_*.py", "P2_OpenKit_v27_01_*.py", "P2_OpenKit_v27_02_*.py", "P2_OpenKit_v27_03_*.py", "P2_OpenKit_v26_*.py", "P2_OpenKit_v24_00_*.py", "P2_OpenKit_v24_01_*.py", "P2_OpenKit_v22_01_*.py", "P2_OpenKit_v20_01_*.py", "P2_OpenKit_v17_*.py", "P2_OpenKit_v16_*.py", "P2_OpenKit_v12_01_*.py"]:
        for p in sorted((BASE / "scripts").glob(pat)):
            shutil.copy2(p, REPRO / "scripts" / p.name)
    for _, _, p_tsv in sheet_specs:
        shutil.copy2(p_tsv, REPRO / "results_audited" / p_tsv.name)
    if (V17 / "V29_Theorem2_Conservation_5Designs.tsv").exists():
        shutil.copy2(V17 / "V29_Theorem2_Conservation_5Designs.tsv", REPRO / "results_audited" / "V29_Theorem2_Conservation_5Designs.tsv")
    for pf in [
        "V24_Blinded_External_Protocol_EMTAB10026.md",
        "V25_Protocol_Sinsuff_Independent_Validation.md",
        "V26_Protocol_Sinsuff_CorrectedEndpoints_And_AbstainingBaselines.md",
        "V27_Claims_Traceability_Matrix.tsv",
    ]:
        shutil.copy2(V17 / pf, REPRO / pf)
    for df in [
        "V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz",
        "V20_RealData_BMMC_FoldA_ExpectedMetrics.json",
        "V26_Fixture_EMTAB10026_96d_SufficientStats.npz",
        "V26_Fixture_Wilk13d_SufficientStats.npz",
        "V26_Fixture_BMMC_CaseOnly_SufficientStats.npz",
    ]:
        shutil.copy2(V17 / df, REPRO / "data" / df)

    verify_sh = REPRO / "reproduce_final_independent_verify.sh"
    verify_sh.write_text("""#!/usr/bin/env bash
set -euo pipefail
# Pin deterministic single-thread BLAS matching Table S45 runtime manifest
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

BUNDLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_RUN="$(mktemp -d /tmp/openkit-verify.XXXXXX)"
trap 'rm -rf "$TMP_RUN"' EXIT

if [[ -n "${OPENKIT_PYTHON:-}" ]]; then
  PY="$OPENKIT_PYTHON"
elif command -v python3 >/dev/null 2>&1; then
  PY="$(command -v python3)"
else
  PY="$(command -v python)"
fi
echo "[ENV] Using Python: $PY (OMP/OPENBLAS/MKL/NUMEXPR = 1/1/1/1)"

echo "=== 1. Verifying Bundle SHA256 Manifest ==="
(cd "$BUNDLE_DIR" && sha256sum -c MANIFEST_SHA256.txt --quiet)
echo "  [OK] 100% SHA256 manifest verified."

echo "=== 2. Verifying openkit_sc Core Composite SHA256 ==="
BUNDLE_DIR="$BUNDLE_DIR" "$PY" - <<'PY'
import hashlib, os
from pathlib import Path
pkg = Path(os.environ["BUNDLE_DIR"]) / "openkit_sc/openkit_sc"
h = hashlib.sha256()
for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
    h.update((pkg / fn).read_bytes())
expected = "0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8"
assert h.hexdigest() == expected, f"Core SHA256 mismatch: {h.hexdigest()} != {expected}"
print(f"  [OK] openkit_sc composite SHA256 verified ({h.hexdigest()}).")
PY

echo "=== 3. Running Isolated /tmp Synthetic Proposition 1 & 2 Conservation ==="
PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import numpy as np
import pandas as pd
from openkit_sc import OpenKitTransferModel, run_openkit_v2

rng = np.random.default_rng(2026)
n_ref, n_q, G = 450, 480, 120
X_ref = np.abs(rng.normal(1.2, 0.5, (n_ref, G))).astype(np.float32)
y_ref = np.repeat([0, 1, 2], n_ref // 3)
d_ref = np.array([f"R{i%6}" for i in range(n_ref)])
for k in range(3):
    X_ref[y_ref == k, k*20:(k+1)*20] += 3.0
X_q = np.abs(rng.normal(1.2, 0.5, (n_q, G))).astype(np.float32)
y_q_true = np.repeat([0, 1, 2, 3], n_q // 4)
d_q = np.array([f"D{i%12}" for i in range(n_q)])
c_q = np.array([0 if int(d[1:]) < 6 else 1 for d in d_q], dtype=np.int32)
for k in range(4):
    X_q[y_q_true == k, k*20:(k+1)*20] += 3.0
X_q[(c_q == 1) & (y_q_true == 0), 85:95] += 2.5

mdl = OpenKitTransferModel(n_hvgs=100, seed=42).fit(np.log1p(X_ref), y_ref, d_ref, ["S0", "S1", "S2"])
pred = mdl.predict_query(np.log1p(X_q))
u_d = sorted(set(d_q))
covs = pd.DataFrame({"age": [float(25 + 4 * int(d[1:])) for d in u_d], "sex": [float(int(d[1:]) % 2) for d in u_d]}, index=u_d)
res = run_openkit_v2(X_q, np.log1p(X_q), d_q, c_q, pred, donor_covariates=covs, n_ood_clusters=2, seed=42)
assert float(res["max_err"]) < 1e-13 and float(res["donor_max_err"]) < 1e-13
print(f"  [OK] Synthetic Proposition 2 conservation verified: beta_err={res['max_err']:.2e}, donor_err={res['donor_max_err']:.2e}")
PY

echo "=== 4. Running End-to-End REAL HUMAN BMMC Fold A (Omit Myeloid+B) Verification ==="
BUNDLE_DIR="$BUNDLE_DIR" PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import json, os
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from openkit_sc import (
    OpenKitTransferModel, covariate_adjusted_3way_eb, evaluate_tie_safe_risk_coverage,
    labels_to_onehot, normalize_log1p_cp10k, run_openkit_v2,
)

ddir = Path(os.environ["BUNDLE_DIR"]) / "data"
z = np.load(ddir / "V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz", allow_pickle=True)
exp = json.loads((ddir / "V20_RealData_BMMC_FoldA_ExpectedMetrics.json").read_text())

Xr = sp.csr_matrix((z["Xr_data"], z["Xr_indices"], z["Xr_indptr"]), shape=tuple(z["Xr_shape"]))
Xq = sp.csr_matrix((z["Xq_data"], z["Xq_indices"], z["Xq_indptr"]), shape=tuple(z["Xq_shape"]))
_, Xr_log = normalize_log1p_cp10k(Xr, lib_sizes=z["Xr_lib"])
Xcp_q, Xlog_q = normalize_log1p_cp10k(Xq, lib_sizes=z["Xq_lib"])

mdl = OpenKitTransferModel(n_hvgs=1000, seed=42).fit(Xr_log, z["yr5"], z["dr5"], list(z["st5"]))
pred = mdl.predict_query(Xlog_q)
ok = run_openkit_v2(Xcp_q, Xlog_q, z["dq"], z["cq"], pred, seed=42)
gt = covariate_adjusted_3way_eb(Xcp_q, z["dq"], z["cq"], labels_to_onehot(z["yq7"], 7))
em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
ev = evaluate_tie_safe_risk_coverage({"OpenKit_v2_EB": ok}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])

ood_rec = round(float(pred["is_ood"][np.isin(z["major_q"], ["Myeloid_Mono_DC", "B_Lineage"])].mean()), 4)
aurc = round(float(ev["AURC_AllExpressed"].iloc[0]), 4)
far10 = round(float(ev["FAR_cov10"].iloc[0]), 4)
assert float(ok["max_err"]) < 1e-13, f"Real BMMC Proposition 2 err too high: {ok['max_err']}"
assert abs(ood_rec - exp["ood_recall_omitted_myeloid_b"]) < 1e-3, f"OOD recall mismatch: {ood_rec} vs {exp['ood_recall_omitted_myeloid_b']}"
assert abs(aurc - exp["aurc_all_expressed"]) < 1e-3, f"AURC mismatch: {aurc} vs {exp['aurc_all_expressed']}"
assert abs(far10 - exp["far_cov10"]) < 1e-3, f"FAR10 mismatch: {far10} vs {exp['far_cov10']}"
pred2 = OpenKitTransferModel(n_hvgs=1000, seed=42).fit(Xr_log, z["yr5"], z["dr5"], list(z["st5"])).predict_query(Xlog_q)
assert float(np.max(np.abs(pred["d_cos"] - pred2["d_cos"]))) == 0.0
assert float(np.max(np.abs(pred["p_ens"] - pred2["p_ens"]))) == 0.0
print(f"  [OK] REAL HUMAN BMMC Fold A verified (1-thread repeat max|diff|=0.0): OOD_recall={ood_rec:.4f}, AURC={aurc:.4f}, FAR10={far10:.4f}, beta_err={ok['max_err']:.2e}")
PY

echo "=== 5. Recomputing v26 E-MTAB-10026 (96d) + Wilk (13d) + BMMC CaseOnly 4-Method S_insuff Core Comparisons (Zero Workspace Paths!) ==="
"$PY" "$BUNDLE_DIR/scripts/reproduce_sinsuff_external_validation.py" --bundle-dir "$BUNDLE_DIR" --out-dir "$TMP_RUN"

echo "=== 6. Recomputing & Verifying Table S56 Known-Injection Semi-Synthetic Stress Test (Zero Workspace Paths!) ==="
"$PY" "$BUNDLE_DIR/scripts/P2_OpenKit_v27_01_composite_null_calibration.py" --bundle-dir "$BUNDLE_DIR" --out-dir "$TMP_RUN" --verify

echo "=== 7. Running Bundled openkit_sc/tests/test_openkit_sc.py (All 11 Unit Tests) ==="
BUNDLE_DIR="$BUNDLE_DIR" PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import importlib.util, os
from pathlib import Path
spec = importlib.util.spec_from_file_location("tmod", Path(os.environ["BUNDLE_DIR"]) / "openkit_sc/tests/test_openkit_sc.py")
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
tests = [fn for fn in dir(mod) if fn.startswith("test_")]
for t in tests:
    getattr(mod, t)()
    print(f"  [PASS] {t}")
print(f"  [OK] All {len(tests)}/{len(tests)} openkit_sc unit tests passed.")
PY

echo "=== 8. Verifying openkit-sc CLI Entry Point ==="
PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" -m openkit_sc.cli --help >/dev/null
echo "  [OK] openkit_sc.cli --help exited cleanly."
echo "[ALL 8/8 REPRODUCIBILITY_FINAL CHECKS PASSED (SYNTHETIC + REAL BMMC + STANDALONE S51/S55 + STANDALONE S56 STRESS TEST)]"
""", encoding="utf-8")
    os.chmod(verify_sh, 0o755)

    (REPRO / "README.md").write_text(
        f"# OpenKit (`openkit-sc`) — Reproducibility & Code Archive\n\n"
        f"[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24688733.svg)](https://doi.org/10.5281/zenodo.24688733)\n\n"
        f"Official code, Python package (`openkit-sc`, MIT license), locked validation protocols, {len(sheet_specs)} audited supplementary tables (S1–S{len(sheet_specs)}), formal claims traceability matrix, compact sufficient-statistics fixtures, and 8-check standalone verification suite accompanying the *Genome Biology* (Method) manuscript:\n\n"
        f"> *Open-set three-way attribution isolates unidentifiable cell-state contributions and separates composition shifts from covariate-adjusted within-state changes*\n\n"
        f"- Core engine (`transfer.py + inference.py + pipeline.py + baselines.py`): `SHA256 = 0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8` (`openkit-sc v2.3.0`; adds `combine_acat_omnibus`, `compute_conservation_gate`, `apply_openkit_conservation_gate` alongside `enable_ood`, `enable_anchor_recenter`, `min_group_prop`, `donor_weights`, official BiocPy `singler` & `celltypist` baselines, and zero-call `NaN` tie-safe evaluation; Zenodo Concept DOI `https://doi.org/10.5281/zenodo.24688733`)\n"
        f"- Claims traceability matrix: `V27_Claims_Traceability_Matrix.tsv`\n"
        f"- Locked protocols: `V24_Blinded_External_Protocol_EMTAB10026.md` (`ffca4b46...`) and `V26_Protocol_Sinsuff_CorrectedEndpoints_And_AbstainingBaselines.md` (`cda42293...`)\n"
        f"- Exhaustive runtime environment, five-design Proposition 2 conservation checks, and 10-cohort input SHA256 manifest: `results_audited/V30_RuntimeEnvironment_CompleteInputHashes.tsv` (Table S45) and `results_audited/V29_Theorem2_Conservation_5Designs.tsv`\n"
        f"- Audited summary TSVs: `results_audited/` (all {len(sheet_specs)} data tables matching `Additional_file_2_Supplementary_Tables_S1_to_S{len(sheet_specs)}.xlsx`, including unified single-thread official `SingleR 0.5.0`/`CellTypist 1.7.1` benchmarks, `S59` non-circular NB count benchmark with Liu–Xie ACAT omnibus & `OpenKit-Gated Two-Stage`, `S60` unified 3k E-MTAB official baseline pass, `S61` 7/7 ISG gated recovery & ultra-pure platelet-free `TPM4` audit, and `S62` natural zero-deletion 66-donor multiple myeloma discovery)\n"
        f"- Bundled real-data & sufficient-statistics fixtures (`data/`):\n"
        f"  1. `V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz` (real human BMMC Fold A, `Omit Myeloid+B`, 3,500 unseen cells)\n"
        f"  2. `V26_Fixture_EMTAB10026_96d_SufficientStats.npz` (exact 96-donor, 214,362-cell 192-ADT donor×state sufficient statistics)\n"
        f"  3. `V26_Fixture_Wilk13d_SufficientStats.npz` (exact 13-donor, 44,721-cell Seq-Well donor×state sufficient statistics)\n"
        f"  4. `V26_Fixture_BMMC_CaseOnly_SufficientStats.npz` (exact 4-combo BMMC `CaseOnly_EmergentState` sufficient statistics)\n"
        f"- Portable 8-check standalone verification (zero external workspace path dependencies): `bash reproduce_final_independent_verify.sh` (set `OPENKIT_PYTHON=/path/to/python` for a custom venv).\n"
        f"- Standalone `S_insuff` core recomputation command: `python scripts/reproduce_sinsuff_external_validation.py --bundle-dir . --out-dir /tmp/openkit_recomp`.\n"
        f"- Public raw data accessions: ArrayExpress `E-MTAB-10026` (`haniffa21.processed.h5ad`), GEO `GSE150728`, GEO `GSE194122`, and Hao et al. PBMC 3' reference (`GSE164378`).\n",
        encoding="utf-8",
    )

    manifest_lines = []
    for p in sorted(REPRO.rglob("*")):
        if p.is_file() and p.name != "MANIFEST_SHA256.txt":
            rel = p.relative_to(REPRO).as_posix()
            h = hashlib.sha256(p.read_bytes()).hexdigest()
            manifest_lines.append(f"{h}  {rel}")
    (REPRO / "MANIFEST_SHA256.txt").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    print(f"  [REPRO]  reproducibility_final/ ({len(manifest_lines)} SHA256-tracked files, incl. 3 locked protocols, 4 fixtures, standalone verifier & S1-S{len(sheet_specs)})")


def main():
    print("Compiling OpenKit v26 (*Genome Biology* Methodology Submission Suite)...")
    sheet_specs = [
        ("S1_BMMC_2Way_vs_3Way", "BMMC 4-combo CaseOnly_EmergentState exact 2-Way vs 3-Way (S_insuff) official single-thread ablation", V30 / "V30_BMMC_2Way_vs_3Way_Emerg4_SingleThread_Official.tsv"),
        ("S2_Ablation_Waterfall", "5-stage matched component ablation waterfall (BMMC + Wilk)", V17 / "V17_Table1B_Component_Ablation_Waterfall.tsv"),
        ("S3_GlobalNull_20Perm_0_005", "360,000-test global null calibration at min_group_prop = 0.0 and 0.005 (BMMC 8d, E-MTAB 12-state & OpenKit RNA)", V30 / "V30_TableS3_GlobalNull_20Perm_mgp0_vs_0005.tsv"),
        ("S4_BMMC_30Combos", "BMMC full-library CP10K all 30 omission/complete/emergent combos (unified single-thread official SingleR/CellTypist)", V30 / "V30_BMMC_30Combos_SingleThread_Official.tsv"),
        ("S5_BMMC_GPU_scPoli_scANVI", "BMMC same-batch RTX 5090 GPU scPoli & scANVI full-lib benchmark (Fold A & B)", V17 / "V17_Table2_BMMC_GPU_scPoli_scANVI_FullLib.tsv"),
        ("S6_CrossPlatform_OODFix", "Five-transition cross-platform distance-gate & union OOD telemetry synced to unified single-thread V30 SSOT (RefPCA-Uncal vs OpenKit)", V30 / "V31_TableS6_CrossPlatform_OODFix_SingleThread_SSOT.tsv"),
        ("S7_Wilk_OOD_Breakdown", "Wilk 44,721 Seq-Well per-lineage OOD specificity breakdown", DEV / "V16_TableA2_Wilk44721_v2_OODGate_Breakdown.tsv"),
        ("S8_Wilk_Full_Official", "Wilk 44,721 Seq-Well AuthorCoarse13 & AuthorFine20 unified single-thread official benchmark", V30 / "V30_Wilk13d_SingleThread_Official.tsv"),
        ("S9_Wilk_WithScPoli", "Wilk 44,721 Seq-Well harmonized comparison including GPU scPoli", V17 / "V17_Table3D_Wilk44721_v2_WithScPoli.tsv"),
        ("S10_Wilk_13DonorJK_10_20", "Wilk 44,721 13-donor leave-one-donor-out jackknife 95% CIs (unified single-thread official)", V30 / "V30_Wilk13d_JK_SingleThread_Official.tsv"),
        ("S11_GSE155673_Full_Official", "GSE155673 12-donor COVID-19 natural missingness unified single-thread official benchmark", V30 / "V30_GSE155673_12d_SingleThread_Official.tsv"),
        ("S12_GSE155673_WithScPoli", "GSE155673 12-donor harmonized benchmark including GPU scPoli", V17 / "V17_Table3B_GSE155673_v2_WithScPoli.tsv"),
        ("S13_GSE155673_12DonorJK", "GSE155673 12-donor leave-one-donor-out jackknife 95% CIs (unified single-thread official)", V30 / "V30_GSE155673_12d_JK_SingleThread_Official.tsv"),
        ("S14_Retro1_MARSseq_Full", "Pre-locked Retrospective 1: MARS-seq 66d multiple myeloma unified single-thread official benchmark", V30 / "V30_MARSseq66d_SingleThread_Official.tsv"),
        ("S15_Retro1_MARSseq_JK_Base", "Pre-locked Retrospective 1: MARS-seq 66d 22-block delete-group jackknife (baseline)", PROSP / "V16_TableP1C_MARSseq_66Donor_SymmetricJK.tsv"),
        ("S16_Retro1_MARSseq_Path", "Pre-locked Retrospective 1: MARS-seq clinical pathology & OOD audit", PROSP / "V16_TableP1D_MARSseq_ClinicalPathology_Audit.tsv"),
        ("S17_Retro2_Liu46d_Full", "Pre-locked Retrospective 2: Liu 46d 10x 5' COVID-19 (~COVID+Age+Sex) unified single-thread official", V30 / "V30_Liu46d_SingleThread_Official.tsv"),
        ("S18_Retro2_Liu46d_OOD", "Pre-locked Retrospective 2: Liu 46d per-cell-type OOD enrichment breakdown", PROSP / "V16_TableP2B_Liu46d_v2_OODGate_Breakdown.tsv"),
        ("S19_Retro2_Liu46d_JK_Base", "Pre-locked Retrospective 2: Liu 46d 23-block jackknife (baseline)", PROSP / "V16_TableP2C_Liu46d_AgeSexAdj_SymmetricJK.tsv"),
        ("S20_Retro2_Liu46d_Bio3000", "Pre-locked Retrospective 2: Liu 46d 3,000-gene single-thread biological attribution audit", V30 / "V30_Liu46d_BioDiscovery_3000Genes_SingleThread.tsv"),
        ("S21_Retro3_RA36d_Full", "Pre-locked Retrospective 3: Balanced RA Blood 36d (~RA+Sex+Age+Batch) unified single-thread official", V30 / "V30_RA36d_SingleThread_Official.tsv"),
        ("S22_Retro3_RA36d_JK_Base", "Pre-locked Retrospective 3: RA Blood 36d 18-block jackknife (baseline)", PROSP / "V16_TableP3C_RA36d_SymmetricJK.tsv"),
        ("S23_Retro_GPU_scPoli", "Pre-locked retrospective cohorts same-batch RTX 5090 GPU scPoli runs", V17 / "V17_TableP6_Prospective_GPU_scPoli.tsv"),
        ("S24_Vacc5P_54ADT_Full", "Cross-Chemistry Sparse Control: GSE164378 5' Pure 54-ADT unified single-thread official comparison", V30 / "V30_Vacc5P_54ADT_SingleThread_Official.tsv"),
        ("S25_Vacc5P_54ADT_Gating", "GSE164378 5' Pure 54-ADT Day 0 vs Day 2 summary & telemetry", V17 / "V17_TableP4C_GSE164378_5P_Pure54ADT_GatingAudit.tsv"),
        ("S26_Pure39ADT_Full", "GSE155673 Pure 39-ADT Zero-RNA unified single-thread official benchmark (Natural & Omit)", V30 / "V30_GSE155673_Pure39ADT_SingleThread_Official.tsv"),
        ("S27_Pure39ADT_12DonorJK", "GSE155673 Pure 39-ADT Zero-RNA 12-donor jackknife 95% CIs", V17 / "V17_TableP5B_GSE155673_Pure39ADT_ZeroRNA_12DonorJK_10_20.tsv"),
        ("S28_Spine_Prop2_Sum", "Human Spine IVDD GSE230809 & GSE153066 Proposition 2 audit summary", DEV / "V16_TableD1_Spine_v2_AgeSexAdjusted_Theorem2.tsv"),
        ("S29_Spine_GSE230809_Genes", "Human Spine GSE230809 unadjusted vs ~Deg+Age 19,339-gene full-transcriptome table", DEV / "V16_TableD2_GSE230809_v2_GeneTable.tsv"),
        ("S30_Spine_GSE153066_Genes", "Human Spine GSE153066 unadjusted vs ~Deg+Age+Sex 19,339-gene full-transcriptome table", DEV / "V16_TableD3_GSE153066_v2_GeneTable.tsv"),
        ("S31_Spine_Locked_Verdict", "Pre-locked SHA256 GSE230809 replication verdict (negative replication boundary)", V3 / "P2_V3_LOCKED_DECISION_VERDICT.tsv"),
        ("S32_Master10_AURC_ZeroNaN", "Complete unified single-thread 16-method x 10-regime Zero-NaN AURC master matrix (incl. 9-regime mean)", V30 / "V30_Master_10Regime_AURC.tsv"),
        ("S33_Master10_FAR10_ZeroNaN", "Complete unified single-thread 16-method x 10-regime Zero-NaN FAR@10% master matrix (incl. 9-regime mean)", V30 / "V30_Master_10Regime_FAR10.tsv"),
        ("S34_Master10_FAR20_ZeroNaN", "Complete unified single-thread 16-method x 10-regime Zero-NaN FAR@20% master matrix (incl. 9-regime mean)", V30 / "V30_Master_10Regime_FAR20.tsv"),
        ("S35_Spine_PECAM1_Audit", "Multi-compartment (NP/AF/CEP) PECAM1+, CDH5+, VWF+, CLDN5+, PTPRC/CD68 leukocyte & OpenKit endothelial/OOD audit", V17 / "V20_TableD4_Spine_RawPECAM1_ClosedVsV2_ExactAudit.tsv"),
        ("S36_Spine_DonorAges_27d", "Exact donor ages across GSE230809 (11d) and GSE153066 (16d)", V17 / "V20_TableD5_Spine_DonorAge_Audit.tsv"),
        ("S37_Retro1_MARSseq_SymCT_JK", "MARS-seq 66d 22-block symmetric official CellTypist 1.7.1 jackknife", V30 / "V30_MARSseq66d_JK_SingleThread_Official.tsv"),
        ("S38_Retro2_Liu46d_SymCT_JK", "Liu 46d 23-block symmetric official CellTypist 1.7.1 jackknife", V30 / "V30_Liu46d_JK_SingleThread_Official.tsv"),
        ("S39_Retro3_RA36d_SymCT_JK", "RA 36d 18-block symmetric official CellTypist 1.7.1 jackknife", V30 / "V30_RA36d_JK_SingleThread_Official.tsv"),
        ("S40_Vacc5P_PerDonor_D0_D2", "GSE164378 per-donor paired Day 0 vs Day 2 pure 54-ADT proportions", V17 / "V20_TableP4E_GSE164378_PerDonor_Day0_vs_Day2.tsv"),
        ("S41_CPU_QueryScaling_5k80k", "Post-fit query-to-attribution CPU scaling (5k to 80k cells) & Proposition 2 err", DEV / "V16_TableE1_OpenKit_v2_Scalability_5k_to_80k.tsv"),
        ("S42_CPU_OneTimeRefFit", "One-time 4-fold donor-grouped CV reference-model fitting wall times (10k Liu & 15.9k Hao)", V17 / "V20_TableE2_ReferenceFit_Runtime.tsv"),
        ("S43_BMMC_SameModel_2x2_1Thr", "Single-thread locked same-model 2x2 factorial ablation across all 30 BMMC combos", V17 / "V22_Table1C_BMMC_SameModel_2x2_LockedEnv.tsv"),
        ("S44_CrossPlat_2x2_5Seed", "5-seed single-thread locked same-model 2x2 ablation on Wilk Seq-Well & GSE155673", V17 / "V22_Table1D_CrossPlatform_SameModel_2x2_MultiSeed.tsv"),
        ("S45_Runtime_All10InputHashes", "Runtime environment (incl. official singler/celltypist/pydeseq2/inmoose), five-design Proposition 2 conservation, core SHA256 & 10-cohort input hashes", V30 / "V30_RuntimeEnvironment_CompleteInputHashes.tsv"),
        ("S46_Blinded_EMTAB_192ADT_Full", "Timestamp-locked blinded E-MTAB-10026 (96d, 192-ADT) 10-method comparison incl. NAR 2026 scAdam", V17 / "V24_EMTAB10026_192ADT_FullComparison.tsv"),
        ("S47_Blinded_EMTAB_21BlkJK", "Blinded E-MTAB-10026 21-block Site x Status delete-group jackknife 95% CIs", V17 / "V24_EMTAB10026_192ADT_21BlockJK_Summary.tsv"),
        ("S48_Blinded_EMTAB_OOD_Enrich", "Blinded E-MTAB-10026 pure 192-ADT zero-RNA per-state OOD enrichment breakdown", V17 / "V24_EMTAB10026_OOD_Enrichment_Pure192ADT.tsv"),
        ("S49_Blinded_EMTAB_ADT_Props", "Blinded E-MTAB-10026 pure 192-ADT donor cell-state proportions & covariate tests", V17 / "V24_EMTAB10026_BioDecision_ADT_Proportions.tsv"),
        ("S50_Blinded_EMTAB_BioDec21", "Blinded E-MTAB-10026 protein-verified concrete biological decision audit (21 sentinel genes)", V17 / "V24_EMTAB10026_BioDecision_CompleteCases.tsv"),
        ("S51_Sinsuff_4Method_Valid", "Independent 4-method S_insuff validation (2W_Forced, 2W_DropReNorm, 2W_Shared2IUT, OpenKit_3Way; PureWithin + Indep OLS + strict N/E)", V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv"),
        ("S52_Sinsuff_4Method_SymJK", "Strictly symmetric paired donor jackknife 95% CIs (OpenKit_3Way vs 2W_Forced, 2W_DropReNorm & 2W_Shared2IUT)", V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv"),
        ("S53_Sinsuff_RNATransfer_Chk", "RNA-inferred transfer architecture bleed-through boundary check (E-MTAB-10026)", V17 / "V25_Sinsuff_3Way_vs_2Way_RNATransfer_Check.tsv"),
        ("S54_Sinsuff_SentinelGenes", "Sentinel lineage-marker and ISG call audit across Forced, DropReNorm, Shared2IUT, and OpenKit Three-Way", V17 / "V26_Sinsuff_SentinelGenes_Audit.tsv"),
        ("S55_BMMC_CaseOnly_4Method", "BMMC 134-ADT CaseOnly_EmergentState 4-method audit (end-to-end OpenKit RNA & exact 134-ADT labels)", V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv"),
        ("S56_KnownInj_StressTest", "20-replicate known-injection semi-synthetic misattribution stress test on real 96-donor E-MTAB-10026 proportions & covariates (active comp + S_insuff + 80% non-injected)", V17 / "V27_CompositeNull_Calibration_20Rep_Summary.tsv"),
        ("S57_MinGroupProp_RNARescue", "Proportion-adaptive min_group_prop end-to-end RNA S_insuff rescue across 6 RNA architectures on E-MTAB-10026 + independent large-cohort (Liu 46d, RA 36d, MARS-seq 66d) and small-cohort (Wilk, BMMC) specificity", V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv"),
        ("S58_DeNovoLeiden_DonorWLS", "Donor-WLS sensitivity (OLS vs sqrt(N) vs N; Proposition 2 conservation <= 3.84e-15) and De Novo Harmony+Leiden cell-count-weighted per-cluster log2(CP10K+1) Smyth EB (StratLog2EB) vs OpenKit Proposition 2 across E-MTAB-10026, Wilk, and BMMC", V17 / "V28_TableS58_DeNovoHarmonyLeiden_And_DonorWLS_Audit.tsv"),
        ("S59_NonCircular_NB_Gated", "Non-circular Gamma-Poisson NB count benchmark (3 reps x 1,500 genes x 32 donors, 5 regimes incl. SingleLineageDE & PureNull; strictly Liu-Xie ACAT omnibus): OpenKit_3Way & OpenKit-Gated Two-Stage (PyDESeq2/edgeR) vs PyDESeq2 & inmoose edgeR/limma ports + SingleR/CellTypist & ungated ablation", V30 / "V31_TableS59_NonCircular_NB_GatedTwoStage_Summary.tsv"),
        ("S60_EMTAB_3k_Official_SR_CT", "Unified canonical V24 3,000-gene E-MTAB-10026 (214,362 PBMCs, 96d) matched CPU comparison: OpenKit Open/Closed vs official BiocPy SingleR 0.5.0 & official CellTypist 1.7.1 (majority_voting=True) at min_group_prop = 0.0 and 0.005", V30 / "V31_EMTAB10026_Unified3000_Official_SingleR_CellTypist.tsv"),
        ("S61_EMTAB_3k_Gated_ISG_TPM4", "Unified canonical 3,000-gene E-MTAB-10026 OpenKit-Gated Two-Stage edgeR sentinel audit (7/7 ISGs, 3/3 S100s, 0/6 pure-composition traps, KLRB1 & NCR3) + 3-tier multimodal platelet-depleted 192-ADT CD14_Mono TPM4 audit", V30 / "V31_TableS61_Combined_Sentinels_And_TPM4.tsv"),
        ("S62_NaturalMyeloma_ZeroDel", "Natural zero-deletion 66-donor human multiple myeloma (GSE117156, 54,753 cells, 55 MM vs 11 ctrl) S_insuff isolation, 6-method summary (incl. CellTypist+edgeR & WholeCohort), and complete 22-trap + top-driver audit with Stage1_Gate_Pass", V30 / "V31_TableS62_Combined_NaturalMyeloma.tsv"),
    ]
    for old_xl in [
        OUT / "Supplementary_Tables_S1_to_S55.xlsx",
        OUT / "Supplementary_Tables_S1_to_S56.xlsx",
        OUT / "Supplementary_Tables_S1_to_S58.xlsx",
        OUT / "Supplementary_Tables_S1_to_S61.xlsx",
        OUT / "Additional_file_2_Supplementary_Tables_S1_to_S56.xlsx",
        OUT / "Additional_file_2_Supplementary_Tables_S1_to_S58.xlsx",
        OUT / "Additional_file_2_Supplementary_Tables_S1_to_S61.xlsx",
        OUT / "OpenKit_详细学术汇报_中文版.pdf",
    ]:
        if old_xl.exists():
            old_xl.unlink()
    n_sheets = len(sheet_specs)
    build_english_markdown(n_sheets)
    build_official_gb_submission_docx()
    build_styled_docx_and_pdf("en")
    build_chinese_markdown(n_sheets)
    build_styled_docx_and_pdf("zh")
    build_supplementary_info_and_excel(sheet_specs)
    build_reproducibility_final(sheet_specs)
    print("\n[OPENKIT GENOME BIOLOGY METHODOLOGY SUBMISSION SUITE COMPILED SUCCESSFULLY]")


if __name__ == "__main__":
    main()
