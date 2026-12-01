#!/usr/bin/env python3
"""
P2_OpenKit_v27_02_build_cover_letter.py
Builds a crisp, publication-grade *Genome Biology* (Method) Cover Letter
in Markdown, styled DOCX (with sanitized metadata), and LibreOffice PDF
inside OpenKit_v26_Final_Submission/.
"""

from __future__ import annotations

from datetime import datetime
import subprocess
from pathlib import Path

import docx
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Mm, Pt, RGBColor

BASE = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas")
OUT = BASE / "OpenKit_v26_Final_Submission"

COVER_LETTER_PARAS = [
    "December 1, 2026",
    "Editorial Board\nGenome Biology\nSpringer Nature / BioMed Central",
    "Dear Editors,",
    (
        "We are pleased to submit our Method manuscript entitled \"Open-set three-way attribution isolates "
        "unidentifiable cell-state contributions and separates composition shifts from covariate-adjusted "
        "within-state changes\" by Jiang Zhang, Zihan Dong, and Ming Li for consideration in Genome Biology."
    ),
    (
        "Multi-donor single-cell RNA sequencing (scRNA-seq) cohorts routinely confront an unresolved statistical "
        "ambiguity: when a gene changes in whole-tissue abundance between cases and controls, how can analysts "
        "distinguish intrinsic within-cell-state transcriptional regulation from shifting cell-type proportions—"
        "especially when clinical tissues harbor pathology-emergent or unmodeled lineages absent from healthy "
        "reference atlases, cross sequencing platforms, or contain cell states lacking donor support in one "
        "experimental arm? Existing pseudobulk differential expression (DE) tools (e.g., DESeq2, edgeR, "
        "limma-voom, muscat), compositional differential abundance or neighborhood tools (e.g., scCODA, Milo, "
        "miloDE, sccomp), and reference mappers (e.g., Harmony, CellTypist, scANVI, scPoli, scAdam) do not "
        "provide a covariate-adjusted donor-level accounting identity that explicitly isolates and abstains on "
        "single-arm unidentifiable states while maintaining exact algebraic conservation across named biological "
        "compartments."
    ),
    (
        "In this work, we introduce OpenKit (Python package openkit-sc, MIT license), an open-set three-way "
        "linear counts-per-10,000 (CP10K) accounting framework designed to complement stratified count-based DE "
        "pipelines by uniting four methodological components: (1) explicit isolation of cell states lacking "
        "bilateral donor support (S_insuff) into a dedicated unidentifiable third term paired with Smyth "
        "empirical Bayes moderated-t and Berger 1× intersection-union dominance testing, enabling clean abstention "
        "without leaking single-arm signal into spurious compositional or within-state calls; (2) group-blind "
        "donor-harmonized multi-cluster out-of-distribution (OOD) subclustering with zero cell deletion, "
        "eliminating the severe within-bin compositional confounding caused by pooling rejected cells into one "
        "monolithic Unknown bucket; (3) dataset-standardized spherical cosine OOD gating with optional anchor "
        "recentering that curbs cross-platform distance-gate saturation across five assay transitions; and (4) an "
        "exact covariate-adjusted three-way conservation identity (Theorems 1–2, error ≤ 1.24 × 10⁻¹⁴) under "
        "arbitrary linear covariates (age, sex, batch, and paired longitudinal designs)."
    ),
    (
        "Consistent with Genome Biology's Method standards, we benchmark OpenKit head-to-head against 15 "
        "harmonized CPU and GPU comparators—plus the recently published unknown-cell classifier scAdam and three "
        "matched forced/abstaining two-way decomposition baselines—across 1,279,832 quality-controlled cells from "
        "340 unique human donors spanning 17 public datasets organized into nine human benchmark systems (ten assay "
        "cohorts, deduplicating volunteers P1–P8 shared across GSE164378 3' and 5'), four orthogonal "
        "surface-protein (CITE-seq ADT) evaluations, a 20-replicate known-injection semi-synthetic misattribution "
        "stress test, positive clinical attribution demonstrations in COVID-19 blood (46 donors) and multiple "
        "myeloma (66 donors), and a negative-control clinical stress test in nine-cohort human intervertebral "
        "disc degeneration. We report both where OpenKit delivers clear, reproducible gains—ranking #1 across all "
        "14 reference-anchored methods in nine-regime mean false attribution rate (FAR@10% = 12.48%, FAR@20% = "
        "21.18%, AURC = 0.3952), slashing multi-lineage omission FAR@10% from 24.6% (1-Bin) to 0.31% in locked "
        "single-thread bone marrow ablations (0.9% multithreaded), halving end-to-end RNA emergent-state false "
        "calls against forced and abstaining two-way baselines (13.6%/13.1%/14.0% → 6.8%), eliminating "
        "unidentifiable false calls under fixed 192-ADT CD14-monocyte labels (23.3%/19.2%/14.3% → 0.0% while "
        "preserving exact conservation), and calling 0.0 non-injected genes in the known-injection CD14-monocyte "
        "stress test (matching 2W_Shared2IUT at 0.0 non-injected calls, with injected-signal detection of 32.07% "
        "vs 47.67%)—and its transparent operating boundaries, including nominal Benjamini–Hochberg FDR ≤ 0.05 "
        "recall contraction under extreme single-arm omission, trace control-arm RNA bleed-through sensitivity "
        "(18.5% at n_ctrl = 21), the Seq-Well multi-cluster anchor trade-off (1.3% → 2.9%), the >92%-covered "
        "natural blood boundary where simpler 1-Bin/closed/scAdam baselines match or outperform multi-cluster OOD "
        "at forced top-10% coverage (while OpenKit runs end-to-end on 214,362 PBMCs in 32.6 s single-thread CPU), "
        "and a pre-locked negative replication boundary with severe age confounding in cadaveric spine tissue."
    ),
    (
        "We confirm that: (i) this manuscript is original, has not been published previously, and is not under "
        "consideration by any other journal; (ii) all three authors have read and approved the final manuscript "
        "for submission to Genome Biology; (iii) the authors declare no competing interests and received no "
        "external funding; (iv) all human single-cell datasets analyzed are publicly available, de-identified "
        "cohorts with complete accession numbers and SHA256 input manifests provided in Additional file 2 "
        "(Table S45); and (v) the frozen openkit-sc source code (MIT license), pre-locked validation protocols, "
        "all 56 audited supplementary tables, compact sufficient-statistics fixtures, and a self-contained "
        "8-check isolated /tmp verification suite are publicly available on GitHub "
        "(https://github.com/babarose2023/openkit-sc) and permanently archived at Zenodo "
        "(release v2.0.0, https://doi.org/10.5281/zenodo.24688734). All main and supplementary figures contain "
        "zero AI-generated artwork; all schematic workflow diagrams (Figs. 1A and 6D), axes, typography, and "
        "statistical plots are editable vector graphics, with dense single-cell scatter and heatmap layers in "
        "Figs. 2–5 and Figs. S1–S2 rasterized at 300 dpi."
    ),
    (
        "Thank you for considering our manuscript for publication in Genome Biology. We look forward to your "
        "editorial assessment and peer review."
    ),
    (
        "Sincerely,\n\n"
        "Jiang Zhang (on behalf of all authors: Jiang Zhang, Zihan Dong, and Ming Li)\n"
        "Department of Orthopedics, Huashan Hospital, Fudan University, Shanghai, China\n"
        "Shenzhen University Medical School, Shenzhen, China\n"
        "Email: 2022221216@email.szu.edu.cn"
    ),
]


def main():
    md_path = OUT / "Cover_Letter_Genome_Biology.md"
    md_path.write_text("\n\n".join(COVER_LETTER_PARAS) + "\n", encoding="utf-8")

    d = docx.Document()
    cp = d.core_properties
    cp.title = "Cover Letter — OpenKit (Genome Biology Method Submission)"
    cp.author = "Jiang Zhang, Zihan Dong, Ming Li"
    cp.subject = "Genome Biology Method Submission — OpenKit (openkit-sc)"
    cp.comments = ""
    cp.created = datetime(2026, 12, 1, 9, 0, 0)
    cp.modified = datetime(2026, 12, 1, 9, 0, 0)

    sec = d.sections[0]
    sec.page_width = Mm(210)
    sec.page_height = Mm(297)
    sec.left_margin = Mm(24)
    sec.right_margin = Mm(24)
    sec.top_margin = Mm(22)
    sec.bottom_margin = Mm(22)

    for idx, text in enumerate(COVER_LETTER_PARAS):
        p = d.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(8 if idx < len(COVER_LETTER_PARAS) - 1 else 0)
        p.paragraph_format.line_spacing = 1.18
        if 3 <= idx <= 8:
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        r = p.add_run(text)
        r.font.name = "Liberation Serif"
        r.font.size = Pt(10.5)
        r.font.color.rgb = RGBColor(15, 23, 42)
        if idx == 1:
            r.bold = True

    docx_path = OUT / "Cover_Letter_Genome_Biology.docx"
    d.save(str(docx_path))
    subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(OUT), str(docx_path)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    print(f"  [COVER LETTER] {md_path.name}, {docx_path.name}, Cover_Letter_Genome_Biology.pdf generated.")


if __name__ == "__main__":
    main()
