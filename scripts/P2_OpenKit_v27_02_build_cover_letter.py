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
    "December 2, 2026",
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
        "reference atlases, cross sequencing platforms, or contain cell states lacking bilateral donor support in "
        "one experimental arm? Modern per-cell-type pseudobulk differential expression (DE) tools (e.g., DESeq2, "
        "edgeR, limma-voom, muscat, dreamlet, Memento), compositional differential abundance or perturbation tools "
        "(e.g., scCODA, Milo, CNA, DCATS, sccomp, scDist), cluster-free latent DE frameworks (e.g., miloDE, LEMUR, "
        "MrVI), and reference or open-set annotators (e.g., Harmony, CellTypist, PopV, scANVI, scPoli, CellMemory, "
        "scAdam) solve complementary parts of this workflow, yet none provides a covariate-adjusted donor-level "
        "accounting identity that explicitly isolates and abstains on single-arm unidentifiable states while "
        "maintaining exact algebraic conservation across named biological compartments."
    ),
    (
        "In this work, we introduce OpenKit (Python package openkit-sc, MIT license), a defensive open-set "
        "three-way linear counts-per-10,000 (CP10K) accounting framework engineered specifically for incomplete, "
        "cross-platform, and asymmetrically supported multi-donor clinical cohorts. Complementing stratified "
        "count-based per-cell-type DE pipelines, OpenKit unites four core components: (1) explicit isolation of "
        "cell states lacking bilateral donor support (S_insuff) with proportion-adaptive support grounded in "
        "O(ε·N_arm) misclassification scaling, paired with Smyth empirical Bayes moderated-t and Berger 1× "
        "intersection-union dominance testing for clean abstention; (2) group-blind donor-harmonized multi-cluster "
        "out-of-distribution (OOD) subclustering with zero cell deletion (plus a built-in closed mode for "
        ">92%-covered same-platform references); (3) dataset-standardized spherical cosine OOD gating with optional "
        "anchor recentering that curbs cross-platform distance-gate saturation across five assay transitions; and "
        "(4) an exact covariate-adjusted three-way conservation identity (Theorems 1–2; max error ≤ 1.24 × 10⁻¹⁴ "
        "under equal-donor OLS and ≤ 3.84 × 10⁻¹⁵ under optional donor-WLS) across arbitrary linear covariates "
        "(age, sex, batch, and paired repeated-measures designs)."
    ),
    (
        "Consistent with Genome Biology's Method standards, we benchmark OpenKit head-to-head against 15 "
        "harmonized CPU and GPU comparators—plus scAdam, unsupervised de novo Harmony + Leiden clustering paired "
        "with cell-count-weighted per-cluster log2(CP10K+1) empirical Bayes DE (StratLog2EB) or Theorem 2, "
        "donor-weighted least squares (WLS), and three matched forced/abstaining two-way decomposition baselines—"
        "across 1,279,832 quality-controlled cells from 340 unique human donors spanning 17 public datasets (nine "
        "human benchmark systems / ten assay cohorts, deduplicating volunteers P1–P8 shared across GSE164378 3' "
        "and 5'), four orthogonal surface-protein (CITE-seq ADT) cohorts, a 20-replicate known-injection "
        "semi-synthetic misattribution stress test, retrospective clinical validations in COVID-19 blood (46 "
        "donors), multiple myeloma (66 donors), and rheumatoid arthritis (36 donors), and a negative-control "
        "clinical audit in nine-cohort human intervertebral disc degeneration."
    ),
    (
        "We report both where OpenKit delivers decisive defensive gains and its explicit operating boundaries. "
        "Across all nine high-signal master benchmark regimes, OpenKit ranks #1 among all 14 reference-anchored "
        "methods in mean false attribution rate (FAR@10% = 12.48%, FAR@20% = 21.18%, AURC = 0.3952), achieving "
        "statistically significant nine-regime paired Wilcoxon gains over Harmony, CellTypist, Scanpy, scPoli "
        "OpenOOD, scANVI Closed, and Whole-cohort PB (p = 0.0039–0.0469; winning 6/6 independent cohorts in AURC "
        "against Harmony, CellTypist, and scPoli OpenOOD, p = 0.0312). In bone marrow omission stress tests, "
        "multi-cluster OOD subclustering cuts two-fold FAR@10% from 24.6% (1-Bin) to 0.31% in single-thread "
        "same-model ablations, and achieves 1.5% on Fold A (0.9% two-fold mean) versus SingleR's 29.6% on Fold A "
        "(15.0% mean; 16.7–19.7× lower) in the master benchmark. On single-arm support boundaries, OpenKit halves "
        "end-to-end bone marrow emergent-state false calls (13.6% → 6.8%), eliminates fixed-ADT CD14-monocyte "
        "leakage (23.3%/19.2%/14.3% → 0.0%), and resolves large-cohort end-to-end RNA misclassification "
        "bleed-through via proportion-adaptive support (0.5% mean arm proportion: driving controlled true-absent "
        "CD14-monocyte leakage from 30.2% → 0.0% across 6/6 RNA architectures, while in exploratory post-hoc "
        "sensitivity lowering natural E-MTAB-10026 FAR@10% from 40.0% → 26.0% by isolating sparse 0.14% "
        "RNA-assigned healthy plasmablasts). Furthermore, plugging unsupervised de novo Harmony + Leiden clusters "
        "directly into Theorem 2 achieves 0.50% BMMC omission FAR@10%, clarifying the distinct estimands of "
        "whole-tissue accounting versus per-cluster stratified DE."
    ),
    (
        "Equally important, we document OpenKit's failure modes and operating limits transparently: nominal BH "
        "FDR ≤ 0.05 whole-tissue sensitivity contracts on major single-arm compartments (whereas downstream "
        "stratified DE on shared states retains per-lineage power); on >92%-covered natural blood at default "
        "support (blinded E-MTAB-10026), default open-set routing ranks #9/10 at forced top-10% coverage—trailing "
        "scAdam 1-Bin, Whole-cohort PB, Harmony, and OpenKit's own built-in closed mode (which lowers "
        "CanonicalGate FAR@10% from 40.0% to 35.0% in 22.5 s on single-thread CPU vs 32.6 s in open-set mode); "
        "and in cadaveric spine disc tissue (GSE230809), pre-locked replication fails alongside a 10-year "
        "zero-overlap age positivity violation while endothelial-specific marker audits (CDH5/VWF/CLDN5 and "
        "PTPRC/CD68 leukocyte co-expression) resolve apparent PECAM1 discrepancies."
    ),
    (
        "We confirm that: (i) this manuscript is original, has not been published previously, and is not under "
        "consideration by any other journal; (ii) all three authors have read and approved the final manuscript "
        "for submission to Genome Biology; (iii) the authors declare no competing interests and received no "
        "external funding; (iv) all human single-cell datasets analyzed are publicly available, de-identified "
        "cohorts with complete accession numbers and SHA256 input manifests provided in Additional file 2 "
        "(Table S45); and (v) the complete openkit-sc package (MIT license), pre-locked validation protocols, "
        "all 58 audited supplementary tables (Additional file 2: Tables S1–S58), compact sufficient-statistics "
        "fixtures, and a standalone verification suite are openly available on GitHub "
        "(https://github.com/babarose2023/openkit-sc) and archived at Zenodo "
        "(Concept DOI https://doi.org/10.5281/zenodo.24688733). All main and supplementary figures contain zero "
        "AI-generated artwork; all schematic workflow diagrams (Figs. 1A and 6D), axes, typography, and "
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
    cp.created = datetime(2026, 12, 2, 9, 0, 0)
    cp.modified = datetime(2026, 12, 2, 9, 0, 0)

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
        if 3 <= idx <= 10:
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
