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
    "December 3, 2026",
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
        "MrVI), and reference or open-set annotators (e.g., Harmony, SingleR, CellTypist, PopV, scANVI, scPoli, "
        "CellMemory, scAdam) solve complementary parts of this workflow, yet none provides a covariate-adjusted "
        "donor-level accounting identity that explicitly isolates and abstains on single-arm unidentifiable states "
        "while maintaining exact algebraic conservation across named biological compartments."
    ),
    (
        "In this work, we introduce OpenKit (Python package openkit-sc v2.2.0, MIT license), a defensive open-set "
        "three-way linear counts-per-10,000 (CP10K) accounting framework engineered specifically for incomplete, "
        "cross-platform, and asymmetrically supported multi-donor clinical cohorts. Complementing count-based "
        "per-cell-type DE pipelines—and serving cleanly as a protective Stage 1 front-end before downstream "
        "per-state edgeR/DESeq2 testing—OpenKit unites four core components: (1) explicit isolation of cell states "
        "lacking bilateral donor support (S_insuff) with proportion-adaptive support grounded in O(ε·N_arm) "
        "misclassification scaling, paired with Smyth empirical Bayes moderated-t and Berger 1× "
        "intersection-union dominance testing for clean abstention; (2) group-blind donor-harmonized multi-cluster "
        "out-of-distribution (OOD) subclustering with zero cell deletion (plus a built-in closed mode for "
        ">92%-covered same-platform references); (3) dataset-standardized spherical cosine OOD gating with "
        "user-configurable anchor recentering that curbs cross-platform distance-gate saturation across five assay "
        "transitions; and (4) an exact covariate-adjusted three-way conservation identity (Propositions 1–2; max "
        "error ≤ 1.24 × 10⁻¹⁴ under equal-donor OLS and ≤ 3.84 × 10⁻¹⁵ under optional donor-WLS) across arbitrary "
        "linear covariates (age, sex, batch, and paired repeated-measures designs)."
    ),
    (
        "Consistent with Genome Biology's Method standards, we benchmark OpenKit under a single pinned single-thread "
        "BLAS environment (1/1/1/1) head-to-head against 15 harmonized CPU and GPU comparators—including official "
        "BiocPy SingleR 0.5.0 and official CellTypist 1.7.1 (majority_voting=True)—plus an independent "
        "non-circular Gamma–Poisson negative-binomial raw-count benchmark against official PyDESeq2 0.7.0, "
        "official edgeR quasi-likelihood, and official limma (inmoose 0.9.1), scAdam, unsupervised de novo "
        "Harmony + Leiden clustering paired with StratLog2EB or Proposition 2, donor-weighted least squares (WLS), "
        "and three matched forced/abstaining two-way decomposition baselines. Validation spans 1,279,832 "
        "quality-controlled cells from 340 unique human donors across 17 public datasets (nine human benchmark "
        "systems / ten assay cohorts, deduplicating volunteers P1–P8 shared across GSE164378 3' and 5'), four "
        "orthogonal surface-protein (CITE-seq ADT) cohorts, a 20-replicate known-injection semi-synthetic stress "
        "test, retrospective clinical validations in COVID-19 blood (46 donors), multiple myeloma (66 donors), and "
        "rheumatoid arthritis (36 donors), and a negative-control clinical audit in nine-cohort human "
        "intervertebral disc degeneration."
    ),
    (
        "We report both where OpenKit delivers decisive defensive gains and its explicit operating boundaries. "
        "Across all nine high-signal master benchmark regimes (six independent cohorts, 480,051 cells), OpenKit "
        "ranks #1 among all 16 methods in mean false attribution rate (FAR@10% = 12.48%) and #1 among all 14 "
        "reference-anchored methods in FAR@20% (21.16%) and AURC (0.3934), limiting worst-case reference-anchored "
        "FAR@10% regret to 5.67 percentage points (versus 19.41 pp for official SingleR and 21.00 pp for official "
        "CellTypist) and achieving significant nine-regime paired Wilcoxon gains over scPoli OpenOOD, Scanpy, "
        "Harmony, scANVI Closed, RefPCA-Uncal, and Whole-cohort PB (p = 0.0039–0.0469; winning 6/6 independent "
        "cohorts in AURC against Harmony and scPoli OpenOOD, p = 0.0312). In the non-circular negative-binomial "
        "raw-count benchmark (Table S59), OpenKit maintains 0.00%–0.13% empirical FDP and 0.00% trap-marker FPR "
        "across complete-reference shift, two-omitted-lineage, and single-arm emergent regimes, whereas closed-world "
        "official PyDESeq2, edgeR QL, and limma paired with official SingleR or CellTypist collapse to 40.1%–64.5% "
        "FDP under omitted lineages and 34.8%–60.1% FDP under single-arm emergent states. In bone marrow "
        "benchmarks, OpenKit ranks #1/16 under both lineage omission (0.31% FAR@10% vs 24.6% 1-Bin, 1.56% official "
        "SingleR, and 17.23% official CellTypist) and complete reference (5.07%), and ranks #1/13 on Wilk Seq-Well "
        "AuthorFine20 (2.0% vs 10.0% SingleR and 19.7% CellTypist). On single-arm support boundaries, OpenKit "
        "halves end-to-end bone marrow emergent-state false calls (13.6%/13.1%/14.0% → 6.8%), eliminates fixed-ADT "
        "CD14-monocyte leakage (23.3%/19.2%/14.3% → 0.0%), and via proportion-adaptive support (min_group_prop = "
        "0.005) drives controlled true-absent CD14-monocyte RNA leakage from 30.2% → 0.0% across 6/6 RNA "
        "architectures while preserving 0.00% empirical BH FDR across 360,000 global-null permutation tests "
        "(Table S3). Finally, passing OpenKit's S_shared CD14_Mono donor counts directly into official edgeR QL "
        "(Table S61) recovers 100% (6/6) of expressed canonical monocyte ISGs (IFI44L, EPSTI1, ISG15, MX1, OAS1, "
        "IFI6) and 3/3 S100A8/A9/A12 alarmins (FDR 2.18 × 10⁻⁸ to 8.44 × 10⁻⁵)."
    ),
    (
        "Equally important, we document OpenKit's failure modes and operating limits transparently: nominal BH "
        "FDR ≤ 0.05 whole-tissue sensitivity contracts on major single-arm compartments (whereas two-stage "
        "OpenKit → edgeR retains per-lineage power on shared states); on >92%-covered natural blood at default "
        "min_group_prop = 0.0 (blinded E-MTAB-10026), default open-set routing ranks #9/10 at forced top-10% "
        "coverage (40.0% CanonicalGate), whereas built-in OpenKit closed mode lowers FAR@10% to 35.0% in 22.5 s "
        "single-thread CPU (35.7% / 0.6284 in the matched CPU pass, outperforming official SingleR 0.5.0 [36.3% / "
        "0.6367] and official CellTypist 1.7.1 [37.0% / 0.6378, 277.8 s CPU — 8.5× slower than OpenKit open], "
        "Table S60) and exploratory post-hoc min_group_prop = 0.005 lowers OpenKit open to 26.0% (closed 24.7%); "
        "and in cadaveric spine disc tissue (GSE230809), pre-locked replication fails alongside a 10-year "
        "zero-overlap age positivity violation while endothelial-specific marker audits (CDH5/VWF/CLDN5 and "
        "PTPRC/CD68 leukocyte co-expression) resolve apparent PECAM1 discrepancies."
    ),
    (
        "We confirm that: (i) this manuscript is original, has not been published previously, and is not under "
        "consideration by any other journal; (ii) all three authors have read and approved the final manuscript "
        "for submission to Genome Biology; (iii) the authors declare no competing interests and received no "
        "external funding; (iv) all human single-cell datasets analyzed are publicly available, de-identified "
        "cohorts with complete accession numbers, official package versions, and SHA256 input manifests provided "
        "in Additional file 2 (Table S45); and (v) the complete openkit-sc v2.2.0 package (MIT license; core "
        "SHA256 = e6ebb25629fdda12b62152392a9288b81856b2e7182273ed6b2b4f3ff3e978c0), pre-locked validation "
        "protocols, all 61 audited supplementary tables (Additional file 2: Tables S1–S61), compact "
        "sufficient-statistics fixtures, and an 8-check standalone verification suite (including 9 unit tests) are "
        "openly available on GitHub (https://github.com/babarose2023/openkit-sc) and archived at Zenodo "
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
    cp.created = datetime(2026, 12, 3, 9, 0, 0)
    cp.modified = datetime(2026, 12, 3, 9, 0, 0)

    sec = d.sections[0]
    sec.page_width = Mm(210)
    sec.page_height = Mm(297)
    sec.left_margin = Mm(24)
    sec.right_margin = Mm(24)
    sec.top_margin = Mm(22)
    sec.bottom_margin = Mm(22)

    import re
    import pymupdf

    sup_re = re.compile(r"(10)(⁻[⁰¹²³⁴⁵⁶⁷⁸⁹]+|[⁰¹²³⁴⁵⁶⁷⁸⁹]+)|(⁺)|(⁻)")
    sup_trans = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789−+")

    def _add_cover_runs(p, text: str, is_bold: bool = False):
        pos = 0
        for m in sup_re.finditer(text):
            if m.start() > pos:
                r = p.add_run(text[pos:m.start()])
                r.font.name = "Liberation Serif"; r.font.size = Pt(10.5)
                r.font.color.rgb = RGBColor(15, 23, 42); r.bold = is_bold
            if m.group(1) is not None:
                r1 = p.add_run(m.group(1))
                r1.font.name = "Liberation Serif"; r1.font.size = Pt(10.5)
                r1.font.color.rgb = RGBColor(15, 23, 42); r1.bold = is_bold
                r2 = p.add_run(m.group(2).translate(sup_trans))
                r2.font.name = "Liberation Serif"; r2.font.size = Pt(10.5)
                r2.font.color.rgb = RGBColor(15, 23, 42); r2.bold = is_bold
                r2.font.superscript = True
            else:
                tok = m.group(0).translate(sup_trans)
                r2 = p.add_run(tok)
                r2.font.name = "Liberation Serif"; r2.font.size = Pt(10.5)
                r2.font.color.rgb = RGBColor(15, 23, 42); r2.bold = is_bold
                r2.font.superscript = True
            pos = m.end()
        if pos < len(text):
            r = p.add_run(text[pos:])
            r.font.name = "Liberation Serif"; r.font.size = Pt(10.5)
            r.font.color.rgb = RGBColor(15, 23, 42); r.bold = is_bold

    for idx, text in enumerate(COVER_LETTER_PARAS):
        p = d.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(8 if idx < len(COVER_LETTER_PARAS) - 1 else 0)
        p.paragraph_format.line_spacing = 1.18
        if 3 <= idx <= 10:
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        _add_cover_runs(p, text, is_bold=(idx == 1))

    docx_path = OUT / "Cover_Letter_Genome_Biology.docx"
    d.save(str(docx_path))
    subprocess.run(
        ["libreoffice", "--headless", "--convert-to", "pdf", "--outdir", str(OUT), str(docx_path)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    pdf_path = OUT / "Cover_Letter_Genome_Biology.pdf"
    doc_chk = pymupdf.open(str(pdf_path))
    cl_txt = "\n".join(pg.get_text() for pg in doc_chk)
    doc_chk.close()
    assert "¬" not in cl_txt, "Broken '¬' glyph detected in Cover Letter PDF!"
    assert "⁻" not in cl_txt and "⁺" not in cl_txt, "Raw Unicode superscript leaked into Cover Letter PDF!"
    print(f"  [COVER LETTER] {md_path.name}, {docx_path.name}, Cover_Letter_Genome_Biology.pdf generated (0 broken glyphs).")


if __name__ == "__main__":
    main()
