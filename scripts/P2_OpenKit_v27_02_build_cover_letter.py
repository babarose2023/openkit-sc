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
    "December 7, 2026",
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
        "In this work, we introduce OpenKit (Python package openkit-sc v2.3.0, MIT license), a defensive open-set "
        "three-way linear counts-per-10,000 (CP10K) accounting and conservation-gated two-stage differential "
        "expression framework engineered specifically for incomplete, cross-platform, and asymmetrically supported "
        "multi-donor clinical cohorts. Uniting protective Stage-1 attribution directly with count-based per-cell-type "
        "DE pipelines, OpenKit integrates five core innovations: (1) explicit isolation of cell states lacking "
        "bilateral donor support (S_insuff) with proportion-adaptive support grounded in O(ε·N_arm) misclassification "
        "scaling, paired with Smyth empirical Bayes moderated-t and Berger 1× intersection-union dominance testing; "
        "(2) a Stage-1 gene-level conservation gate (OpenKit-Gated Two-Stage: R_within ≥ 0.50 and unident_frac ≤ 0.25 "
        "with full-universe BH-FDR) coupled to stratified edgeR/PyDESeq2 testing via the correlation-valid Liu–Xie "
        "Cauchy ACAT omnibus, eliminating boundary-leakage trap markers while restoring >80%–92% count-DE sensitivity; "
        "(3) group-blind donor-harmonized multi-cluster out-of-distribution (OOD) subclustering with zero cell "
        "deletion (plus a built-in closed mode for >92%-covered same-platform references); (4) dataset-standardized "
        "spherical cosine OOD gating with user-configurable anchor recentering that curbs cross-platform distance-"
        "gate saturation across five assay transitions; and (5) exact covariate-adjusted three-way conservation "
        "(Propositions 1–2; max error ≤ 1.24 × 10⁻¹⁴ under OLS and ≤ 3.84 × 10⁻¹⁵ under optional donor-WLS)."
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
        "We report both where OpenKit delivers decisive defensive and biological discovery gains and its explicit "
        "operating boundaries. Across all nine high-signal master benchmark regimes (six independent cohorts, 480,051 "
        "cells), OpenKit ranks #1/16 in nine-regime mean FAR@10% (12.48%) and #1 among all 14 reference-anchored "
        "methods in FAR@20% (21.16%) and AURC (0.3934); eliminating development-cohort weighting (equal-weighted "
        "six-independent-cohort means, n = 6) strengthens OpenKit further to #1/16 OVERALL in BOTH FAR@20% (17.52%) "
        "and AURC (0.3474) and #1 CPU in FAR@10% (9.46%), with significant paired Wilcoxon gains over scPoli OpenOOD, "
        "Scanpy, Harmony, scANVI Closed, RefPCA-Uncal, and Whole-cohort PB (winning 6/6 cohorts in AURC vs Harmony "
        "and scPoli OpenOOD, p = 0.0312). In the non-circular Gamma–Poisson negative-binomial raw-count benchmark "
        "(3 replicates × 1,500 genes × 32 donors across five regimes including single-lineage DE and pure null, "
        "using strictly correlation-valid Liu–Xie ACAT omnibus across all stratified official baselines; Fig. 7A–B; "
        "Table S59), OpenKit-Gated Two-Stage PyDESeq2 achieves the lowest FDP of all count-DE pipelines under "
        "complete reference (4.06%, 91.9% recall, 0.00% trap FPR) and holds 0.00% trap-marker FPR across all "
        "replicates under two omitted lineages (9.50% PyDESeq2 / 11.40% edgeR FDP, 88.3% recall) and single-arm "
        "emergent S_insuff (2.52% / 10.75% FDP, 80.9% recall; 0.33/0.67 calls/1,500 genes under pure null)—versus "
        "45.1%–64.0% FDP (52.2%–100.0% trap FPR) for closed-world official SingleR/CellTypist + PyDESeq2/edgeR/limma "
        "ACAT pipelines and 25.2%–31.9% FDP (43.1%–51.7% trap FPR) for ungated S_shared edgeR; under the fifth "
        "single-lineage DE regime (2.0×/0.5× DE restricted to CD4_T and B_Cell), OpenKit-Gated Two-Stage rescues "
        "sensitivity from 0.0% (linear OpenKit_3Way) to 41.8%–42.0% (17.57%–17.90% FDP) while cutting trap FPR "
        "180–400-fold to 0.24% (vs 37.3%–61.6% FDP / 42.7%–81.8% trap FPR for official SingleR/CellTypist). "
        "On the unified canonical 3,000-gene E-MTAB-10026 panel (Fig. 7C; Tables S60–S61), OpenKit-Gated Two-Stage "
        "edgeR recovers 100% (7/7) of monocyte ISGs (IFI44L, EPSTI1, ISG15, MX1, IFIT3, OAS1, IFI6; FDR 3.13 × 10⁻⁷ "
        "to 8.60 × 10⁻⁶) and 100% (3/3) of S100A8/A9/A12 alarmins while blocking 100% (6/6) of pure-composition "
        "traps (4/6 falsely called by ungated ACAT) and 4/5 mixed markers including NCR3 (R_within = 0.345), while "
        "MAIT-enriched KLRB1 legitimately passes the Stage-1 gate (R_within = 0.724, FDR = 1.04 × 10⁻⁴) reflecting "
        "real within-lymphocyte downregulation (p = 0.0031); multimodal platelet-free 192-ADT auditing confirms "
        "platelet-independent monocyte TPM4 upregulation (16,792 ultra-pure monocytes; log2FC = +1.05, FDR = 3.35 × 10⁻⁸). "
        "Finally, on untouched zero-deletion 66-donor human multiple myeloma (GSE117156, 54,753 cells; Fig. 7D; "
        "Table S62), OpenKit naturally isolates 2 S_insuff compartments (DC_pDC, OOD_4), achieves the sole 0/22 "
        "(0.0%) natural non-plasma trap FPR via OpenKit_3Way (52.9% recall), and lifts within-plasma MM driver "
        "discovery to 69.7% (1,102 FDR ≤ 0.05 calls, rescuing RPS19 from Stage-1 FDR 0.208 → 6.92 × 10⁻⁷) via "
        "OpenKit-Gated Two-Stage edgeR, with 10/22 rare traps blocked at Stage 1 (including VCAM1 [R_within = 0.428], "
        "the sole ungated S_shared false call blocked by the gate) and 4/22 traps remaining vs CellTypist + edgeR ACAT "
        "(99.8% recall, 1/22 traps) on this 94.8%-plasma marrow."
    ),
    (
        "Equally important, we document OpenKit's failure modes and operating limits transparently: nominal BH "
        "FDR ≤ 0.05 whole-tissue sensitivity contracts on major single-arm compartments and single-lineage minor-subset "
        "DE (resolved on shared states by OpenKit-Gated Two-Stage); on >92%-covered natural blood at default "
        "min_group_prop = 0.0 (blinded E-MTAB-10026), default open-set routing ranks #9/10 among pre-locked comparators "
        "(40.0% CanonicalGate, triggering our pre-locked V24 diagnostic boundary; official SingleR 0.5.0 also leads "
        "OpenKit_Open 4/4 in FAR@10%/AURC at 0.0), whereas built-in OpenKit closed mode lowers FAR@10% to 35.0% in "
        "22.5 s CPU (35.7% / 0.6255 in the unified 3,000-gene matched CPU pass, beating BOTH official SingleR 0.5.0 "
        "[36.0% / 0.6305] and official CellTypist 1.7.1 [40.7% / 0.6451, 209.4 s CPU], Table S60) and exploratory "
        "post-hoc min_group_prop = 0.005 lowers OpenKit open to 26.0% (closed 24.7%); in 94.8%-plasma multiple myeloma, "
        "CellTypist + edgeR achieves higher recall and fewer traps than Gated Two-Stage (99.8%, 1/22 vs 69.7%, 4/22), "
        "making joint interpretation with OpenKit_3Way (0/22 traps) essential; and in cadaveric spine disc tissue "
        "spine disc tissue (GSE230809), pre-locked replication fails alongside a 10-year zero-overlap age positivity "
        "violation while endothelial-specific marker audits (CDH5/VWF/CLDN5 and PTPRC/CD68 leukocyte co-expression) "
        "resolve apparent PECAM1 discrepancies."
    ),
    (
        "We confirm that: (i) this manuscript is original, has not been published previously, and is not under "
        "consideration by any other journal; (ii) all three authors have read and approved the final manuscript "
        "for submission to Genome Biology; (iii) the authors declare no competing interests and received no "
        "external funding; (iv) all human single-cell datasets analyzed are publicly available, de-identified "
        "cohorts with complete accession numbers, official package versions, and SHA256 input manifests provided "
        "in Additional file 2 (Table S45); and (v) the complete openkit-sc v2.3.0 package (MIT license; core "
        "SHA256 = 0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8), pre-locked validation "
        "protocols, all 62 audited supplementary tables (Additional file 2: Tables S1–S62), compact "
        "sufficient-statistics fixtures, and an 8-check standalone verification suite (including 11 unit tests) are "
        "openly available on GitHub (https://github.com/babarose2023/openkit-sc) and archived at Zenodo "
        "(Concept DOI https://doi.org/10.5281/zenodo.24688733). All seven main figures (Figs. 1–7) and six "
        "supplementary figures (Figs. S1–S6) contain zero AI-generated artwork; all schematic workflow diagrams "
        "(Figs. 1A and 6D), axes, typography, and statistical plots are editable vector graphics, with dense "
        "single-cell scatter and heatmap layers in Figs. 2–5 and Figs. S1–S2 rasterized at 300 dpi."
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
