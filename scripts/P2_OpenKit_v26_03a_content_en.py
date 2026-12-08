#!/usr/bin/env python3
"""
P2_OpenKit_v26_03a_content_en.py
Complete, publication-ready *Genome Biology* Method English manuscript content
for OpenKit (openkit-sc; Table 1->5, Fig 1->6, auto-numbered verified Refs 1->86, Tables S1->S61).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

from openkit_refs_registry import (
    build_citation_order,
    resolve_citations_in_str,
    resolve_legends,
    resolve_sections,
    resolve_tables,
)

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_en() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified S_insuff validation + proportion-adaptive min_group_prop rescue paragraphs."""
    dm = pd.read_csv(_V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv", sep="\t")
    dma = dm[dm["GeneSet"] == "AllExpressed"].set_index(["Scenario", "Method"])
    dj = pd.read_csv(_V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv", sep="\t").set_index(["Scenario", "Comparator"])
    ds = pd.read_csv(_V17 / "V26_Sinsuff_SentinelGenes_Audit.tsv", sep="\t")
    db = pd.read_csv(_V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv", sep="\t").groupby(["Label_Source", "Method"])[
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "Indep_WTop20"]
    ].mean()
    d57 = pd.read_csv(_V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv", sep="\t")

    def pct(sc, m, col):
        return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"

    def jci(sc, comp, c_pt, c_lo, c_hi):
        r = dj.loc[(sc, comp)]
        return f"{float(r[c_pt]):+.1f} pp [{float(r[c_lo]):+.1f}, {float(r[c_hi]):+.1f}]"

    def s57_val(sc, gset, arch, mgp, col, cohort=None):
        sub = d57[
            (d57["Scenario"] == sc)
            & (d57["GeneSet"] == gset)
            & (d57["RNA_Architecture"] == arch)
            & (d57["min_group_prop"] == mgp)
        ]
        if cohort is not None:
            sub = sub[sub["Cohort"] == cohort]
        return float(sub.iloc[0][col])

    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())
    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    liu_fdr0 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.0, "FAR_FDR05", "Liu_46d_5P_COVID") * 100
    liu_fdr5 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.005, "FAR_FDR05", "Liu_46d_5P_COVID") * 100
    liu_rec5 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.005, "PureWithin_FDR05", "Liu_46d_5P_COVID") * 100
    ra_far0 = s57_val("Natural_SexAgeBatchAdj", "AllExpressed", "OpenKit_Open", 0.0, "FAR10", "RA_36d_Autoimmune") * 100
    ra_far5 = s57_val("Natural_SexAgeBatchAdj", "AllExpressed", "OpenKit_Open", 0.005, "FAR10", "RA_36d_Autoimmune") * 100
    mm_aurc0 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.0, "AURC", "MARSseq_66d_Myeloma")
    mm_aurc5 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.005, "AURC", "MARSseq_66d_Myeloma")
    mm_rec5 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.005, "PureWithin_FDR05", "MARSseq_66d_Myeloma") * 100
    mm_rec10 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.01, "PureWithin_FDR05", "MARSseq_66d_Myeloma") * 100

    p1 = (
        "Because the 12-state E-MTAB-10026 panel contained zero single-arm S_insuff states, we validated OpenKit "
        "Three-Way against three matched two-way baselines—classical Forced Two-Way (2W_Forced), Drop-and-Renormalize "
        "(2W_DropReNorm, discarding S_insuff cells and renormalizing shared proportions), and Shared-Only Two-Term IUT "
        "(2W_Shared2IUT, masking S_insuff without including Y_d^unident inside Berger's IUT)—holding cell labels W, "
        "covariates X, and the Smyth EB-IUT backend identical (Methods; Supplementary Note S6; Fig. S6; Tables "
        "S51–S55). Pure within-state recall was computed strictly on true Within genes (PureWithin_WTop20) alongside "
        "an independent stratified per-state donor-OLS truth (Indep_WTop20), while zero-positive scenarios "
        "(N_Unident = 0) were marked not estimable (N/E). On BMMC CaseOnly_EmergentState (Table S55; Fig. S6A–B), "
        "OpenKit Three-Way halved end-to-end RNA unidentifiable false calls at 20% coverage against all three baselines "
        f"({bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / {bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% → {bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%) "
        f"and eliminated them under exact 134-ADT labels (→ {bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%). "
        "Across natural zero-deletion blood states (N_Unident = 0, unidentifiable rate N/E)—including E-MTAB-10026 "
        "CD14_Mono_CD169hi (2,107 COVID vs 8 Healthy cells, a continuous interferon-activated substate), clinical "
        "51-state clustering (9 S_insuff states), and Wilk activated granulocytes—OpenKit Three-Way improved pure "
        f"within-state prioritization over 2W_Forced and 2W_DropReNorm (CD169hi PureWithin_WTop20 "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_WTop20')}/"
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_WTop20')}, Indep_WTop20 "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','Indep_WTop20')}, rescuing ISG15, MX1, and OAS1: "
        f"{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}; Table S54) while closely matching 2W_Shared2IUT."
    )

    p2 = (
        "Across controlled pure-antibody asymmetric lineages on E-MTAB-10026 (Platelet_CD41, Plasmablast, "
        "RBC_CD235ab, and CD14_Mono at 0-Healthy and 1-Healthy boundaries; Fig. S6A–D; Tables S51–S52), OpenKit "
        "Three-Way delivered significant paired-jackknife PureWithin_WTop20 gains over 2W_DropReNorm (+13.9 pp "
        "Plasmablast, +21.4 pp RBC_CD235ab, +47.7 pp CD14_Mono; 21/21 block wins) while avoiding 2W_DropReNorm's "
        "190/716 false CD14_Mono calls at nominal BH FDR ≤ 0.05. On major single-arm CD14_Mono (N_Unident = 716; "
        "fixed 192-ADT consistency boundary), OpenKit Three-Way outperformed 2W_Shared2IUT on endpoint 1 by eliminating "
        "unidentifiable false calls @20% from 23.3% (2W_Forced), 19.2% (2W_DropReNorm), and 14.3% (2W_Shared2IUT) to 0.0% "
        f"(Δ vs 2W_Shared2IUT = {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}, "
        "21/21 wins) while restoring exact total conservation (vs 0.84 error in 2W_Shared2IUT; Indep_WTop20 40.3% vs "
        "30.7% 2W_DropReNorm and 44.9% 2W_Shared2IUT [−4.5 pp NS]). As mathematically expected when simplex dilution "
        "and Y_d^unident enter whole-tissue Berger IUT, high-variance single-arm compartments trade nominal whole-tissue "
        "BH FDR ≤ 0.05 sensitivity for zero unidentifiable calls (Plasmablast 71.0%/74.5% → 56.7%; RBC 77.0%/72.4% → "
        "11.9%; CD14_Mono 37.2%/81.4% → 0.0%; clinical 51-state 53.7%/51.9% → 35.6%; Fig. S6C), whereas downstream "
        "stratified per-state DE on S_shared retains cell-type-specific power."
    )

    p3 = (
        "Critically, an initial end-to-end RNA transfer check on pure-ADT CD14_Mono removal (Table S53) exposed a "
        "fundamental scaling boundary: under a fixed O(1) absolute cell floor (≥ 10 cells and ≥ 2 donors/arm; "
        "min_group_prop = 0.0), unavoidable cross-lineage RNA misclassification at rate ε ≈ 0.2% generates O(ε·N_arm) "
        "false cells that inevitably exceed 10 cells once an experimental arm reaches N_arm ≥ 5,000–10,000 cells, "
        "preventing S_insuff from triggering across all five RNA architectures (OpenKit unidentifiable false calls @20% "
        "= 18.5%, 9 FDR ≤ 0.05 false calls). Diagnostic cross-tabulation revealed two distinct mechanisms (Table S57): "
        "first, in ADT-only removal, 93.3% (1,138/1,220) of healthy cells classified as CD14_Mono by RNA were genuine "
        "multimodal CD14 monocytes falling below the strict surface-antibody gate (q_ctrl = 3.00%, so a 0.5% floor "
        "cannot isolate CD14_Mono there and slightly elevates PureADT_0Hlt unidentifiable false calls from 18.5% to "
        "23.7%, 9 → 13 FDR calls); second, after removing all multimodal CD14 monocytes from Healthy so only genuine "
        "RNA misclassification remained (82/40,378 cells, 0.203%), those 82 cells still breached the O(1) 10-cell floor "
        f"across all six RNA architectures (OpenKit unidentifiable false calls @20% = "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'Unident_FC_Cov20')*100:.1f}%, "
        f"FAR@10% = {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'FAR10')*100:.1f}%, "
        "3 FDR ≤ 0.05 false calls; scAdam 1-Bin: 28 false calls). Enabling proportion-adaptive support "
        "(min_group_prop = 0.005, requiring ≥ 0.5% mean arm proportion; default 0.0) resolved this large-cohort "
        "bleed-through cleanly across all 6/6 RNA architectures: CD14_Mono triggered S_insuff in every model, driving "
        "unidentifiable false calls @20% to 0.0% in 6/6 (OpenKit 30.2% → 0.0%), eliminating FDR ≤ 0.05 unidentifiable "
        "calls to 0 in 6/6 (OpenKit 3 → 0 while retaining 257 total FDR calls; scAdam 1-Bin 28 → 0 as total calls dropped 336 → 9), slashing OpenKit FAR@10% from 82.7% to "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% "
        f"(AURC {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'AURC'):.4f} → "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'AURC'):.4f}), and "
        f"lifting PureWithin_WTop20 from {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'PureWithin_WTop20')*100:.1f}% "
        f"to {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'PureWithin_WTop20')*100:.1f}% "
        "(conservation 9.58 × 10⁻¹⁶; whole-tissue PureWithin_FDR05 contracting 36.1% → 0.0% as expected for a major "
        "single-arm lineage). In an exploratory post-hoc sensitivity on untouched natural E-MTAB-10026 (Table S57; within 0.3–0.7 pp of the independently refitted Table S60 pass), "
        "healthy donors carried only 0.14% RNA-assigned Plasmablasts (59 vs 3,376 COVID cells, 14.9×; vs 0.374% healthy "
        "/ 6.13× in 192-ADT ground truth, Table S49) and 0.18% OOD_4; isolating those sparse compartments at "
        "min_group_prop = 0.005 lowered OpenKit FAR@10% across 6/6 architectures—from 40.0% to "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% (CanonicalGate; "
        f"FDR ≤ 0.05 FAR 48.4% → {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%; "
        f"PureWithin_FDR05 49.6% → {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'PureWithin_FDR05')*100:.1f}%; "
        f"MarkerExcluded FAR@10% 46.5% → {s57_val('Natural_96d_CanGate','MarkerExcluded','OpenKit_Open',0.005,'FAR10')*100:.1f}%) "
        f"and from 43.0% to {s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% "
        f"(CrossSite; FDR FAR 51.5% → {s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%; "
        f"PureWithin_FDR05 64.6% → {s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'PureWithin_FDR05')*100:.1f}%), "
        f"while closed mode reached {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% / "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% by removing 51 "
        "non-immunoglobulin secretory, mitochondrial, and proteasome false positives (+7.2 to +8.3 pp PureWithin_WTop20). "
        "Crucially, independent specificity validation across three untouched retrospective large cohorts (Table S57) "
        f"confirmed safety at min_group_prop = 0.005—lowering Liu 46d FDR FAR ({liu_fdr0:.1f}% → {liu_fdr5:.1f}%) at "
        f"unchanged {liu_rec5:.1f}% recall, modestly improving RA 36d FAR@10% ({ra_far0:.1f}% → {ra_far5:.1f}%), and "
        f"preserving MARS-seq 66d (0.0% FAR, AURC {mm_aurc0:.4f} → {mm_aurc5:.4f}, recall {mm_rec5:.1f}%, whereas pushing "
        f"to 0.01 over-isolated OOD_4 and dropped recall to {mm_rec10:.1f}%)—and kept BMMC invariant (0.31% Omit16, "
        "7.04% emergent). Conversely, small 13-donor Wilk (n_ctrl = 6; single-thread baseline 3.3%) "
        "over-excluded shared Plasmablasts at 0.005 (3.3% → 18.7%; invariant at 0.002), "
        "establishing a principled deployment rule: default min_group_prop = 0.0 for small cohorts (n_arm < 20) and "
        "0.005 for large cohorts (n_arm ≥ 20 / N_arm ≥ 20,000 cells)."
    )

    return [
        ("Independent S_insuff validation and proportion-adaptive end-to-end RNA rescue", p1),
        (None, p2),
        (None, p3),
    ]


META_EN = {
    "article_type": "METHOD  |  Open Access",
    "journal_tag": "OpenKit — Method Manuscript (Genome Biology Format)",
    "title": (
        "Open-set three-way attribution isolates unidentifiable cell-state contributions and "
        "separates composition shifts from covariate-adjusted within-state changes"
    ),
    "running_title": "OpenKit: Open-Set Three-Way Attribution & Unidentifiable Isolation",
    "authors": "Jiang Zhang1,2*, Zihan Dong2, Ming Li2",
    "affiliations": (
        "1 Department of Orthopedics, Huashan Hospital, Fudan University, Shanghai, China. "
        "2 Shenzhen University Medical School, Shenzhen, China. "
        "*Correspondence: Jiang Zhang (2022221216@email.szu.edu.cn). "
        "Co-author emails: Zihan Dong (18594277504@163.com); Ming Li (lingmingwry@163.com)."
    ),
    "keywords": [
        "Single-cell RNA sequencing",
        "Pseudobulk differential expression",
        "Compositional confounding",
        "Open-set out-of-distribution detection",
        "Kitagawa–Oaxaca–Blinder decomposition",
        "Empirical Bayes moderated inference",
        "Cross-platform atlas transfer",
        "Intervertebral disc degeneration",
    ],
}

# Genome Biology official Method Abstract rule: unstructured single paragraph, <= 100 words, zero citations!
ABSTRACT_EN = (
    "Separating composition shifts from intrinsic regulation in single-cell cohorts fails under "
    "unmodeled lineages, platform shifts, or single-arm states. OpenKit unites spherical "
    "out-of-distribution subclustering, proportion-adaptive single-arm isolation, exact covariate "
    "conservation, and a conservation gate for count differential expression. In pan-lineage "
    "negative-binomial benchmarks under omitted or single-arm lineages, gated OpenKit holds 0.00% "
    "trap false positives (2.5%–11.4% FDP; 81%–92% recall) versus 45%–64% FDP for official "
    "pipelines. Across 1,279,832 human cells (340 donors), OpenKit leads six cohorts (0.3474 AURC), "
    "recovers 7/7 monocyte ISGs, and isolates natural myeloma compartments."
)

_RAW_TABLES_EN = {
    "Table_1": {
        "title": "Table 1. Audited human single-cell benchmark and clinical inventory (1,279,832 QC cells across 340 unique donors from 17 public datasets organized into nine human benchmark systems / ten assay cohorts).",
        "headers": ["Human System / Cohort", "Role", "Assay / Modality", "QC Cells", "Donors", "Reference Truth / Clinical Audit", "Covariate Design"],
        "rows": [
            ["PBMC 3' Reference (Hao et al., GSE164378)§", "Reference atlas", "10x 3' CITE-seq", "161,764", "8§", "8 major leukocyte states", "Group-blind ref"],
            ["BMMC 134-ADT (GSE194122)", "Dev / Omission (30 combos)", "10x 3' + 134-ADT", "90,261", "9", "Orthogonal 134-ADT CLR truth", "Unadj & 4v4 null"],
            ["COVID-19 39-ADT (GSE155673)", "Dev / Natural & Pure-ADT", "10x 3' + 39-ADT", "56,482", "12", "Author ref + Pure 39-ADT zero-RNA", "~Cond (+Age+Sex)"],
            ["Wilk COVID-19 (GSE150728)", "Dev / Cross-platform", "Seq-Well microwell", "44,721", "13", "AuthorCoarse13 & AuthorFine20", "~Condition"],
            ["MARS-seq Myeloma (GSE117156)*", "Retrospective 1 (Locked)", "Plate MARS-seq", "54,753", "66", "Author marrow + B-omit stress", "~MM_Status"],
            ["Liu COVID-19 5' (GSE161918)*", "Retrospective 2 (Locked)", "10x 5' v1", "125,117", "46", "Author PBMC + bio attribution", "~COVID+Age+Sex"],
            ["RA Autoimmune Blood (CELLxGENE)*", "Retrospective 3 (Locked)", "10x 3' v3 multi-batch", "108,717", "36", "Author PBMC + Mono/B omit", "~RA+Sex+Age+Batch"],
            ["Vaccination 5' 54-ADT (GSE164378)§", "Cross-Chem Sparse Ctrl", "10x 5' + 54-ADT", "49,147", "8 (×2 tp)§", "Pure 54-ADT zero-RNA (85 TP)", "~Day2 + Donor"],
            ["Stephenson 192-ADT (E-MTAB-10026)†", "Blinded External (Locked)", "10x 5' + 192-ADT", "214,362", "96", "192-ADT CanGate & CrossSite + S_insuff", "~COVID+Site+Sex+Age_z"],
            ["Human Spine IVDD (9 cohorts)‖", "Clinical Stress Test", "10x 3' scRNA-seq", "374,508", "54", "Locked GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["Total Audited Inventory", "9 systems / 10 assay cohorts", "4 scRNA platforms", "1,279,832", "340§", "4 Pure-ADT + 3 Retro + Spine", "Exact Proposition 2"],
        ],
        "footnote": "§Donor deduplication: Row 1 (10x 3' reference) and Row 8 (10x 5' Day 0/Day 2 vaccination, 8 volunteers × 2 timepoints) derive from Hao et al. GSE164378 [@Hao2021] profiling the identical eight volunteers (P1–P8); summing ten cohort rows gives 348 donor-cohort entries minus 8 overlapping volunteers = 340 unique human donors across 17 public datasets organized into nine human benchmark systems (ten assay cohorts; Spine = 7 discovery + 2 external studies, 54 distinct donors). *Pre-locked retrospective external validation cohorts untouched during OpenKit hyperparameter design (Row 7: Binvignat et al., CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b; Age = CELLxGENE development_stage). †Timestamp-locked blinded external validation cohort (blinded protocol SHA256 = ffca4b46..., executed four-method S_insuff protocol SHA256 = cda42293...; Cambridge + Newcastle 96 ADT+ baseline donors, ≤ 2,500 cells/donor; GSE228597 excluded prior to modeling due to 100% case–batch collinearity); both pre-specified zero-RNA 192-ADT truths (CanonicalGate and CrossSite; 68.55% cell concordance) are reported side-by-side (Note S5). ‖Spine IVDD comprises a 7-cohort multi-compartment human IVD discovery atlas (253,686 cells, 27 donors: 183,344 NP, 33,366 AF, 36,976 CEP across surgical NP plus cadaveric/organ-donor NP/AF/CEP and Modic CEP: GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889), external surgical NP (GSE153066), and external cadaveric NP (GSE230809; 10x 3' single-cell dissociation). Input SHA256 hashes are archived in Supplementary Table S45 (Additional file 2)."
    },
    "Table_2": {
        "title": "Table 2. Paired-donor and delete-group jackknife contrasts at 10% and 20% coverage (negative values favor OpenKit; symmetric per-block re-runs except fixed-upstream rows§).",
        "headers": ["Cohort / Regime (Resampling)", "Comparator", "ΔFAR@10% (95% CI, pp)", "ΔFAR@20% (95% CI, pp)", "ΔAURC (95% CI)", "Win Subsets (AURC)"],
        "rows": [
            ["Wilk Seq-Well 13d (LOO-13)", "Harmony 3-Way", "−6.00 [−35.67, +23.67]", "−8.00 [−59.50, +43.50]", "−0.0464 [−0.3060, +0.2132]", "12/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "Scanpy 3-Way§", "−7.67 [−30.16, +14.82]", "−8.16 [−54.94, +38.62]", "−0.0548 [−0.2793, +0.1697]", "12/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "SingleR 3-Way§", "+2.66 [−4.95, +10.27]", "+3.67 [−13.55, +20.89]", "+0.0112 [−0.0760, +0.0984]", "5/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "CellTypist 3-Way", "+3.00 [−9.06, +15.06]", "+6.00 [−34.31, +46.31]", "+0.0123 [−0.1878, +0.2124]", "6/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "Whole-cohort PB", "−48.67 [−127.01, +29.67]", "−39.83 [−119.75, +40.09]", "−0.2568 [−0.7688, +0.2552]", "13/13"],
            ["GSE155673 12d (LOO-12)", "Harmony 3-Way", "−16.33 [−111.54, +78.88]", "−15.16 [−98.15, +67.83]", "−0.1165 [−0.6258, +0.3928]", "9/12"],
            ["GSE155673 12d (LOO-12)", "SingleR 3-Way§", "−11.00 [−77.63, +55.63]", "−15.00 [−80.28, +50.28]", "−0.1153 [−0.5064, +0.2758]", "12/12"],
            ["GSE155673 12d (LOO-12)", "CellTypist 3-Way", "−15.33 [−90.25, +59.59]", "−17.66 [−80.14, +44.82]", "−0.1234 [−0.4880, +0.2412]", "12/12"],
            ["MARS-seq 66d* (22×3d blk)", "Harmony 3-Way", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0022 [−0.0604, +0.0560]", "13/22"],
            ["MARS-seq 66d* (22×3d blk)", "SingleR 3-Way§", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0029 [−0.0529, +0.0471]", "15/22"],
            ["MARS-seq 66d* (22×3d blk)", "CellTypist 3-Way†", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "+0.0027 [−0.0439, +0.0493]", "0/22"],
            ["Liu COVID 46d* (23×2d blk)", "Harmony 3-Way", "+0.33 [−3.08, +3.74]", "−0.66 [−6.39, +5.07]", "−0.0008 [−0.0216, +0.0200]", "18/23"],
            ["Liu COVID 46d* (23×2d blk)", "SingleR 3-Way§", "+1.00 [−3.73, +5.73]", "+0.34 [−6.07, +6.75]", "+0.0053 [−0.0117, +0.0223]", "0/23"],
            ["Liu COVID 46d* (23×2d blk)", "CellTypist 3-Way†", "+0.33 [−3.66, +4.32]", "+1.34 [−5.32, +8.00]", "+0.0103 [−0.0076, +0.0282]", "0/23"],
            ["RA Blood 36d* (18×2d blk)", "Harmony 3-Way", "−0.33 [−20.87, +20.21]", "−3.50 [−15.65, +8.65]", "−0.0087 [−0.0443, +0.0269]", "17/18"],
            ["RA Blood 36d* (18×2d blk)", "SingleR 3-Way§", "+0.67 [−10.50, +11.84]", "−2.83 [−13.06, +7.40]", "−0.0034 [−0.0253, +0.0185]", "17/18"],
            ["RA Blood 36d* (18×2d blk)", "CellTypist 3-Way†", "0.00 [−19.71, +19.71]", "−3.83 [−14.70, +7.04]", "−0.0074 [−0.0388, +0.0240]", "17/18"],
            ["Pure 39-ADT Omit (LOO-12)", "Harmony 3-Way", "−7.39 [−46.35, +31.57]", "+0.18 [−28.53, +28.89]", "−0.0066 [−0.1495, +0.1363]", "10/12"],
            ["Pure 39-ADT Omit (LOO-12)", "scPoli OpenOOD§", "−5.28 [−43.55, +32.99]", "−2.82 [−18.61, +12.97]", "−0.0111 [−0.0918, +0.0696]", "10/12"],
            ["Pure 39-ADT Omit (LOO-12)", "scANVI OpenOOD§", "+3.52 [−47.99, +55.03]", "+10.39 [−30.58, +51.36]", "+0.0466 [−0.1498, +0.2430]", "1/12"],
            ["E-MTAB CanGate‡ (pure Ab)", "scANVI OpenOOD§", "+1.33 [−4.55, +7.21]", "+1.00 [−3.68, +5.68]", "+0.0089 [−0.0065, +0.0243]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "scAdam OpenOOD§", "+2.00 [−8.03, +12.03]", "+1.84 [−3.63, +7.31]", "+0.0080 [+0.0009, +0.0151]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "scAdam 1-Bin§", "+7.33 [−3.33, +17.99]", "+6.00 [−2.16, +14.16]", "+0.0423 [+0.0045, +0.0801]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "OpenKit (1-bin mode)", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Harmony 3-Way", "+5.33 [−8.30, +18.96]", "+5.67 [−7.68, +19.02]", "+0.0306 [−0.0314, +0.0926]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Whole-cohort PB", "+11.33 [−7.06, +29.72]", "+8.34 [−4.00, +20.68]", "+0.0526 [−0.0162, +0.1214]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scANVI OpenOOD§", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam OpenOOD§", "+2.00 [−7.15, +11.15]", "+1.50 [−2.88, +5.88]", "+0.0016 [−0.0062, +0.0094]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam 1-Bin§", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "OpenKit (1-bin mode)", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "Whole-cohort PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "Unbounded normal-approximation jackknife 95% CIs (point ± 1.96 × SE_jack) are reported verbatim from unified single-thread Tables S10, S13, S27, S37–S39, and S47; on small n = 12–13 cohorts (Wilk, GSE155673), non-smooth top-k rank fluctuations can produce wide intervals past ±100 pp. *Pre-locked retrospective external cohorts evaluated via stratified delete-group jackknife (22×3d MARS-seq 66d, 23×2d Liu 46d, 18×2d RA 36d). †In all five CPU jackknife cohorts, OpenKit, Harmony, and official CellTypist 1.7.1 (majority_voting=True) were re-run from scratch inside every block (Tables S10, S13, S37–S39). ‡Blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; evaluated at default min_group_prop = 0.0 in Tables S46–S47; exploratory post-hoc min_group_prop = 0.005 sensitivity in Table S57): 'OpenKit (1-bin mode)' denotes built-in n_ood_clusters = 1 ablation inside the same openkit-sc package. §Cell-wise reference mappers (official BiocPy SingleR 0.5.0 and Scanpy ingest, whose per-cell labels are invariant to deleting other donors) and fixed-upstream GPU comparators (scANVI, scPoli, scAdam) sliced full-cohort cell predictions with Proposition 2 recomputed per block."
    },
    "Table_3": {
        "title": "Table 3. Unified single-thread nine-regime zero-NaN master benchmark across all 16 harmonized methods including official BiocPy SingleR 0.5.0 and CellTypist 1.7.1 (ranked by nine-regime mean FAR@10%).",
        "headers": ["Method", "Arch.", "Mean FAR@10%", "Mean FAR@20%", "Mean AURC", "BMMC Omit16 (FAR@10%)", "BMMC Comp10 (FAR@10%)", "Wilk SeqWell (FAR@10%)", "GSE155673 12d (FAR@10%)", "Liu 46d (AURC)", "RA Nat (AURC)"],
        "rows": [
            ["OpenKit", "Open 3-Way CPU", "12.48%", "21.16%", "0.3934", "0.31%", "5.07%", "3.33%", "14.00%", "0.2836", "0.5644"],
            ["Soft-kMeans-Nbhd", "Ref-free Soft-kM", "13.02%", "21.10%", "0.3919", "0.33%", "7.53%", "4.00%", "17.00%", "0.2879", "0.5924"],
            ["scANVI OpenOOD", "GPU Deep Open", "13.06%", "22.46%", "0.4016", "2.90%", "5.43%", "3.00%", "8.33%", "0.2775", "0.5756"],
            ["scANVI 1-Bin", "GPU Deep 1-Bin", "14.09%", "23.33%", "0.4076", "7.46%", "5.43%", "3.67%", "11.33%", "0.2787", "0.5760"],
            ["scPoli Closed", "GPU Deep Closed", "14.59%", "24.28%", "0.4157", "5.29%", "7.60%", "1.00%", "20.00%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU Deep 1-Bin", "15.14%", "24.37%", "0.4209", "6.62%", "8.13%", "19.67%", "8.33%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU Deep Open", "15.79%", "25.38%", "0.4235", "3.63%", "7.47%", "5.33%", "31.33%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "1-Bin Unknown", "15.87%", "25.13%", "0.4228", "24.60%", "5.43%", "4.33%", "11.33%", "0.2746", "0.5714"],
            ["SingleR 3-Way", "Official BiocPy", "15.95%", "25.92%", "0.4251", "1.56%", "11.00%", "0.67%", "25.00%", "0.2783", "0.5678"],
            ["Harmony 3-Way", "Closed 3-Way", "17.10%", "26.71%", "0.4283", "2.21%", "8.20%", "9.33%", "30.33%", "0.2844", "0.5731"],
            ["Hard LogReg", "Closed 3-Way", "17.90%", "27.72%", "0.4355", "13.35%", "9.00%", "2.67%", "31.00%", "0.2731", "0.5729"],
            ["CellTypist 3-Way", "Official MV", "18.15%", "27.37%", "0.4344", "17.23%", "11.50%", "0.33%", "29.33%", "0.2733", "0.5718"],
            ["scANVI Closed", "GPU Deep Closed", "18.91%", "28.24%", "0.4370", "14.46%", "8.77%", "3.00%", "37.33%", "0.2749", "0.5746"],
            ["Scanpy 3-Way", "Closed 3-Way", "19.19%", "28.43%", "0.4381", "9.83%", "12.03%", "11.00%", "30.00%", "0.2735", "0.5765"],
            ["RefPCA-Uncal", "Uncal Ref-PCA", "20.62%", "28.38%", "0.4321", "11.54%", "9.60%", "8.33%", "9.67%", "0.3027", "0.6335"],
            ["Whole-cohort PB", "Total Contrast", "39.47%", "46.41%", "0.5637", "68.62%", "68.57%", "52.00%", "49.33%", "0.2876", "0.5790"],
        ],
        "footnote": "Bold values denote the best (lowest) score in each numeric column. All 10 CPU methods were evaluated under a single unified pinned single-thread BLAS environment (1/1/1/1; Methods) using genuine official BiocPy singler 0.5.0 ('SingleR 3-Way') and official celltypist 1.7.1 with majority_voting=True ('CellTypist 3-Way'); 'Soft-kMeans-Nbhd' is a 24-cluster reference-free soft k-means neighborhood baseline (not miloDE). All 16 methods share identical full-library CP10K inputs, identical donor matrices, and (for all 14 state-anchored methods) the exact Proposition 2 three-way EB-IUT backend. Means average across all nine high-signal regimes spanning six independent cohorts (480,051 cells): (1) BMMC_Omit16, (2) BMMC_Comp10 (matched 7-lineage), (3) BMMC_Emerg4, (4) GSE155673_12d, (5) Wilk_SeqWell_13d, (6) MARSseq_66d, (7) Liu_5P_46d, (8) RA_Natural_36d, and (9) RA_Omit_36d (complete 16×10 matrices in Supplementary Tables S32–S34 and Figs. S1A, S2). To eliminate development-cohort weighting (BMMC 3×, RA 2×), equal-weighted six-independent-cohort means rank OpenKit #1/16 overall in BOTH FAR@20% (17.52% vs Soft-kMeans-Nbhd 17.62%, GPU scANVI OpenOOD 17.71%, official SingleR 21.27%, official CellTypist 21.94%) and AURC (0.3474 vs Soft-kMeans-Nbhd 0.3478, GPU scANVI OpenOOD 0.3510, SingleR 0.3747, CellTypist 0.3793) and #1 CPU in FAR@10% (9.46%, #2/16 overall behind GPU scANVI OpenOOD 9.16%). Sparse-signal GSE164378 (N_TruePos = 85/3,000) is reported separately in Fig. 6A and Table S24."
    },
    "Table_4": {
        "title": "Table 4. CPU runtime breakdown (one-time reference fitting vs post-fit query scaling), Proposition 2 conservation, and practical deployment guide.",
        "headers": ["Benchmark / Operational Stage", "Scale / Design", "Wall Time / Conservation Error", "Operational Recommendation & Boundary"],
        "rows": [
            ["One-Time Reference Model Fit", "10,000 Liu / 15,916 Hao PBMC", "9.36 s / 14.95 s (once per ref)", "Reusable across unlimited query cohorts (Table S42)"],
            ["Post-Fit Query Scaling (5k → 80k)", "3k genes, 46d (~COVID+Age+Sex)", "0.352 s → 4.693 s (β err ≤ 1.55×10⁻¹⁵)", "Linear O(N) CPU scaling (0.59 s / 10k cells; Table S41)"],
            ["Blinded 96-Donor End-to-End", "214,362 PBMCs (~COVID+Site+Sex+Age_z)", "32.6 s open / 22.5 s closed (1-thr CPU)", "4.4× faster than GPU scANVI; 3.2×–8.5× faster than CellTypist; 52.6× vs scPoli"],
            ["Paired Longitudinal Conservation", "49.1k cells, 8×2 (~Day2+Donor)", "β err = 1.85×10⁻¹⁵; 0 FDR≤0.10 calls", "Sparse signal (85 TP): use FDR abstention, not forced top-10%"],
            ["Spine IVDD Covariate Conservation", "GSE230809 (~Deg+Age) / GSE153066 (+Sex)", "β err = 6.99×10⁻¹⁵ / 1.24×10⁻¹⁴", "Audit covariate positivity; abstain on FDR when n ≤ 16"],
            ["Omitted Lineages / Cross-Platform", "BMMC, Seq-Well, MARS-seq, RA", "enable_ood=True (default); Dist OOD ≤1.65%", "Primary defensive niche; cuts BMMC omission FAR 5× vs SingleR & 55× vs CellTypist"],
            ["Large Cohort Asymmetric Support", "n_arm ≥ 20 / N_arm ≥ 20k (E-MTAB, Liu, RA, MM)", "min_group_prop=0.005 (β err ≤ 1.33×10⁻¹⁵)", "0.00% null FDR (Table S3); eliminates true-absent RNA CD14 bleed-through (30.2%→0.0%; Table S57)"],
            ["OpenKit-Gated Two-Stage Count DE", "S_shared → edgeR/PyDESeq2 + ACAT + Gate", "R_within ≥ 0.50 & unident_frac ≤ 0.25", "0.00%–0.24% NB trap FPR across pan- & 1-lineage DE (Table S59); 7/7 E-MTAB ISGs (Table S61); 69.7% MM drivers (Table S62)"],
            ["High-Coverage Ref (>92%) / No Atlas", "BMMC Comp10, E-MTAB / De Novo Leiden", "enable_ood=False (35.0%; post-hoc 0.005: 24.7%/31.7%) / 0.50% BMMC", "Toggle enable_ood=False on >92% ref; pair with OpenKit-Gated Two-Stage count DE (Tables S58–S62)"],
        ],
        "footnote": "All CPU timings were measured single-node without GPU acceleration (Tables S41–S42, S45–S46, S60). All analyses use the unified openkit-sc v2.3.0 package (core SHA256 = 0cd3c096...; archived at https://github.com/babarose2023/openkit-sc and Zenodo Concept DOI https://doi.org/10.5281/zenodo.24688733)."
    },
    "Table_5": {
        "title": "Table 5. openkit-sc implementation specification and benchmark evaluation rules.",
        "headers": ["Module / Protocol Layer", "Code Location", "Exact Parameter / Implementation Specification", "Verification / Boundary Note"],
        "rows": [
            ["Five-Head Ensemble (G1–G5)", "transfer.py:87–245", "G1 uncentered row-L2 cosine; G2 col-wise z-scored ([−8,8]) row-L2 cosine; G3 col-z spherical PCA L2 LogReg (C=2.0, ≤40 PCs); G4 col-z spherical PCA MLP (64,32, α=0.01, ≤80 ep); G5 ref-standardized PCA LogReg (C=0.5); query-side 40-PC column Z-scoring (transfer.py:209) aligns cross-platform PC scales prior to spherical L2 projection; G3–G5 trained on ≤15k balanced ref cells", "NLL temperature T_g via min(n_ref_d, 4) donor folds; w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20; skew warning on severely imbalanced tissues (e.g., avascular NP)"],
            ["Spherical OOD Gate", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2); MAD_ref = max(1.4826·median|d_cos−m_ref|, 10⁻³); pooled OOD q_ref = quantile(oof_d_cos, 0.98); z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "Anchors A={max p_ens ≥ 0.70}; enable_anchor_recenter exposed in pipeline/CLI (default True): if |A|≥200, τ_query = max(q_ref, m_anc + z_ref·max(MAD_anc, MAD_ref)); union OOD: d_cos>τ_query or max p_ens<0.55"],
            ["OOD Subclustering & Operating Modes", "pipeline.py:28–255", "enable_ood=True (default): triggers at N_ood ≥ 100 (≤800 dispersed genes, ≤15 PCs, donor Harmony 8 iter, nc = min(4, max(1, N_ood//200)) via MiniBatchKMeans); enable_ood=False routes closed-world (K_open = K_ref)", "Zero cells deleted; toggle enable_ood=False on >92%-covered same-platform references (Fig. 6D)"],
            ["Bilateral Support & Donor Weights", "inference.py:320–515", "S_shared iff both arms have total cell weight ≥ 10.0, mean arm proportion ≥ min_group_prop (default 0.0; 0.005 for n_arm ≥ 20 / N_arm ≥ 20k), AND ≥ min(2, n_arm) donors ≥ 2.0 cells; optional positive donor_weights (WLS via shared W^{1/2})", "Exact conservation Y_d^tot ≡ Y_d^shift + Y_d^within + Y_d^unident (Proposition 1) and β̂_tot ≡ β̂_shift + β̂_within + β̂_unident (Proposition 2; ≤ 1.24×10⁻¹⁴ OLS; ≤ 3.84×10⁻¹⁵ WLS; Table S58)"],
            ["Statistical Dominance IUT", "inference.py:515–555", "1× strict magnitude dominance |β_within| > max(|β_shift|, |β_unident|) on paired contrasts Y_wi ± Y_sh (and Y_wi ± Y_unid); Smyth prior df d_0 clipped to [0.1, 100]", "Smyth EB moderated-t on active genes (mean_d e_d > 0.05); p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) passed directly to BH-FDR"],
            ["Stage-1 Conservation Gate & ACAT", "inference.py:911–1031", "combine_acat_omnibus (Liu–Xie Cauchy ACAT with p==1 → 1−1/K guard); apply_openkit_conservation_gate: R_within = |β_within| / (|β_within| + |β_shift| + |β_unident| + ε) ≥ 0.50 & unident_frac ≤ 0.25; full-G conservative BH-FDR", "Blocks boundary-leakage trap markers (0.00% pan-DE / 0.24% 1-lin NB trap FPR) while boosting recall (81%–92% pan; 42% vs 0% 1-lin; Fig. 7; Tables S59, S61–S62)"],
            ["Benchmark Truth Labeler", "inference.py:757–772", "Evaluation margin (mag_thresh = 0.15): Comp/Within if ≥ 0.15 & > 1.5× others; Unident if ≥ 0.15 & > 1.25× others; Null if all < 0.075", "Audits upstream routing fidelity; complemented by non-circular Gamma–Poisson NB count benchmark vs official PyDESeq2/edgeR/limma ACAT (Table S59) and Indep_WTop20 (Fig. S6)"],
            ["Tie-Safe Risk–Coverage & Zero-Call", "inference.py:814–905", "Stable mergesort descending confidence; tied blocks replaced by exact block mean; 40-grid trapezoid AURC (5%–100% cov)", "When N_Called = 0 at nominal BH FDR ≤ 0.05/0.10, empirical FAR returns NaN and is reported as N/A (never plotted at 0%)"],
            ["Verification & Archive Scope", "Table S45; GitHub/Zenodo", "Unified single-thread BLAS (1/1/1/1) across all CPU benchmarks: bitwise repeatability (max |diff|=0.0) on bundled BMMC Fold A; core composite SHA256 = 0cd3c096...", "All 11/11 unit tests + 8-check standalone verification suite pass (Tables S1–S62)"],
        ],
        "footnote": "Unified openkit-sc v2.3.0 core composite SHA256 (baselines.py + inference.py + pipeline.py + transfer.py) = 0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8, openly archived at https://github.com/babarose2023/openkit-sc and Zenodo Concept DOI https://doi.org/10.5281/zenodo.24688733."
    },
}

_RAW_SECTIONS_EN = [
    (
        "Background",
        [
            (
                None,
                "Multi-donor single-cell RNA sequencing (scRNA-seq) enables case–control transcriptional profiling across "
                "human cohorts [@Stuart2019Rev, Lahnemann2020, Heumos2023, Rood2022], yet almost every cohort study confronts "
                "a foundational attribution ambiguity: when a gene shifts in whole-tissue abundance between cases and controls, "
                "does that signal reflect intrinsic within-cell-state transcriptional regulation, a compositional artifact "
                "driven by shifting cell-type proportions, or an unidentifiable contribution from states lacking donor "
                "support in one experimental arm [@muscat2020, Squair2021, Zimmerman2021, Murphy2022]? Donor-level pseudobulk "
                "differential expression (DE) and moment-based frameworks—including DESeq2, edgeR, limma-voom, muscat, "
                "dreamlet, and Memento—suppress cell-level pseudoreplication [@muscat2020, DESeq2_2014, edgeR2010, voom2014, "
                "limma2015, dreamlet2026, Memento2024, Lun2017], but an unstratified whole-cohort pseudobulk (Whole-cohort PB) "
                "contrast conflates composition and regulation [@Squair2021, Soneson2018]. Conversely, compositional "
                "differential abundance and perturbation tools (scCODA, Milo, CNA, DAseq, MELD, sccomp, DCATS, and scDist) "
                "test cell-state proportion or global perturbation shifts [@scCODA2021, Milo2022, CNA2022, DAseq2021, "
                "MELD2021, sccomp2023, DCATS2023, scDist2024], while cluster-free neighborhood and latent DE frameworks "
                "(miloDE, LEMUR, and MrVI) model local expression continuously [@miloDE2024, LEMUR2025, MrVI2025]; yet none "
                "yields an algebraically conserved donor-level accounting identity partitioning each gene's total tissue "
                "contrast across named biological states under clinical covariates."
            ),
            (
                None,
                "In routine reference-anchored workflows, investigators transfer labels from a healthy atlas—via Seurat, "
                "Harmony, Scanpy ingest, SingleR, CellTypist, Symphony, Azimuth/Seurat v5, scArches, scANVI, scPoli, "
                "CellHint, scTab, consensus ensemble annotators such as PopV, or open-set out-of-distribution (OOD) neural "
                "classifiers such as CellMemory and scAdam (scParadise) [@Seurat3_2019, Harmony2019, Hao2021, Scanpy2018, "
                "SingleR2019, CellTypist2022, Symphony2021, Seurat5_2024, scArches2022, scANVI2021, scPoli2023, CellHint2023, "
                "scTab2024, PopV2024, CellMemory2025, scAdam2026]—alongside single-cell foundation models such as Geneformer, "
                "scGPT, and SCimilarity [@Geneformer2023, scGPT2024, SCimilarity2025], for which recent independent benchmarks "
                "demonstrate that lightweight linear baselines remain competitive or superior under zero-shot transfer "
                "[@Boiarsky2024, Kedzierska2025]. Clinical tissues routinely break the closed-world assumption [@Abdelaal2019, "
                "Michielsen2023, Lotfollahi2024]: diseased cohorts harbor infiltrating granulocytes, platelets, erythrocytes, "
                "malignant clones, or pathology-emergent niches absent from healthy atlases [@Wilk2020, Arunachalam2020, "
                "Ledergor2018, Gan2021, SchulteSchrepping2020]. Forced closed-world mapping absorbs such cells into the "
                "nearest modeled state, injecting lineage-marker contamination that masquerades as within-state DE, whereas "
                "unknown-cell classifiers like PopV, CellMemory, and scAdam stop at cell-level annotation without resolving "
                "donor-level attribution under asymmetric support. Three structural barriers have hindered open-set "
                "attribution: (i) classical two-way Kitagawa–Oaxaca–Blinder decompositions [@Kitagawa1955, Oaxaca1973, "
                "Blinder1973] leak unidentifiable single-arm contrasts into within-state or shift terms; (ii) pooling rejected "
                "cells into one monolithic 'Unknown' bin recreates compositional confounding inside that bin; and (iii) "
                "cross-platform shifts (10x 3' to Seq-Well, MARS-seq, 10x 5', or multi-batch clinical blood) distort Euclidean "
                "distances in reference PCA space and saturate distance-based OOD gates [@Mereu2020, Luecken2022, Tran2020]. "
                "Simultaneously, age, sex, batch, or paired repeated-measures confounding breaks conservation under post hoc "
                "adjustment [@Gan2021, Liu2021, Cherif2022, Stephenson2021], while evaluating attribution solely on RNA-derived "
                "labels risks double-dipping circularity [@Neufeld2024, PseudotimeDE2021]."
            ),
            (
                None,
                "We present OpenKit (package openkit-sc v2.3.0), a defensive open-set three-way linear counts-per-10,000 "
                "(CP10K) accounting and conservation-gated two-stage differential expression framework engineered "
                "specifically for incomplete, cross-platform, and asymmetrically supported multi-donor clinical cohorts—"
                "preventing catastrophic false attribution and unidentifiable leakage while coupling directly to stratified "
                "count-based per-cell-type DE pipelines. OpenKit unites full-library CP10K normalization, explicit isolation "
                "of single-arm states (S_insuff) with proportion-adaptive support (min_group_prop), a five-head calibrated "
                "transfer ensemble with dataset-standardized spherical cosine OOD gating [@Hendrycks2017, Sun2022], "
                "group-blind donor-harmonized OOD subclustering (zero cells deleted), an exact covariate-adjusted three-way "
                "conservation identity (Propositions 1–2) paired with Smyth empirical Bayes (EB) moderated-t [@Smyth2004] "
                "and Berger two-sided 1× intersection-union dominance testing (IUT) [@Berger1982], and a Stage-1 gene-level "
                "conservation gate (OpenKit-Gated Two-Stage) that filters boundary-misclassification trap markers before "
                "combining stratified count-based edgeR or PyDESeq2 tests via the correlation-valid Cauchy ACAT omnibus "
                "[@ACAT2020]. Because exact conservation is an internal estimator property rather than proof of biological "
                "accuracy, we evaluate OpenKit both on a non-circular Gamma–Poisson negative-binomial (NB) count benchmark "
                "against official PyDESeq2, edgeR QL, limma, BiocPy SingleR, and CellTypist under exact ACAT aggregation "
                "(Fig. 7A–B; Table S59) and head-to-head against 15 harmonized CPU and GPU comparators under a unified "
                "single-thread BLAS (1/1/1/1) CPU protocol—where all 14 state-anchored comparators share OpenKit's "
                "Proposition 2 backend to isolate transfer/OOD fidelity while Whole-cohort PB provides an unstratified "
                "bulk-level upper bound—plus scAdam [@scAdam2026], unified 3,000-gene E-MTAB-10026 gated ISG and ultra-pure "
                "platelet-free TPM4 audits (Fig. 7C; Tables S60–S61), natural zero-deletion 66-donor multiple myeloma "
                "clinical S_insuff discovery (Fig. 7D; Table S62), unsupervised de novo Harmony + Leiden clustering paired "
                "with StratLog2EB or Proposition 2, donor-weighted least squares (WLS), and matched abstaining two-way "
                "baselines across 1,279,832 quality-controlled (QC) cells from 340 unique human donors spanning 17 public "
                "datasets (including four orthogonal CITE-seq [@Stoeckius2017] surface-protein cohorts) organized into nine "
                "human benchmark systems / ten assay cohorts (deduplicating volunteers P1–P8 shared across GSE164378 3' and "
                "5'; Table 1; Additional file 1: Supplementary Notes S1–S7, Figs. S1–S6; Additional file 2: Supplementary "
                "Tables S1–S62)."
            ),
        ],
    ),
    (
        "Results",
        [
            (
                "Open-set three-way architecture, S_insuff isolation, and same-model ablations",
                "OpenKit executes a four-stage CPU pipeline taking a donor-annotated reference atlas (K_ref states, zero "
                "disease labels) and a multi-donor query cohort with arbitrary donor design matrix X = [1, cond, Z] "
                "(Fig. 1A; complete implementation specifications in Methods and Table 5). Stage 1 applies full-library CP10K "
                "normalization from total transcriptome UMI counts prior to selecting 1,200 shared highly variable genes "
                "(HVGs). Stage 2 scores query cells with a five-head donor-cross-validated calibrated ensemble (G1–G5) "
                "designed so dataset-standardized cosine and linear/nonlinear spherical-PCA heads (G1–G4) preserve "
                "cross-platform angular geometry while an agreement-weighted reference-PCA head (G5) retains same-platform "
                "amplitude fidelity. Spherical cosine distance d_cos is evaluated against a pooled out-of-donor 98th-"
                "percentile threshold q_ref, optionally recentered on high-confidence query anchors (τ_query; default "
                "enable_anchor_recenter = True as a safeguard against severe cross-platform distance flooding, toggleable "
                "to False), with all-query union OOD flagging d_cos > τ_query or max p_ens < 0.55. Stage 3 runs group-blind "
                "donor-Harmony subclustering on OOD cells (N_ood ≥ 100, capped at k_ood ≤ 4 to avoid over-fragmenting "
                "donor-level support across small cohorts; zero cells deleted; toggleable via enable_ood = False for "
                "high-coverage references) and partitions all K_open states into bilaterally supported S_shared (both arms "
                "meeting cell-weight, donor-count, and optional min_group_prop thresholds) versus insufficiently supported "
                "S_insuff. Stage 4 applies Propositions 1–2 via a shared linear projection to guarantee exact donor- and "
                "coefficient-level conservation, β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) "
                "(error ≤ 1.24 × 10⁻¹⁴; Fig. S1B), paired with Smyth EB moderated-t [@Smyth2004] and Berger 1× IUT "
                "dominance testing [@Berger1982]."
            ),
            (
                None,
                "Figure 1B illustrates why isolating S_insuff is structurally essential when a pathology-emergent state "
                "S3* appears solely in cases: because no control mean exists for S3*, classical two-way decompositions "
                "leak an S3*-exclusive marker (+2.0) into anchor-dependent shift and within-state terms, whereas OpenKit "
                "isolates it inside β̂_unident (S_insuff) and abstains cleanly (for genes shared across S_shared, simplex "
                "closure induces proportion dilution in β̂_shift, quantified below). On human bone marrow mononuclear cell "
                "(BMMC) CITE-seq (GSE194122; 90,261 cells, 9 donors, orthogonal 134-ADT ground truth) [@LueckenBMMC2021], "
                "replacing two-way with matched three-way decomposition on CaseOnly_EmergentState (4 omitted-reference "
                "combinations) under unified single-thread official baselines reduced unidentifiable false calls at 20% "
                "coverage exclusively in the two open-set architectures—cutting OpenKit 2.29-fold from 16.1% to 7.0% "
                "(13.6% → 6.8% in the four-method audit; Tables S1, S55) and Simple 1-Bin from 17.7% to 12.4%—whereas all "
                "five closed-set mappers (Harmony 16.8% → 16.8%, Scanpy 15.5% → 15.6%, Hard LogReg 17.0% → 17.0%, official "
                "BiocPy SingleR 17.1% → 17.1%, and official CellTypist 17.5% → 18.4%) failed to curb emergent leakage "
                "because control-arm misclassification prevented S_insuff triggering (Fig. 1C)."
            ),
            (
                None,
                "To dissect each architectural stage cleanly (component waterfall in Table S2) without cross-model "
                "confounding, we ran a single-thread 2×2 factorial ablation (enable_anchor_recenter ∈ {False, True} × OOD "
                "routing ∈ {1-Bin, MultiCluster}, plus closed mode [no OOD]) inside one fitted OpenKitTransferModel across "
                "all 30 BMMC combinations (Fig. 1D; Table S43) and five seeds on cross-platform Wilk Seq-Well and GSE155673 "
                "(Fig. 1E; Table S44). On BMMC 16-omission (Fig. 1D), closed mode suffered 15.1% mean FAR@10% (30.1% Fold "
                "A / 0.2% Fold B) and pooling rejected cells into 1-Bin Unknown worsened error to 24.6% (44.2% / 5.0%, "
                "AURC = 0.5028) by conflating omitted Myeloid and B lineages; donor-harmonized multi-cluster OOD slashed "
                "error to 0.31% (0.46% / 0.17%, AURC = 0.3164, identically reproduced in Table S4 and Table 3 under pinned "
                "single-thread BLAS 1/1/1/1). "
                "Five-seed Wilk Seq-Well trajectories (Fig. 1E; Table S44) clarify both the strength and trade-off of "
                "anchor recentering: toggling Anchor Off → On cut distance-gate triggering 13.0-fold across 5/5 seeds "
                "(23.1% → 1.8%), halved union OOD (27.3% → 12.2%), and improved 1-Bin FAR@10% (7.5% → 4.9%); in the "
                "multi-cluster branch, however, Anchor On modestly increased Seq-Well FAR@10% from 1.3% to 2.9% (just "
                "above closed mode 2.5%), while slightly improving or tying GSE155673 (14.1% → 12.9% Natural; 12.9% vs "
                "12.8% Multi-Omit). We therefore retain enable_anchor_recenter = True as a conservative default against "
                "catastrophic cross-platform distance flooding while exposing it as a user toggle."
            ),
            (
                None,
                "Across 20 global-null permutations at BOTH min_group_prop = 0.0 and 0.005 (360,000 tests spanning BMMC "
                "4-vs-4, 96-donor E-MTAB-10026 site-stratified 12-state, and E-MTAB-10026 OpenKit RNA-transferred states; "
                "Fig. S1C; Table S3), marginal p_within < 0.05 tracked the nominal 5% level cleanly (BMMC 4.37% ± 0.53% "
                "[0.0] and 4.36% ± 0.54% [0.005]; E-MTAB 12-state 5.12% ± 0.89% and 5.13% ± 0.89%; E-MTAB OpenKit RNA "
                "5.22% ± 1.03% and 5.20% ± 1.02% SEM [exact 5.205%]), Berger 1× IUT remained conservative (1.18%–1.99%), "
                "and nominal BH FDR ≤ 0.05 AND ≤ 0.10 yielded exactly 0.00% false discoveries across all 120 permutation "
                "runs—even when min_group_prop = 0.005 actively triggered S_insuff in 20/20 E-MTAB permutations (mean "
                "1.00–1.30 states; confirming zero post-selection inflation under label permutation). To probe calibration "
                "under active composition and single-arm shifts, we ran a 20-replicate known-injection semi-synthetic "
                "stress test on real 96-donor E-MTAB-10026 proportions and covariates (~COVID + Site + Sex + Age_z; 80% "
                "non-injected δ_within ≡ 0 genes, 20% 1.45× injected genes; Methods; Table S56). Under case-only "
                "Plasmablast, OpenKit held empirical non-injected false discovery proportion (FDP) at 0.37% among nominal "
                "BH FDR ≤ 0.05 calls (83.7% injected detection) versus 6.46% for Whole-cohort PB; under major case-only "
                "CD14_Mono, both OpenKit and abstaining 2W_Shared2IUT called 0.0 non-injected genes across all 20 "
                "replicates (0.00% FDP vs 34.12% for Whole-cohort PB), trading whole-tissue injected detection (32.1% vs "
                "47.7%) for strict zero-leakage control. Throughout all real-cohort benchmarks below, nominal BH "
                "thresholds are explicitly distinguished from empirical FAR against reference labels."
            ),
            (
                "Defensive omission protection versus matched-reference trade-off in human bone marrow",
                "On BMMC GSE194122, ground-truth states were derived strictly from 134 surface antibodies (CLR), while "
                "all 16 methods received only RNA across unseen cross-site donors (Fold A: Donors 6–9; Fold B: Donors "
                "2–5) [@LueckenBMMC2021]. Under simultaneous Myeloid and B omission on Fold A (n = 4,515 cells; Fig. 2A–B), "
                "OpenKit routed 78.5% of omitted B* cells to OOD_3 and 66.7% of omitted Myeloid* cells to OOD_1/OOD_4 "
                "(with 28.0% spillover into adjacent HSPC), while maintaining 85.0%–92.7% diagonal fidelity on modeled "
                "Erythroid, HSPC, and NK cells. Reflecting shared naive-T transcriptional convergence (CCR7⁺/TCF7⁺) plus "
                "sparse CD4 mRNA capture, 42.2%–43.2% of modeled CD4 and CD8 T cells co-routed into OOD_2—a split that "
                "preserved tissue-level within-state attribution at the cost of diluting named CD4/CD8 T-cell counts."
            ),
            (
                None,
                "Aligning omitted-reference (Fig. 2C–D; 16 combinations) directly above matched 7-lineage reference "
                "(Fig. 2E; 10 combinations, zero omitted lineages) on the identical FAR@10% scale highlights OpenKit's "
                "bone marrow robustness under unified single-thread official baselines (Tables S4–S5). Across BMMC "
                "omission, error was sharply asymmetric between cross-site folds because site-specific batch shifts drove "
                "closed-set misrouting primarily in Fold A (Donors 6–9; Fold B error remained ≤ 1.5% across reference "
                "mappers). OpenKit achieved #1 overall across all 16 methods at 0.31% two-fold mean FAR@10% (Fold A "
                "0.46%, Fold A AURC = 0.3468; Fold B 0.17%, mean AURC = 0.3164)—even edging reference-free Soft-kMeans-"
                "Nbhd (0.33% mean; 0.67% Fold A)—and cutting error 5.0-fold vs official BiocPy SingleR 0.5.0 (1.56% mean; "
                "3.00% Fold A, 6.5-fold lower), 7.1-fold vs Harmony (2.21% mean; 4.25% Fold A), 9.3-fold vs GPU scANVI "
                "OpenOOD (2.90%), 11.6-fold vs GPU scPoli OpenOOD (3.63%), 31-fold vs Scanpy (9.83%), 43-fold vs Hard "
                "LogReg (13.35%), 46-fold vs GPU scANVI Closed (14.46%), 55-fold vs official CellTypist 1.7.1 "
                "(majority_voting=True: 17.23% mean; 32.92% Fold A, 71.6-fold lower), 79-fold vs Simple 1-Bin (24.60%), "
                "and >200-fold vs Whole-cohort PB (68.62%). Moreover, on the matched 7-lineage same-platform reference "
                "(Fig. 2E; zero omitted lineages), OpenKit also ranked #1 of all 16 methods at 5.07% mean FAR@10% (Fold A "
                "5.13% / Fold B 5.00%, mean AURC = 0.3451), outperforming GPU scANVI OpenOOD (5.43%), Simple 1-Bin "
                "(5.43%), GPU scPoli OpenOOD (7.47%), Soft-kMeans-Nbhd (7.53%), Harmony (8.20%), official SingleR 0.5.0 "
                "(11.00%, 2.17-fold higher), official CellTypist 1.7.1 (11.50%, 2.27-fold higher), and Scanpy (12.03%). "
                "On BMMC Emergent4 (Table S4), OpenKit similarly ranked #1 among all 14 reference-anchored methods "
                "(48.92% FAR@10%, AURC = 0.6746 vs Simple 1-Bin 58.16%, Harmony 64.50%, official CellTypist 64.59%, and "
                "official SingleR 68.33%), trailing only reference-free Soft-kMeans-Nbhd (36.34%)."
            ),
            (
                "Spherical OOD gating curbs cross-platform distance saturation across five assay transitions",
                "Transferring the 10x 3' PBMC reference (Hao et al., 8 states) [@Hao2021] onto the Wilk et al. Seq-Well "
                "microwell COVID-19 cohort (GSE150728; 44,721 cells, 13 donors) [@Wilk2020] cleanly separates distance-gate "
                "saturation from confidence-based OOD detection (Fig. 3A). Whereas the uncalibrated reference-PCA ablation "
                "(RefPCA-Uncal) flooded 73.5% of cells via its Euclidean distance gate (76.1% union OOD), OpenKit's "
                "anchor-recentered spherical cosine gate reduced distance-gate triggering 44-fold to 1.65% (12.1% union "
                "OOD; 13-fold from same-model anchor recentering in Fig. 1E). Across all five tested assay transitions "
                "(Fig. 3B; Table S6), distance-gate triggering dropped sharply—Seq-Well (73.5% → 1.65%), multi-batch RA "
                "blood (52.0% → 1.49%), 10x 5' Liu COVID (39.3% → 0.21%), plate MARS-seq (20.5% → 0.00%), and 5' "
                "vaccination (3.3% → 0.61%). Union OOD fell accordingly in Seq-Well, RA, and Liu 5', while in sparse "
                "plate MARS-seq myeloma confidence gating routed malignant plasma cells into OOD subclusters (71.6% union "
                "OOD) and improved AURC (0.0523 → 0.0390). On Wilk Seq-Well, all four unmodeled lineages—RBC* (62.4%), "
                "Platelets* (38.3%), Granulocytes* (35.7%), and γδ T* (21.2%)—ranked top-4 in OpenKit OOD enrichment "
                "(Fig. 3C; Table S7), though absolute OOD recall spanned 21.2%–62.4% and modeled cytotoxic CD8 T cells "
                "exhibited 19.7% union OOD reflecting shared cytotoxic lymphocyte programs across CD8 T, NK, and γδ T."
            ),
            (
                None,
                "Paired leave-one-donor-out jackknives at 10% and 20% coverage (Fig. 3D; full bounds in Table 2; Tables "
                "S8–S13) show directional cross-platform point-estimate gains with wide small-sample LOO 95% CIs spanning "
                "zero. On Wilk Seq-Well (n = 13), resolution strongly separates open-set from closed-world behavior: under "
                "AuthorCoarse13 (Table 3), OpenKit achieved 3.33% FAR@10% (AURC = 0.3776), outperforming Soft-kMeans-Nbhd "
                "(4.00%), Simple 1-Bin (4.33%), GPU scPoli OpenOOD (5.33%), Harmony (9.33%, 12/13 LOO wins), Scanpy "
                "(11.00%, 12/13), and Whole-cohort PB (52.00%, 13/13), while official CellTypist (0.33%; Δ = +3.00 pp "
                "[−9.06, +15.06]), official SingleR (0.67%; Δ = +2.66 pp [−4.95, +10.27]), and GPU scPoli Closed (1.00%) "
                "led coarse point estimates where lumping masks developing neutrophils. Critically, under fine 20-state "
                "author annotations resolving developing neutrophils and plasmablasts (AuthorFine20; Fig. S4B; Table S8), "
                "OpenKit ranked #1 of all 13 methods by a landslide at 2.00% FAR@10% (9.17% FAR@20%, AURC = 0.3180)—"
                "beating GPU scANVI OpenOOD (2.33%), Hard LogReg (8.67%), official SingleR (10.00%, 5.0-fold worse), "
                "Soft-kMeans-Nbhd (18.00%, 9.0-fold worse), official CellTypist (19.67%, 9.8-fold worse), Harmony (32.67%), "
                "and Whole-cohort PB (71.67%). On same-platform 10x 3' GSE155673 (n = 12) [@Arunachalam2020], OpenKit "
                "(14.00% FAR@10%, AURC = 0.3733) beat Soft-kMeans-Nbhd (17.00%), official SingleR (25.00%, 12/12 LOO wins), "
                "official CellTypist (29.33%, 12/12 LOO wins), Scanpy (30.00%), Harmony (30.33%, 9/12), GPU scPoli OpenOOD "
                "(31.33%), and Whole-cohort PB (49.33%), whereas GPU scANVI OpenOOD (8.33%), 1-bin baselines (8.33%–11.33%), "
                "and RefPCA-Uncal (9.67%, AURC = 0.3677) led point estimates on this same-platform cohort."
            ),
            (
                "Pre-locked retrospective validation across three clinical cohorts (148 donors)",
                "Across three untouched retrospective clinical cohorts (288,587 cells, 148 donors; Fig. 4A, C–D; Table 2; "
                "Tables S14–S23, S37–S39), OpenKit maintained consistent cross-platform protection. On plate MARS-seq "
                "multiple myeloma (66 donors, mapped from the 7-lineage 10x 3' BMMC reference, which lacks a dedicated "
                "SDC1⁺/XBP1⁺ plasma-cell state) [@Ledergor2018], this heavily within-state-dominated contrast (77% true "
                "positives) yielded 0.00% empirical FAR at nominal BH FDR ≤ 0.05 across all calling CPU methods (OpenKit "
                "620 calls; 842 under B-lineage omission vs 1,494 for PB and 1,229 for official CellTypist; Table S14). "
                "OpenKit (AURC = 0.0390; 0.0393 under B-lineage omission, #10/13 in Fig. S4A) outperformed Harmony "
                "(0.0412, 13/22 JK wins), official SingleR (0.0419, 15/22 JK wins), RefPCA-Uncal (0.0523), GPU scANVI "
                "OpenOOD (0.0549, 1 call), and GPU scPoli OpenOOD (0.0873), whereas official CellTypist (0.0363, Δ = "
                "+0.0027 [−0.0439, +0.0493]), closed, 1-bin, Soft-kMeans-Nbhd (0.0384), and whole-cohort PB (0.0327) "
                "recorded marginally lower AURC on this overwhelmingly within-state contrast."
            ),
            (
                None,
                "On 10x 5' Liu COVID-19 blood (46 donors, ~COVID + age + sex) [@Liu2021], OpenKit achieved the lowest "
                "nominal BH FDR ≤ 0.05 empirical FAR of all 15 calling methods (10.69% vs GPU scPoli OpenOOD 10.88%, GPU "
                "scANVI OpenOOD 10.99%, GPU scPoli 1-Bin 11.12%, official CellTypist 11.32%, Simple 1-Bin 11.83%, "
                "Soft-kMeans-Nbhd 11.91%, Harmony 13.58%, official SingleR 15.36%, and Whole-cohort PB 24.77%—a 2.32-fold "
                "reduction vs PB; Fig. 4C–D), preventing 72.6% (238/328) of PB false calls—including excluding 8/8 "
                "composition-dominant genes (|β_shift| > 1.5|β_within| in author-state truth: NRGN, TPM4, LST1, CUX1, "
                "LYN, UNC119, MPP1, FAM110A; Table S20)—while confirming 752 within-state DE genes (842 total calls, "
                "61.5% recall vs 81.4% PB; unmodeled granulocytes [36.2%] and platelets [36.0%] ranked top-2 in OOD "
                "enrichment). On multi-batch RA autoimmune blood (36 donors, ~RA + sex + age [CELLxGENE "
                "development_stage] + batch) [@Binvignat2024], OpenKit ranked #1 of all 16 methods in AURC under both "
                "natural (0.5644) and Mono+B omission (0.5665) regimes. Re-running OpenKit, Harmony, and official "
                "CellTypist 1.7.1 from scratch inside every delete-group block (Fig. 4A; Fig. S3A; Table 2) showed "
                "consistent block wins against Harmony across all three cohorts (13/22 MARS-seq, 18/23 Liu, 17/18 RA) and "
                "against official SingleR (15/22 MARS-seq, 17/18 RA) and CellTypist (17/18 RA), while official CellTypist "
                "and SingleR edged full-curve AURC on within-state-dominated MARS-seq (+0.0027) and Liu (+0.0103 / "
                "+0.0053) with all single-cohort 95% CIs spanning zero."
            ),
            (
                "Orthogonal surface-protein audits and blinded 96-donor 192-ADT operating boundary",
                "Beyond BMMC 134-ADT, we evaluated two additional zero-RNA surface-protein benchmarks (Fig. 4A–B, Fig. "
                "S5; Table 2; Tables S26–S27, S46–S50). On GSE155673 Pure 39-ADT MarkerExcluded genes under multi-lineage "
                "omission (Omit Mono+B+Plasmablast; Fig. 4B), OpenKit achieved 18.7% FAR@10% (#2/8 featured mappers in Fig. "
                "4B), outperforming Scanpy (19.7%), GPU scPoli OpenOOD (21.8%), official CellTypist (22.2%), official "
                "SingleR (22.9%), Harmony (23.9%), Whole-cohort PB (28.2%), and Soft-kMeans-Nbhd (31.3%), behind Simple "
                "1-Bin (8.8%), same-platform GPU scANVI OpenOOD (13.0%), and Hard LogReg (18.3%; Table S26). Conversely, "
                "under coarse 8-gate natural truth lacking CD41/CD235a antibodies, every open-set or neighborhood method "
                "showed elevated apparent FAR (22.2%–44.7%) relative to closed 8-state mappers (7.8%–13.0%) due to "
                "state-granularity mismatch."
            ),
            (
                None,
                "Second, we executed a timestamp-locked blinded external validation on Stephenson et al. E-MTAB-10026 "
                "(Cambridge + Newcastle, 96 ADT+ baseline donors, 214,362 PBMCs, ~COVID + Site + Sex + Age_z; 92.7% of "
                "cells covered by Hao 8-state and 0 S_insuff states at 12-state resolution; candidate GSE228597 "
                "[@Blum2024] was excluded prior to modeling for 100% case–batch collinearity) [@Stephenson2021]. Both "
                "pre-specified zero-RNA 192-ADT reference truths—CanonicalGate (deterministic antibody rule, zero author "
                "labels) and CrossSite (cross-site 192-ADT classifier trained on author clusters; 68.55% cell concordance; "
                "protocol details in Supplementary Note S5)—are reported side-by-side (Fig. S5; Table 2; Tables S46–S50). "
                "OpenKit finished end-to-end in 32.6 s on single-thread CPU (22.5 s in built-in closed mode) versus RTX "
                "5090 GPU scAdam (52.3 s [@scAdam2026]), scANVI (142.4 s), and scPoli (1,715.4 s; Fig. S5D). Pure 192-ADT "
                "OOD enrichment placed unmodeled Platelet_CD41* (42.4%), MAIT_Va72* (23.8%), and HSPC_CD34* (23.2%) top-3 "
                "(RBC_CD235ab* 13.4%, so 57.6%–86.6% of unmodeled cells still escaped OOD; modeled lineages 1.1%–5.7% "
                "except cytotoxic CD8_T at 13.7%; Fig. S5A). In the biological decision audit (Tables S49–S50), all "
                "three-way methods made 0/92 false calls on pure-composition genes (vs 26/92 for Whole-cohort PB); on the "
                "platelet-enriched cytoskeletal gene TPM4 (platelet expansion 1.92×, covariate-adjusted p = 0.134; mixed "
                "ground truth GT_β_within = 0.21 vs GT_β_shift = 0.19), all open-set methods abstained whereas Harmony "
                "and PB called Within; and among seven protein-verified monocyte interferon-stimulated genes (Table S50), "
                "OpenKit recovered 2/7 at whole-tissue IUT (IFI44L, EPSTI1; missed by scPoli) while missing 5/7 (ISG15, "
                "MX1, IFIT3, OAS1, IFI6; vs scAdam 3/7, PB 6/7). Crucially, evaluating ALL E-MTAB-10026 analyses strictly "
                "on the single canonical V24 3,000-gene universe (547 CanonicalGate TP, 482 CrossSite TP, all 7/7 monocyte "
                "ISGs; Fig. 7C; Tables S60–S61) demonstrates why coupling OpenKit's Stage-1 conservation gate to Stage-2 "
                "stratified count DE resolves both sensitivity and leakage: OpenKit-Gated Two-Stage edgeR (combining "
                "S_shared per-state edgeR QL via Liu–Xie Cauchy ACAT [@ACAT2020] under Stage-1 gate R_within ≥ 0.50 & "
                "unident_frac ≤ 0.25 with full-universe BH-FDR) recovered 100% (7/7) of monocyte ISGs (IFI44L, EPSTI1, "
                "ISG15, MX1, IFIT3, OAS1, IFI6; Stage-1 R_within = 0.864–0.958; gated FDR = 3.13 × 10⁻⁷ to 8.60 × 10⁻⁶; "
                "per-state CD14_Mono edgeR log2FC = +1.18 to +2.47, FDR = 7.14 × 10⁻⁷ to 6.45 × 10⁻⁵) and 100% (3/3) of "
                "canonical S100 alarmins (S100A8/A9/A12; R_within = 0.588–0.615; gated FDR = 3.63 × 10⁻¹⁰ to 8.19 × 10⁻⁷), "
                "while blocking 100% (6/6) of pure-composition T-cell and monocyte lineage traps (CD3E, CD3D, IL7R, CD3G, "
                "LTB, LYZ; R_within = 0.102–0.307, gated FDR = 1.00 — of which ungated ACAT falsely called 4/6: CD3D, "
                "CD3G, LTB, and LYZ at FDR 9.78 × 10⁻⁵ to 0.048) and holding back mixed whole-tissue markers (TPM4 "
                "R_within = 0.411, VCAN 0.470, CD14 0.496; gated FDR = 1.00 vs ungated FDR ≤ 1.90 × 10⁻⁵). Auditing BOTH "
                "unmodeled-MAIT markers transparently (Fig. 7C; Table S61) delineates the exact gating boundary: NCR3 (no "
                "intrinsic shift in V24 pure-protein truth: WithinState_log2FC = −0.09, p = 0.28, GT_β_within = +0.01; "
                "R_within = 0.345) was blocked to FDR = 1.00 (vs ungated ACAT false call FDR = 7.75 × 10⁻³), whereas "
                "KLRB1 (CD161)—which combines unmodeled MAIT contraction with genuine within-state downregulation across "
                "lymphocytes (WithinState_log2FC = −0.57, p = 0.0031, |GT_β_within| = 0.20 > |GT_β_shift| = 0.16; "
                "Table S50)—passed the Stage-1 gate (R_within = 0.724) and remained called at gated FDR = 1.04 × 10⁻⁴ "
                "(showing that markers enriched in an unmodeled compartment remain callable whenever shared lymphocytes "
                "simultaneously undergo genuine within-state regulation). "
                "To test directly whether monocyte TPM4 upregulation reflected platelet–monocyte doublets, we audited "
                "192-ADT CanonicalGate CD14_Mono across three multimodal platelet-depletion tiers (Fig. 7C inset; Table "
                "S61): across all 36,846 CD14_Mono cells (96 donors; edgeR log2FC = +0.77, FDR = 5.37 × 10⁻⁵), after "
                "excluding surface CD41/CD62P-high and PPBP⁺/PF4⁺ cells (AB_ITGA2B < 0.45 & AB_SELP < 0.45 & PPBP = 0 & "
                "PF4 = 0; 30,264 cells, 74 donors; log2FC = +0.86, FDR = 3.76 × 10⁻⁶), and under ultra-strict depletion "
                "(AB_ITGA2B < 0 & AB_SELP < 0 & PPBP = 0 & PF4 = 0; 16,792 ultra-pure monocytes, 49 donors; log2FC = "
                "+1.05, p = 5.58 × 10⁻¹¹, FDR = 3.35 × 10⁻⁸), confirming genuine platelet-independent monocyte TPM4 "
                "upregulation co-occurring with 1.92× platelet expansion (explaining both Stage-1 whole-tissue abstention "
                "and Stage-2 per-state detection). In the matched single-thread CPU pass on the identical canonical 3,000-"
                "gene universe (Table S60; Fig. S5B; minor 0.3–0.7 pp differences relative to Tables S46 and S57 reflect fresh single-thread reference subsampling/refitting on the unified 3,000-gene panel), official BiocPy SingleR 0.5.0 outperformed OpenKit open mode "
                "across all 4/4 Truth × min_group_prop settings on FAR@10% and AURC (CanonicalGate: 36.0% / 0.6305 vs "
                "39.7% / 0.6446 at 0.0, and 23.7% / 0.6047 vs 25.7% / 0.6178 at 0.005; CrossSite: 40.3% / 0.6577 vs "
                "42.7% / 0.6611 at 0.0, and 31.3% / 0.6429 vs 32.7% / 0.6442 at 0.005), directly reinforcing the >92%-"
                "coverage open-set over-splitting boundary; conversely, built-in OpenKit closed mode beat BOTH official "
                "SingleR 0.5.0 and official CellTypist 1.7.1 (209.4 s CPU vs 65.9 s matched / 32.6 s standalone OpenKit) "
                "on CanonicalGate at default 0.0 (35.7% / 0.6255 / 46.9% FDR FAR vs SingleR 36.0% / 0.6305 / 47.8% and "
                "CellTypist 40.7% / 0.6451 / 49.5%), OpenKit open mode beat official CellTypist across every metric on "
                "both truths, and at 0.005 OpenKit closed led CanonicalGate AURC (0.6027, #1/8) while OpenKit open "
                "achieved the lowest nominal FDR ≤ 0.05 empirical FAR across all eight rows on BOTH truths (30.1% "
                "CanGate / 36.4% CrossSite vs SingleR 30.5% / 39.2% and CellTypist 32.8% / 38.1%)."
            ),
            (
                None,
                "Crucially, at default min_group_prop = 0.0 on this >92%-covered natural cohort, OpenKit's open-set "
                "multi-cluster mode ranked #9/10 among the pre-locked comparators at forced top-10% coverage under both "
                "CanonicalGate (40.0% FAR@10%, 48.4% nominal BH FDR ≤ 0.05 empirical FAR) and CrossSite (43.0% / 51.5%), "
                "triggering our pre-locked V24 protocol diagnostic boundary (neither superiority nor ±2.0 pp equivalence "
                "over strong closed/1-bin comparators)—trailing Whole-cohort PB (28.7% / 40.0%; CanonicalGate ΔFAR@10% = "
                "+11.33 pp, 0/21 AURC wins because global ISGs dominate severe COVID top-10% ranking without IUT variance "
                "penalties, despite PB firing 26/92 pure-composition false calls at FDR ≤ 0.05), scAdam 1-Bin (32.7% / "
                "37.7%; CanonicalGate ΔAURC = +0.0423 [+0.0045, +0.0801] under fixed-upstream GPU resampling), scAdam "
                "OpenOOD (38.0% / 41.0%; ΔAURC = +0.0080 [+0.0009, +0.0151]), Harmony (34.7% / 39.3%), and scANVI OpenOOD "
                "(38.7% / 42.0%; Fig. S5B–C; Table 2; Tables S46–S47). Rather than obscuring this diagnostic boundary, we "
                "treated it as the direct catalyst for three architectural advances: (i) exposing built-in closed "
                "(enable_ood = False: 35.0% / 39.3%, 22.5 s CPU, beating both official SingleR and CellTypist in matched "
                "CPU evaluation) and 1-bin (34.3% / 38.7%) routing for >92%-covered references; (ii) proportion-adaptive "
                "large-cohort support (min_group_prop = 0.005, cutting open-set FAR@10% from 40.0% → 26.0% in post-hoc "
                "sensitivity); and (iii) the Stage-1 conservation gate (OpenKit-Gated Two-Stage, Fig. 7C), which "
                "recovers 7/7 monocyte ISGs and 3/3 S100 alarmins while blocking 6/6 pure-composition traps."
            ),
            *_v25_sinsuff_paragraphs_en(),
            (
                "OpenKit-Gated Two-Stage count DE resolves non-circular NB trap contamination and drives natural zero-deletion myeloma discovery",
                "Because the 16-method master comparisons share Proposition 2's linear CP10K backend to isolate upstream "
                "routing fidelity, we constructed an independent non-circular Gamma–Poisson negative-binomial (NB) raw-"
                "count benchmark (3 replicates × 1,500 genes × 32 donors per regime; ground truth defined strictly from "
                "generative NB fold changes with shared donor random effects, zero Proposition 2 truth labeling) pitting "
                "OpenKit_3Way and our new Stage-1 conservation-gated two-stage estimator (OpenKit-Gated Two-Stage, "
                "openkit-sc v2.3.0; Methods) directly against official PyDESeq2 0.7.0, official edgeR QL (inmoose 0.9.1), "
                "and official limma paired with official BiocPy SingleR 0.5.0 and CellTypist 1.7.1—using strictly the "
                "correlation-valid Liu–Xie Cauchy ACAT omnibus [@ACAT2020] across all stratified comparators (zero "
                "independence-assuming Stouffer meta-z, which would inflate correlated-donor complete-reference FDP; "
                "Fig. 7A–B; Table S59). Under complete-reference compositional shift (NB_CompShift_CompleteRef), "
                "unstratified whole-cohort PyDESeq2 and edgeR QL suffered 59.9% and 58.9% FDP (94.2%–96.1% trap-marker "
                "FPR), whereas official SingleR/CellTypist + ACAT Omnibus controlled FDP to 6.27%–9.31% (1.5%–4.6% trap "
                "FPR, 99.2%–99.6% recall). OpenKit_3Way held 0.00% FDP and 0.00% trap FPR at 76.3% recall, while "
                "OpenKit-Gated Two-Stage PyDESeq2 achieved the lowest FDP of all count-DE pipelines (4.06%; edgeR QL "
                "5.58%) with 0.00% trap FPR and 91.9% recall (+15.6 pp over linear OpenKit_3Way). Crucially, once two "
                "lineages were omitted from the reference (NB_OmittedLineages_2Missing), even correlation-valid official "
                "SingleR/CellTypist + PyDESeq2/edgeR/limma ACAT Omnibus collapsed to 45.1%–64.0% FDP and 52.2%–78.1% "
                "trap-marker FPR, and an honest ungated cell-exclusion ablation (OpenKit_Ungated_Sshared_edgeR, running "
                "edgeR ACAT on OpenKit's S_shared cells without the Stage-1 gene gate) STILL suffered 31.9% FDP and "
                "43.1% trap FPR because residual 2%–5% boundary misclassification leaked omitted-lineage markers into "
                "shared compartments. Applying OpenKit's Stage-1 conservation gate (R_within ≥ 0.50 & unident_frac ≤ "
                "0.25 with conservative full-universe BH-FDR) completely eliminated trap-marker leakage to 0.00% across "
                "all replicates, slashing FDP 5- to 7-fold to 9.50% (PyDESeq2) and 11.40% (edgeR QL) while boosting "
                "recall +18.0 pp over linear OpenKit_3Way (70.3% → 88.3% / 88.2%; Fig. 7A–B). Under a case-only emergent "
                "single-arm lineage (NB_SingleArm_Emergent_Sinsuff), official SingleR/CellTypist + ACAT Omnibus collapsed "
                "to 53.7%–63.5% FDP (98.5%–100.0% trap FPR) and ungated S_shared edgeR suffered 25.2% FDP (51.7% trap "
                "FPR), whereas OpenKit_3Way held 0.74% FDP (0.00% trap FPR, 87.0% recall) and OpenKit-Gated Two-Stage "
                "PyDESeq2 held 2.52% FDP (edgeR 10.75%) with 0.00% trap FPR and 80.9% recall. We further added a fifth "
                "strictly single-lineage DE stress regime with two omitted lineages (NB_SingleLineageDE_Omitted2: zero "
                "pan-lineage DE; 2×/0.5× fold changes restricted exclusively to CD4_T [150 genes] and minor B_Cell "
                "[150 genes]; Fig. 7A–B; Table S59). Here, linear whole-tissue OpenKit_3Way abstained completely (0.0% "
                "recall) because tissue dilution attenuated single-lineage shifts, Whole-cohort PyDESeq2/edgeR collapsed "
                "(77.8%–79.0% FDP, 95.1%–98.4% trap FPR), official SingleR/CellTypist + ACAT suffered 37.3%–61.6% FDP "
                "(42.7%–81.8% trap FPR), and ungated S_shared edgeR suffered 33.4% FDP (47.1% trap FPR); OpenKit-Gated "
                "Two-Stage PyDESeq2 (edgeR) rescued single-lineage recall from 0.0% → 41.8% (42.0%) while cutting trap-"
                "marker FPR 180- to 400-fold to 0.24% and more than halving FDP vs SingleR/CellTypist to 17.6% (17.9%), "
                "while illuminating a complementary trade-off: minor-lineage (~9% B_Cell) shifts attenuated below Stage-1 "
                "R_within ≥ 0.50 when major composition shifts dominated whole-tissue variance (ungated S_shared DE retains "
                "98.3% recall when users explicitly target cell-type-specific minor-lineage DE without composition-trap "
                "ambiguity). Under a strict pure global "
                "null (NB_PureNull_CompleteRef; 0 true DE genes), OpenKit_3Way made 0.00 calls/replicate and OpenKit-"
                "Gated Two-Stage PyDESeq2/edgeR made 0.33 and 0.67 calls per 1,500 genes—matching official SingleR "
                "PyDESeq2/edgeR (0.33) and ungated S_shared edgeR (0.67) with zero post-selection inflation (Table S59)."
            ),
            (
                None,
                "To test natural zero-deletion clinical S_insuff isolation and biological discovery—alongside an extreme "
                "monomorphic-lineage boundary—we applied the identical healthy Hao 8-state PBMC reference directly onto "
                "the untouched 66-donor human multiple myeloma bone marrow cohort (GSE117156; 54,753 cells: 55 MM vs 11 "
                "controls; zero artificial cell deletion — naturally containing single-arm Stroma [329 vs 0], Platelets "
                "[26 vs 0], sparse T cells [589 vs 8], cDC1 [290 vs 15], and RBC [242 vs 15] alongside 51,909 plasma "
                "cells [94.8% of marrow]; Fig. 7D; Table S62) [@Ledergor2018]. Evaluated against an independent author-"
                "pure plasma-cell edgeR QL ground truth (975 strong within-plasma DE genes at FDR ≤ 0.05 & |log2FC| ≥ 1; "
                "22 non-plasma-enriched single-arm trap markers with pure-plasma p > 0.10), enabling min_group_prop = "
                "0.005 naturally triggered two S_insuff compartments (DC_pDC capturing 62.3% of cDC1 and OOD_4 capturing "
                "19.5% of RBC and 9.9% of malignant plasma; 80.8% union OOD). All six pipelines highlight clear trade-"
                "offs: OpenKit_3Way was the ONLY tested pipeline to achieve 0/22 (0.0%) natural non-plasma trap FPR while "
                "discovering 593 FDR ≤ 0.05 genes (52.9% recall of strong within-plasma MM drivers), whereas official "
                "CellTypist + edgeR ACAT excelled on overall recall/trap balance in this 94.8%-plasma-monomorphic tissue "
                "(99.8% recall with only 1/22 [4.6%: VCAN] traps, outperforming OpenKit-Gated Two-Stage edgeR [69.7% "
                "recall, 1,102 calls, 4/22 (18.2%) traps: SLC40A1, CA1, APOE, VCAN], WholeCohort edgeR [99.5%, 3/22 "
                "(13.6%)], SingleR + edgeR ACAT [100.0%, 5/22 (22.7%)], and ungated S_shared edgeR [99.5%, 5/22 (22.7%)]). "
                "Per-gene gate inspection across all 22 natural traps partitions cleanly as 10 + 8 + 4 = 22 (Table S62): 10/22 traps failed OpenKit's "
                "Stage-1 gate (HCST, MARCKS, ITGB2, DEK, GLUL, FCMR, RGS10, VCAM1, EPB41 with R_within = 0.063–0.496, "
                "plus ITGB1 with unident_frac = 0.262 > 0.25), specifically blocking the ungated S_shared false positive "
                "VCAM1 (R_within = 0.428; gated FDR = 1.00 vs ungated FDR = 0.0142); conversely, 8/22 passed Stage-1 gating "
                "(R_within = 0.501–0.825: S100A4, FYB1, PIP4K2A, CD81, TYROBP, SYNE2, LCP1, and HBB) and were "
                "non-significant purely from Stage-2 S_shared stratification (FDR = 0.093–0.898, vs SingleR calling HBB/TYROBP/SYNE2 and WholeCohort calling "
                "FYB1), while the remaining 4/22 rare-compartment traps (VCAN, APOE, CA1, SLC40A1) passed both Stage-1 and Stage-2 in 94.8%-plasma "
                "marrow. Despite lower overall recall than CellTypist in this extreme monomorphic tissue, OpenKit-Gated "
                "Two-Stage edgeR still lifted within-plasma MM proteostasis, proteasome, chaperone, translation, and "
                "OXPHOS driver discovery +16.8 pp over linear OpenKit_3Way (52.9% → 69.7%), recovering PPIA (+2.81, "
                "R_within = 0.73, gated FDR = 3.96 × 10⁻⁷), NDUFS2 (+2.03, R = 0.76), ATP5MF (+1.95, R = 0.72), UBA52 "
                "(+1.90, R = 0.78), RPL32 (+1.85, R = 0.78), TKFC (+1.81, R = 0.79), RPS19 (+1.77, R = 0.79 — missed by "
                "linear OpenKit_3Way at FDR = 0.208 and rescued to gated FDR = 6.92 × 10⁻⁷), PSMB4 (+1.76, R = 0.73), "
                "MYL12A (+1.72, R = 0.80), CCT4 (+1.66, R = 0.71), and DNAJA1 (+1.56, R = 0.76) (Fig. 7D; Table S62)."
            ),
            (
                None,
                "To address donor statistical weighting and atlas-free clustering directly, we audited E-MTAB-10026 (96 "
                "donors; 3.9× cell-count spread 634–2,500), Wilk Seq-Well (13 donors; uncapped cell-count spread), and "
                "all 30 BMMC combinations (Table S58). First, replacing default equal-donor OLS with shared WLS "
                "projections weighted by √N_d or N_d (via optional donor_weights) preserved exact Proposition 2 conservation "
                "across all cohorts (max error ≤ 3.84 × 10⁻¹⁵) and produced near-identical within-state estimates "
                "(Pearson r = 0.995–1.000 on E-MTAB-10026 and BMMC, 0.979–0.995 on Wilk; Spearman ρ = 0.986–1.000 on "
                "E-MTAB/BMMC and 0.937–0.983 on Wilk), while default equal-donor OLS matched or outperformed cell-count "
                "WLS on E-MTAB-10026 and Wilk while tying within 0.02 pp on BMMC Omit16 (E-MTAB CanGate 40.0% vs 44.3% "
                "WLS_N; Wilk 3.3% vs 7.7%; BMMC Omit16 0.31% vs 0.29%)—empirically supporting equal donor biological-"
                "replicate weighting [@muscat2020, Squair2021]. "
                "Second, we benchmarked strictly group-blind unsupervised de novo PCA + donor-Harmony + Leiden clustering "
                "(resolutions 0.5 and 0.8; zero reference atlas) paired with either cell-count-weighted per-cluster "
                "log2(CP10K+1) Smyth EB aggregated across shared clusters via proportion-weighted Stouffer meta-t or "
                "Cauchy ACAT omnibus (StratLog2EB_Meta / StratLog2EB_Omnibus) or OpenKit's Proposition 2 engine "
                "(DeNovo_HarmonyLeiden_OpenKit3Way; Table S58). StratLog2EB answers a distinct statistical estimand—"
                "testing per-cluster DE existence (H0: β_k = 0) rather than >1.5× whole-tissue dominance—and therefore "
                "excelled at top-10% ranking on within-state-dominated E-MTAB-10026 (17.7% CanGate / 28.7% CrossSite "
                "via meta-t) while calling 2,168–2,350 genes at nominal FDR ≤ 0.05 (75.9%–83.7% apparent FAR against "
                "whole-tissue dominance truth, reflecting legitimate calls on Mixed/bidirectional genes plus same-donor "
                "cross-cluster Stouffer Z-correlation, alongside 45.4%–54.3% BMMC Omit16 and 27.7%–34.7% Wilk apparent "
                "FAR). Plugging those exact same de novo Leiden clusters into OpenKit's Proposition 2 engine immediately "
                "restored exact conservation (≤ 3.58 × 10⁻¹⁵), 0.50% BMMC Omit16 error, 29.0% BMMC emergent error, 6.7% "
                "Wilk error, and 48.5%–49.2% CanGate / 52.9%–53.2% CrossSite E-MTAB FDR FAR—confirming seamless "
                "compatibility when no atlas exists (and demonstrating where unsupervised clustering outperforms fixed "
                "reference transfer on unmodeled BMMC emergent states, 29.0% vs 48.9%), whereas reference-anchored OpenKit "
                "adds cross-cohort named state alignment and outperforms de novo Leiden on BMMC Omit16 (0.31% vs 0.50%) "
                "and Wilk (3.33% vs 6.7%; 32.6 s end-to-end vs 30.0–55.8 s de novo Leiden)."
            ),
            (
                "Clinical stress test in human intervertebral disc degeneration: endothelial audit and age confounding",
                "We next stress-tested OpenKit as a real-world clinical audit and negative-control failure-mode test on "
                "a nine-cohort human intervertebral disc degeneration (IVDD) atlas totaling 374,508 QC cells across 54 "
                "donors: a 7-cohort multi-compartment discovery atlas (253,686 cells, 27 donors: 183,344 nucleus pulposus "
                "[NP, 72.3%], 33,366 annulus fibrosus [AF, 13.2%], and 36,976 cartilaginous endplate [CEP, 14.6%], "
                "integrating surgical NP with cadaveric/organ-donor NP/AF/CEP and Modic CEP), external cadaveric NP "
                "GSE230809 (59,943 cells, 11 donors), and external surgical NP GSE153066 (60,879 cells, 16 donors; Fig. "
                "5A–E; Tables S28–S31, S35–S36) [@Gan2021, Cherif2022, Tu2022, Han2022, Ling2022, Swahn2024, ZhangY2021]. "
                "Healthy adult NP is physiologically avascular whereas surgical herniation specimens may incorporate "
                "vascularized margins and infiltrating leukocytes; crucially, PECAM1 (CD31) is co-expressed on myeloid/"
                "leukocyte populations in addition to endothelium. Auditing raw PECAM1⁺ alongside endothelial-specific "
                "(CDH5⁺, VWF⁺, CLDN5⁺) and leukocyte (PTPRC⁺, CD68⁺) transcripts (Fig. 5B; Table S35) confirmed near-"
                "absent endothelium in cadaveric GSE230809 (PECAM1⁺ 0.030% [18/59,943], CDH5⁺ 0.012%, VWF⁺ 0.140%, "
                "CLDN5⁺ 0.137%, pure PECAM1⁺ & [CDH5|VWF|CLDN5]⁺ & PTPRC⁻ = 0.000% [0/59,943]) versus the multi-"
                "compartment discovery atlas (PECAM1⁺ 4.23% [5.70% NP / 0.58% AF / 0.24% CEP], CDH5⁺ 1.34%, VWF⁺ 1.48%, "
                "CLDN5⁺ 2.11%) and resolved surgical GSE153066: although 5.23% (3,184/60,879) of GSE153066 cells "
                "expressed PECAM1, 60.3% (1,920/3,184; 3.15% of cohort) were PTPRC⁺ or CD68⁺ infiltrating myeloid/leukocyte cells, whereas true "
                "endothelial-specific markers were only 0.24% (CDH5⁺), 0.21% (VWF⁺), 0.28% (CLDN5⁺), and 0.22% (pure "
                "PECAM1⁺ & endothelial-specific & PTPRC⁻). Uncentered closed-world transfer severely contradicted "
                "cadaveric GSE230809 biology, assigning a donor-equal mean of 88.1% across all 11 donors (84.4% Healthy / "
                "89.5% Degenerated) to Endothelial_Vascular; OpenKit's dataset-standardized closed mode cut this to 8.23% "
                "and open-set gating to 1.15% (80.68% union OOD routed to ≤ 4 subclusters requiring independent "
                "annotation), while in surgical GSE153066 OpenKit closed (0.52%) and open-set (0.43%; 23.29% union OOD) "
                "closely tracked true endothelial-specific abundance (0.22%–0.28%)."
            ),
            (
                None,
                "Under our pre-locked external replication protocol on GSE230809 (Methods; Fig. 5C; Table S31), both "
                "primary consensus correlation-gain endpoints fell negative below the +0.10 pass threshold (ΔR vs "
                "All-Cell = −0.0885 [−0.2058, +0.0953]; vs Conv. Log2 = −0.1367 [−0.2296, +0.0757]), triggering "
                "negative replication reporting. Exact donor ages (Fig. 5D, left; Table S36) exposed a 10-year "
                "zero-overlap positivity violation between healthy cadaveric controls (21–27 y) and degenerated donors "
                "(37–68 y): fitting ~Deg + Age via Proposition 2 (conservation 6.99 × 10⁻¹⁵; Fig. 5D, right) shifted nominal "
                "p_dom < 0.05 within-state genes from 804 to 449 (−44.2%, 0 FDR ≤ 0.05), confirming inseparable age "
                "confounding. In surgical GSE153066 (partial age overlap with only 1/8 controls ≥ 38 y: 32–40 y vs 38–47 "
                "y), ~Deg + Age + Sex adjustment (conservation 1.24 × 10⁻¹⁴) yielded 50/19,339 (0.26%) nominal p_dom < "
                "0.05 candidates—below the 1.23% single-thread BMMC global-null IUT rate (all BH FDR = 1.00; illustrative decomposition of top "
                "nominal candidates shown strictly as a conservation check in Fig. 5E)."
            ),
            (
                "Sparse paired control, nine-regime synthesis, CPU scaling, and deployment workflow",
                "On the cross-chemistry paired longitudinal vaccination control (GSE164378 10x 5' + 54-ADT across the "
                "same eight Hao volunteers P1–P8, Day 0 vs Day 2, 49,147 cells, ~Day2 + Donor; Fig. 6A, Fig. S3B; "
                "Tables S24–S25, S40) [@Hao2021], pure 54-ADT gating confirmed modest CD14 monocyte contraction (27.5% → "
                "20.4% per-donor mean) with only 85/3,000 (2.8%) true within-state genes. Forcing top-10% (300) calls "
                "therefore imposes a 71.7% mathematical FAR floor (observed 86%–87% across all 16 methods). Under nominal "
                "BH FDR ≤ 0.10 control, OpenKit, Harmony, scANVI OpenOOD, and scPoli OpenOOD cleanly abstained (0 calls, "
                "empirical FAR N/A; conservation 1.85 × 10⁻¹⁵), whereas Whole-cohort PB fired 44 calls at 63.6% FAR."
            ),
            (
                None,
                "Synthesizing all nine high-signal benchmarks (six independent cohorts totaling 480,051 cells, excluding "
                "the separate 214,362-cell blinded E-MTAB-10026 validation and 374,508-cell spine audit) across all 16 "
                "harmonized methods under unified single-thread BLAS (Table 3; Fig. 6B; Figs. S1A, S2; Tables S32–S34) "
                "demonstrates consistent multi-regime protection under BOTH nine-regime and equal-weighted six-cohort "
                "aggregation. Across the nine regimes, OpenKit achieves the lowest mean FAR@10% overall (12.48% vs "
                "Soft-kMeans-Nbhd 13.02%, GPU scANVI OpenOOD 13.06%, scPoli Closed 14.59%, Simple 1-Bin 15.87%, official "
                "BiocPy SingleR 15.95%, Harmony 17.10%, official CellTypist 18.15%, Scanpy 19.19%, and Whole-cohort PB "
                "39.47%) and ranks #1 among all 14 reference-anchored methods across mean FAR@10% (12.48%), FAR@20% "
                "(21.16%), and AURC (0.3934), winning four strict column minimums in Table 3 (Mean FAR@10%, BMMC Omit16 "
                "0.31%, BMMC Comp10 5.07%, and RA Nat AURC 0.5644). Crucially, eliminating development-cohort weighting "
                "(collapsing three BMMC regimes and two RA regimes into six equal-weighted independent cohorts, n = 6) "
                "strengthens OpenKit's lead further: OpenKit ranks #1/16 OVERALL in BOTH six-cohort mean FAR@20% (17.52% "
                "vs Soft-kMeans-Nbhd 17.62%, GPU scANVI OpenOOD 17.71%, official SingleR 21.27%, official CellTypist "
                "21.94%) and six-cohort mean AURC (0.3474 vs Soft-kMeans-Nbhd 0.3478, GPU scANVI OpenOOD 0.3510, official "
                "SingleR 0.3747, official CellTypist 0.3793), and #1 among all CPU methods in six-cohort FAR@10% (9.46%, "
                "#2/16 overall behind GPU scANVI OpenOOD 9.16%; Fig. 6B inset)—while all 14 reference-anchored methods "
                "cluster tightly within 0.002 AURC (0.294–0.296) on the three high-coverage retrospective cohorts. Exact "
                "two-sided paired Wilcoxon "
                "signed-rank tests across the nine regimes confirm significant gains over GPU scPoli OpenOOD (FAR@10% p = "
                "0.0391 [7/9], FAR@20% p = 0.0156 [7/9], AURC p = 0.0039 [9/9]), Scanpy (p = 0.0156 across all three "
                "[7/9]), Harmony (FAR@20% p = 0.0078 [8/9], AURC p = 0.0039 [9/9]; FAR@10% p = 0.0781 [6/9]), GPU scANVI "
                "Closed (FAR@10% p = 0.0469 [6/9], FAR@20% p = 0.0391 [6/9], AURC p = 0.0547 [7/9]), RefPCA-Uncal "
                "(FAR@10% p = 0.0391 [6/9], FAR@20% p = 0.0391 [7/9], AURC p = 0.0078 [8/9]), and Whole-cohort PB "
                "(FAR@10% p = 0.0078, FAR@20% p = 0.0078, AURC p = 0.0117 [8/9]); collapsed to one mean per independent "
                "cohort (n = 6), OpenKit wins 6/6 cohorts in AURC (p = 0.0312) against both Harmony and GPU scPoli "
                "OpenOOD. Against official BiocPy SingleR 0.5.0 and official CellTypist 1.7.1, OpenKit cuts mean FAR@10% "
                "by 3.47 pp and 5.67 pp and wins 7/9 and 6/9 regimes in AURC (non-significant paired Wilcoxon across n = 9 "
                "regimes, p = 0.1289 and 0.1641, because SingleR and CellTypist edge low-error within-state cohorts Liu, "
                "MARS-seq, and coarse Wilk), while slashing worst-case reference-anchored FAR@10% regret from 19.41 pp "
                "(SingleR) and 21.00 pp (CellTypist) down to 5.67 pp (+7.33 pp vs scAdam 1-Bin on blinded E-MTAB-10026 at "
                "default min_group_prop = 0.0). OpenKit remains statistically indistinguishable from GPU scANVI OpenOOD "
                "(p = 0.20–0.37) and reference-free Soft-kMeans-Nbhd (p = 0.30–0.74; edges mean FAR@20% 21.10% and AURC "
                "0.3919 via synthetic BMMC Emergent4 yet degrades on multi-batch blood RA 0.5924 vs 0.5644 and lacks "
                "named three-way conservation). One-time "
                "reference calibration takes 9.36 s (10k Liu) or 14.95 s (15.9k Hao PBMC) on CPU, and post-fit query "
                "attribution scales linearly O(N) to 80,000 cells in 4.69 s (0.59 s / 10k cells; Fig. 6C; Table 4; "
                "Tables S41–S42). Figure 6D distills the openkit_decompose_anndata() workflow: select closed mode "
                "(enable_ood = False) when reference coverage exceeds >92% with low OOD triggering, default open-set "
                "subclustering (enable_ood = True) under lineage omission or platform shift, and min_group_prop = 0.005 "
                "when large cohorts (n_arm ≥ 20 / N_arm ≥ 20,000 cells) risk trace RNA bleed-through."
            ),
        ],
    ),
    (
        "Discussion",
        [
            (
                "Defensive open-set accounting, proportion-adaptive S_insuff rescue, and component mechanisms",
                "Our same-model factorial ablations (Fig. 1D–E; Tables S43–S44), four-method S_insuff audits (Fig. S6; "
                "Tables S51–S56), and multi-cohort proportion-adaptive sweep (Table S57) clarify three concrete "
                "mechanisms governing multi-donor open-set attribution. First, under multi-lineage omission, donor-"
                "harmonized multi-cluster OOD subclustering—not monolithic 1-bin Unknown pooling—drives accuracy, "
                "slashing BMMC FAR@10% from 24.6% (1-Bin) and 15.1% (closed mode) down to 0.31% inside the identical "
                "five-head model. Second, query anchor recentering curbs cross-platform distance-gate saturation 13-fold "
                "within the same model (44-fold vs RefPCA-Uncal), though its downstream routing effect is cohort-"
                "dependent (improving 1-Bin on Seq-Well and multi-cluster on GSE155673 while slightly elevating Seq-Well "
                "multi-cluster FAR from 1.3% to 2.9%). Third, explicitly isolating S_insuff halves BMMC RNA emergent "
                "leakage and eliminates fixed-ADT and proportion-adaptive true-absent CD14-monocyte leakage without "
                "discarding cells or breaking total conservation—cutting BMMC RNA emergent false calls (16.1% → 7.0% in "
                "Table S1; 13.6% → 6.8% in Table S55) and fixed-ADT CD14_Mono leakage (23.3%/19.2%/14.3% → 0.0%)—while "
                "proportion-adaptive support (min_group_prop = 0.005) maintains 0.00% null FDR across 360,000 permutation "
                "tests (Table S3), resolves O(ε·N_arm) large-cohort RNA bleed-through across all 6/6 RNA architectures on "
                "true-absent CD14_Mono (30.2% → 0.0%), proves safe across three independent large retrospective cohorts "
                "(Liu 46d, RA 36d, MARS-seq 66d), and lowers natural E-MTAB-10026 FAR@10% (40.0% → 26.0% in exploratory "
                "post-hoc sensitivity; closed mode 35.0% → 24.7%). Retaining "
                "min_group_prop = 0.0 for small cohorts (n_arm < 20, preventing shared Plasmablast over-exclusion on Wilk "
                "13d) and enabling 0.005 for large cohorts (n_arm ≥ 20 / N_arm ≥ 20,000 cells) provides a principled, "
                "scale-invariant rule."
            ),
            (
                "Positioning within the 2023–2026 single-cell inference and open-set landscape",
                "Rather than claiming universal dominance, our benchmarks define sharp operational niches relative to "
                "modern annotators, foundation models, and stratified or cluster-free DE frameworks. Recent consensus and "
                "open-set annotators—including PopV [@PopV2024], CellHint [@CellHint2023], scTab [@scTab2024], "
                "CellMemory [@CellMemory2025], and scAdam [@scAdam2026]—alongside single-cell foundation models "
                "(Geneformer, scGPT, SCimilarity [@Geneformer2023, scGPT2024, SCimilarity2025]) focus on cell-level "
                "representation or unknown-cell flagging without coupling OOD substates to donor-level covariate-adjusted "
                "three-way conservation. Consistent with independent zero-shot evaluations showing that calibrated linear "
                "models match or rival large transformers [@Boiarsky2024, Kedzierska2025], OpenKit's lightweight five-"
                "head CPU ensemble runs in 32.6 s (22.5 s closed mode) on 214k cells (4.4× faster than RTX 5090 scANVI, "
                "3.2×–8.5× faster than official CellTypist 1.7.1 [209.4 s CPU matched], and 52.6× faster than scPoli) and "
                "ranks #1/16 overall across six equal-weighted independent cohorts in BOTH AURC (0.3474) and FAR@20% "
                "(17.52%), #1 CPU in six-cohort FAR@10% (9.46%), and #1 among all 14 reference-anchored methods across "
                "nine-regime mean FAR@10% (12.48%), FAR@20% (21.16%), and AURC (0.3934; including #1 on both BMMC Omit16 "
                "[0.31%] and matched-reference Complete10 [5.07%], beating official SingleR [1.56% / 11.00%] and CellTypist "
                "[17.23% / 11.50%], and #1 on Wilk AuthorFine20 [2.00% vs 10.00% / 19.67%]), with significant paired "
                "Wilcoxon gains over Harmony, Scanpy, scPoli OpenOOD, scANVI Closed, RefPCA-Uncal, and PB (6/6 independent "
                "cohorts in AURC vs Harmony and scPoli OpenOOD). Equally decisive, on our non-circular Gamma–Poisson NB "
                "count benchmark under strictly correlation-valid Cauchy ACAT aggregation (Fig. 7A–B; Table S59), "
                "OpenKit-Gated Two-Stage resolves BOTH linear CP10K lower recall and ungated count-DE trap leakage—"
                "holding 0.00% trap-marker FPR across all three pan-lineage regimes (4.06% FDP / 91.9% recall on complete "
                "ref; 9.50% / 88.3% on 2-omitted lineages; 2.52% / 80.9% on single-arm emergent; 0.33 calls/1,500 genes "
                "on pure null) and cutting single-lineage-DE trap FPR to 0.24% (41.8% recall vs 0.0% linear OpenKit_3Way) "
                "while closed-world official PyDESeq2, edgeR QL, and limma ACAT pipelines collapse to 37.3%–64.0% FDP "
                "(42.7%–100.0% trap FPR) and ungated S_shared edgeR leaks 25.2%–33.4% FDP (43.1%–51.7% trap FPR). "
                "Conversely, when a same-platform reference already covers >92% of query cells without single-arm states, "
                "closed or 1-bin mappers match or exceed open-set subclustering (blinded E-MTAB-10026 at min_group_prop "
                "= 0.0: scAdam 1-Bin 32.7%, Harmony 34.7%, official SingleR 0.5.0 beating OpenKit_Open across 4/4 "
                "CanonicalGate/CrossSite × 0.0/0.005 comparisons, and OpenKit's built-in closed mode 35.0% [matched CPU "
                "35.7% beating SingleR 36.0% and CellTypist 40.7% on CanonicalGate] vs open-set 40.0%, Table S60). "
                "Likewise, on 94.8%-plasma-monomorphic bone marrow myeloma (GSE117156, Fig. 7D, Table S62), CellTypist + "
                "edgeR achieves 99.8% recall with 1/22 traps whereas OpenKit_3Way uniquely achieves 0/22 traps (52.9% "
                "recall) and OpenKit-Gated edgeR recovers 69.7% MM drivers while leaving 4/22 rare-compartment traps and "
                "blocking ungated trap VCAM1 (R_within = 0.428). Together, unified E-MTAB-10026 gated ISG/S100 recovery "
                "(7/7 ISGs, 3/3 S100s, 0/6 pure-composition traps, KLRB1+NCR3 MAIT boundary, plus ultra-pure "
                "platelet-free CD14_Mono TPM4 confirmation; Fig. 7C; Table S61), natural myeloma S_insuff audit, and "
                "Table S58 de novo Harmony + Leiden comparison clarify "
                "estimand complementarity with modern per-cell-type DE tools (muscat, dreamlet, Memento [@muscat2020, "
                "dreamlet2026, Memento2024]), misclassification-aware abundance models (DCATS [@DCATS2023]), and cluster-"
                "free latent DE frameworks (miloDE, LEMUR, MrVI [@miloDE2024, LEMUR2025, MrVI2025]): per-cell-type count "
                "models answer 'in which shared cell types does gene g change?' (and retain full lineage-specific power "
                "on S_shared even when a major single-arm compartment forces OpenKit's whole-tissue accounting to abstain "
                "at 0.0% FDR sensitivity on CD14_Mono), whereas OpenKit answers 'does whole-tissue change in gene g "
                "reflect predominantly within-state regulation, composition shift, or unidentifiable single-arm "
                "contribution?'—operating cleanly either upstream of dreamlet/muscat on S_shared or atop de novo Leiden "
                "clusters when no atlas exists."
            ),
            (
                "OOD identifiability boundary, statistical assumptions, and future directions",
                "Six boundaries merit explicit attention. First, OpenKit's spherical OOD gate cannot mathematically "
                "distinguish a genuinely absent cell lineage (platelets, granulocytes, malignant plasma) from an "
                "extremely perturbed activation state of a modeled lineage (e.g., naive T convergence in BMMC [42%–43%], "
                "cytotoxic CD8 T homology in E-MTAB-10026 [13.7%] and Wilk [19.7%], or severe cadaveric shift in "
                "GSE230809 [80.7%]); if extreme disease activation pushes cells across the OOD gate into a case-enriched "
                "OOD_k cluster, genuine within-state activation can be reclassified into β̂_shift or β̂_unident. Users "
                "should therefore inspect marker genes of every discovered OOD_k subcluster before interpreting it as a "
                "novel lineage versus an activated substate. Second, exact additive conservation on the cell-averaged "
                "linear CP10K scale (e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)) complements rather than replaces negative-binomial "
                "per-cluster DE (DESeq2/edgeR/muscat/dreamlet): linear CP10K gives cells of differing library sizes equal "
                "unit weight, remains subject to intracellular compositional closure under extreme immunoglobulin or "
                "hemoglobin expression, can cancel opposing lineage-specific shifts in Σ_{S_shared}, and defines a "
                "specific pooled-anchor interaction partition. Expanding π_{d,k} = q_pool[k] + (π_{d,k} − q_pool[k]) in "
                "Y_d^within = [Σ_{S_shared} π_{d,k}(μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g) shows that relative to the "
                "pooled anchor (q_pool, μ_pool), per-donor cross-product interaction mass (π_{d,k} − q_pool[k])(μ_{d,k}(g) "
                "− μ_pool[k,g]) resides entirely inside Y_d^within (not Y_d^shift); relative to a classical control-"
                "anchored KOB baseline (q_0, μ_0), the arm-mean interaction (Δπ)(Δμ) splits between β̂_shift (weight w_1 "
                "= N_1 q_1 / (N_1 q_1 + N_0 q_0)) and β̂_within (weight w_0 = 1 − w_1), inducing harmonic-mean "
                "attenuation of β̂_within under extreme asymmetric expansion and imbalanced arms (Supplementary Note S1). "
                "While Proposition 2 generalizes identically to arbitrary donor weights (Table S58; WLS conservation ≤ 3.84 "
                "× 10⁻¹⁵), equal-donor OLS matched or outperformed cell-count WLS on E-MTAB-10026 and Wilk while tying "
                "within 0.02 pp on BMMC Omit16, preventing large-count "
                "donors from dominating replicate variance [@muscat2020, Squair2021]. Third, isolating high-variance "
                "single-arm compartments trades whole-tissue nominal BH FDR ≤ 0.05 sensitivity for zero unidentifiable "
                "calls (Fig. S6C; Table S56), and S_insuff support partitioning inspects arm labels after strictly "
                "group-blind transfer and OOD subclustering (verified null-calibrated at 0.00% FDR across 360,000 "
                "permutation tests at both 0.0 and 0.005, Fig. S1C; Table S3). "
                "Fourth, real-cohort benchmark truth labels use the linear-CP10K 1.5× margin on orthogonal ADT/author "
                "states, which we corroborated via MarkerExcluded genes, independent stratified-OLS Indep_WTop20, known-"
                "injection stress testing, and the non-circular Gamma–Poisson NB count benchmark against official "
                "PyDESeq2/edgeR/limma (Table S59). Fifth, capped k_ood ≤ 4 subclustering and dataset-wise query column "
                "and 40-PC Z-scoring (transfer.py:209) can distort angular geometry under severely skewed composition "
                "(e.g., avascular cadaveric spine GSE230809: 80.7% union OOD, negative replication ΔR = −0.0885/−0.1367, "
                "10-year age positivity violation), whereas endothelial-specific marker audits (CDH5/VWF/CLDN5 + "
                "PTPRC/CD68) confirmed that OpenKit accurately tracked true endothelium in surgical GSE153066. Finally, "
                "single-cohort jackknife 95% CIs typically span zero (Table 2), while n = 11–16 cohorts support only "
                "exploratory screening versus FDR-controlled discovery at n = 36–96. Extending OpenKit with Huber/"
                "sandwich donor covariance, per-batch support checks, adaptive k_ood selection, and direct interfaces to "
                "dreamlet/muscat on S_shared remains valuable future work."
            ),
        ],
    ),
    (
        "Conclusions",
        [
            (
                None,
                "OpenKit (openkit-sc) provides a fast, CPU-native defensive open-set attribution framework that "
                "formalizes an explicit identifiability boundary for multi-donor single-cell differential expression—"
                "isolating unidentifiable single-arm cell states (S_insuff) with proportion-adaptive support while "
                "separating composition shifts from covariate-adjusted within-state transcriptional regulation across "
                "imperfect atlases and cross-platform cohorts. By uniting multi-cluster OOD subclustering, spherical OOD "
                "gating, exact Proposition 1–2 three-way conservation (including donor-WLS and de novo cluster compatibility), "
                "and Smyth EB 1× IUT dominance inference—alongside transparent operating boundaries and toggleable closed "
                "routing—OpenKit delivers a reproducible accounting layer complementing stratified per-cell-type DE in "
                "clinical single-cell genomics."
            ),
        ],
    ),
    (
        "Methods",
        [
            (
                "Cohort curation, reference taxonomies, donor-aware splits, and full-library CP10K normalization",
                "All 17 public human single-cell datasets organized into nine benchmark systems spanning ten assay "
                "cohorts (1,279,832 QC cells, 340 unique donors after deduplicating volunteers P1–P8 shared across "
                "GSE164378 3' and 5'; Table 1; input SHA256 manifest in Table S45) retained raw integer UMI matrices: "
                "(1) Hao et al. PBMC 3' CITE-seq reference (161,764 cells, 8 donors; Day 0 healthy reference subsampled "
                "to ≤ 2,500 cells/state across 8 leukocyte lineages, 15,916 fitted cells) [@Hao2021]; (2) Luecken et al. "
                "BMMC 134-ADT CITE-seq (GSE194122; 90,261 cells, 9 donors, 4 sites, 7 lineages; strict cross-site outer "
                "folds excluding cross-site donor1: Fold A trains sites 1–2 / tests Donors 6–9; Fold B trains sites 3–4 / "
                "tests Donors 2–5; 30 combos = 2 folds × 3 ref regimes × 5 scenarios) [@LueckenBMMC2021]; (3) COVID-19 "
                "39-ADT CITE-seq (GSE155673; 56,482 cells, 12 donors) [@Arunachalam2020]; (4) Wilk et al. Seq-Well "
                "COVID-19 (GSE150728; 44,721 cells, 13 donors; AuthorCoarse13 & AuthorFine20) [@Wilk2020]; (5) Ledergor "
                "et al. MARS-seq myeloma (GSE117156; 54,753 cells, 66 donors; pre-locked retrospective) [@Ledergor2018]; "
                "(6) Liu et al. 10x 5' COVID-19 (GSE161918; 125,117 cells, 46 donors, ~COVID+Age+Sex; pre-locked "
                "retrospective) [@Liu2021]; (7) multi-batch RA blood (Binvignat et al. [@Binvignat2024], CZ CELLxGENE "
                "e1a9ca56-f2ee-435d-980a-4f49ab7a952b; 108,717 cells, 36 donors, ~RA+Sex+Age+Batch where Age denotes "
                "development_stage; pre-locked retrospective); (8) Hao et al. 10x 5' 54-ADT paired vaccination "
                "(GSE164378; 49,147 cells, 8 volunteers × Day 0/Day 2, ~Day2+Donor) [@Hao2021]; (9) Stephenson et al. "
                "10x 5' 192-ADT COVID-19 PBMC (E-MTAB-10026; 214,362 cells, 96 ADT+ baseline donors from Cambridge "
                "[36v11] and Newcastle [39v10], ≤ 2,500 cells/donor, ~COVID+Site+Sex+Age_z; blinded protocol SHA256 = "
                "ffca4b46...; GSE228597 [@Blum2024] excluded pre-modeling for 100% case–batch collinearity) "
                "[@Stephenson2021]; and (10) nine-cohort human IVDD atlas (374,508 cells, 54 distinct donors across 8 "
                "disc states: 7-cohort multi-compartment discovery atlas [253,686 cells: 183,344 NP, 33,366 AF, 36,976 "
                "CEP across GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889], cadaveric NP "
                "GSE230809, and surgical NP GSE153066) [@Gan2021, Cherif2022, Tu2022, Han2022, Ling2022, Swahn2024, "
                "ZhangY2021]. Full-library CP10K computes total raw library size L_i = Σ_{all g'} C_{i,g'} prior to "
                "selecting the top 3,000 shared expressed genes: X_{i,g}^CP10K = 10⁴ · C_{i,g} / max(L_i, 1), and "
                "X_{i,g}^log = ln(1 + X_{i,g}^CP10K) [@AhlmannEltze2023]."
            ),
            (
                "Orthogonal zero-RNA surface-protein (ADT) reference definitions",
                "To minimize RNA marker circularity across four CITE-seq benchmarks, cell identities were predicted or "
                "gated from surface-protein antibodies with zero RNA at inference, explicitly distinguishing pure-"
                "antibody rules from ADT classifiers trained on multimodal author labels: (i) BMMC 134-ADT fit an "
                "outer-fold L2 logistic classifier (C = 0.5) on training-standardized CLR antibodies against 7-lineage "
                "annotations; (ii) GSE155673 Pure 39-ADT used deterministic CLR antibody gating across 8 leukocyte gates "
                "(evaluating Natural8Ref and Omit Mono+B+Plasmablast on MarkerExcluded genes excluding 158 canonical "
                "lineage, mitochondrial, ribosomal, HLA, and IG genes; Liu 46d MarkerExcluded excluded 150 canonical "
                "genes); (iii) GSE164378 Pure 54-ADT gated paired Day 0 / Day 2 states strictly from 54 antibodies; and "
                "(iv) blinded E-MTAB-10026 Pure 192-ADT normalized 188 non-isotype TotalSeq-C antibodies minus donor-"
                "matched isotype baselines to build both Pure192ADT_CanonicalGate_12State (deterministic antibody rule, "
                "zero author labels; augmented with AB_CD14 > 0.45 & AB_SIGLEC1 > 1.0 CD14_Mono_CD169hi) and "
                "Pure192ADT_CrossSite_12State (cross-site Cambridge ↔ Newcastle 192-ADT L2 classifier trained on author "
                "labels; 68.55% cell concordance; Supplementary Notes S5–S6)."
            ),
            (
                "Five-head calibrated ensemble, anchor-recentered spherical OOD gate, and RefPCA-Uncal ablation (transfer.py)",
                "Verbatim to openkit_sc/transfer.py:87–364 (Table 5), OpenKitTransferModel selects H = 1,200 shared HVGs "
                "on reference X^log and fits five group-blind heads using dataset-wise gene column standardization "
                "_zscore_cols (axis = 0, clipped [−8, 8]) and cell row L2-normalization (axis = 1): (G1) uncentered "
                "row-L2 cosine centroids; (G2) col-z row-L2 cosine centroids; (G3) col-z spherical PCA (≤ 40 PCs) L2 "
                "logistic regression (C = 2.0); (G4) col-z spherical PCA MLP ((64, 32), α = 10⁻², ≤ 80 epochs); and (G5) "
                "reference-standardized PCA L2 logistic regression (C = 0.5; G3–G5 trained on ≤ 15,000 class-balanced "
                "reference cells). After projecting query cells onto the reference 40-PC SVD basis for heads G3–G4 and "
                "spherical PCA cosine distance, transfer.py:209 re-applies dataset-wise column Z-scoring across query "
                "cells prior to row L2-normalization to remove cross-platform principal-component scale shifts (noting in "
                "Table 5 and Discussion that severely composition-skewed single-tissue queries such as avascular NP can "
                "incur angular shift under full-cohort PC Z-scoring). Reference donor folds (min(n_ref_donors, 4)) calibrate per-head NLL temperatures T_g "
                "and collect out-of-donor spherical cosine distances d_cos(i) = 0.5(1 − max_k cos_PCA) + 0.5(1 − max_k "
                "cos_G2) to set median m_ref, robust scale MAD_ref = max(1.4826 · median|d_cos − m_ref|, 10⁻³), pooled "
                "98th percentile q_ref, and z_ref = max((q_ref − m_ref)/MAD_ref, 2.0). At query time, G1–G4 average into "
                "p_inv, agreement a with G5 sets w_ref = clip((a − 0.55)/0.30, 0, 1) × 0.20, and p_ens = (1 − w_ref) "
                "p_inv + w_ref p_ref. High-confidence anchors A = {max p_ens ≥ 0.70} (when enable_anchor_recenter = True "
                "and |A| ≥ 200) yield τ_query = max(q_ref, m_anc + z_ref · max(MAD_anc, MAD_ref)); union OOD flags "
                "d_cos > τ_query or max p_ens < 0.55 (Note S2). For direct ablation, RefPCA-Uncal applies fixed "
                "reference gene standardization, un-recentered reference-PCA Euclidean gating, and an uncalibrated "
                "bootstrap z-score heuristic (unadjusted Score > 2.0 in Fig. S1C)."
            ),
            (
                "Group-blind donor-harmonized OOD subclustering and operating modes (pipeline.py)",
                "In openkit_sc/pipeline.py (Table 5), OpenKit discards zero cells and never accesses condition labels "
                "during transfer, gating, or subclustering. In default open-set mode (enable_ood = True), whenever "
                "N_ood ≥ 100, OOD cells select ≤ 800 dispersed genes, compute ≤ 15 PCs via TruncatedSVD, apply "
                "donor-only Harmony (8 iterations) [@Harmony2019], and cluster into nc = min(4, max(1, N_ood // 200)) "
                "subclusters via MiniBatchKMeans (K_open = K_ref + nc; K_open = K_ref if N_ood < 100). Setting "
                "enable_ood = False bypasses OOD subclustering (K_open = K_ref) for >92%-covered references, "
                "enable_anchor_recenter (CLI --disable-anchor-recenter) toggles query anchor recentering, and "
                "n_ood_clusters = 1 selects the 1-bin ablation."
            ),
            (
                "Propositions 1–2: Exact donor-level three-way conservation, proportion-adaptive support, and donor WLS (inference.py)",
                "In openkit_sc/inference.py (Table 5), let d ∈ {1, ..., D} index donors with condition c_d ∈ {0, 1}, "
                "state weights W_{i,k} (Σ_k W_{i,k} = 1), donor proportions π_{d,k}, and cell-averaged CP10K pseudobulk "
                "e_d(g) = Σ_k π_{d,k} μ_{d,k}(g). State k enters S_shared iff both arms have total cell weight ≥ 10.0, "
                "mean arm proportion ≥ min_group_prop (default 0.0; recommended 0.005 for large cohorts with n_arm ≥ 20 "
                "or N_arm ≥ 20,000 cells), AND ≥ min(2, n_arm) donors contributing ≥ 2.0 cells; remaining states enter "
                "S_insuff. Using group-blind pooled anchors q_pool[k], μ_pool[k,g], E_0(g) = Σ_{k ∈ S_shared} q_pool[k] "
                "μ_pool[k,g], and s_pool(g) = mean_d(e_d(g)) + 0.1, Proposition 1 defines Y_d^tot(g) = (e_d(g) − E_0(g)) / "
                "s_pool(g), Y_d^shift(g) = [Σ_{S_shared} (π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g), Y_d^within(g) = "
                "[Σ_{S_shared} π_{d,k} (μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g), and Y_d^unident(g) = [Σ_{S_insuff} "
                "π_{d,k} μ_{d,k}(g)] / s_pool(g), conserving Y_d^tot ≡ Y_d^shift + Y_d^within + Y_d^unident pointwise. "
                "Proposition 2: For any full-rank donor design X ∈ ℝ^{D × p} and any positive diagonal donor weight matrix "
                "W_don (default W_don = I for equal-donor OLS; optional donor_weights), applying the shared projection "
                "P_{X,W} = (X^T W_don X)^+ X^T W_don preserves β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; "
                "S_insuff) to IEEE-754 precision (≤ 1.24 × 10⁻¹⁴ OLS; ≤ 3.84 × 10⁻¹⁵ WLS; Fig. S1B; Tables S45, S58)."
            ),
            (
                "Empirical Bayes moderated-t, Berger 1× IUT dominance, abstaining baselines, and evaluation metrics",
                "Residual variances across active genes (mean_d e_d(g) > 0.05) undergo Smyth empirical Bayes shrinkage "
                "with prior degrees of freedom d_0 clipped to [0.1, 100] [@Smyth2004]. Testing 1× dominance |β_within(g)| "
                "> max(|β_shift(g)|, |β_unident(g)|) fits Smyth EB moderated-t on paired donor contrasts Y_within ± "
                "Y_shift (and Y_within ± Y_unident when S_insuff ≠ ∅), taking p_dom,within(g) = clip(2 · min(p_w,pos, "
                "p_w,neg), 0, 1) directly into Benjamini–Hochberg FDR [@BH1995] (symmetrically for β_shift). For "
                "S_insuff validation (Tables S51–S55), matched baselines held W, X, and the EB-IUT backend identical: "
                "2W_Forced forces S_insuff = ∅; 2W_DropReNorm drops S_insuff cells and renormalizes π_{d,k} over "
                "S_shared; 2W_Shared2IUT masks S_insuff without Y_d^unident in Berger's IUT. Separate from the 1× IUT, "
                "the benchmark truth labeler (inference.py:757–772) uses a 1.5×/1.25× margin (mag_thresh = 0.15) to "
                "classify Comp, Within, Unident, Null (< 0.075), or Mixed genes. Tie-safe Risk–Coverage [@Geifman2017] "
                "(inference.py:814–905) sorts active genes by descending dominance confidence (stable mergesort, tied "
                "blocks averaged), reporting FAR@10%, FAR@20%, and 40-grid trapezoidal AURC (5%–100%). PureWithin_WTop20 "
                "evaluates recall strictly among true Within genes, corroborated by non-circular per-state donor-OLS "
                "Indep_WTop20. Zero-call nominal FDR thresholds (N_Called = 0) return NaN and report empirical FAR as N/A."
            ),
            (
                "Known-injection stress test, min_group_prop RNA rescue, de novo Leiden + WLS audit, and IVDD protocol",
                "For the 20-replicate known-injection stress test (Table S56), each replicate retained real 96-donor "
                "E-MTAB-10026 covariates and 12-state proportions (active composition shifts plus case-only Plasmablast "
                "or CD14_Mono), kept 80% (2,400) genes strictly non-injected (δ_within ≡ 0), and injected a 1.45× "
                "within-state fold change in 20% (600 genes). For the Table S57 min_group_prop sweep ({0.0, 0.002, "
                "0.005, 0.01, 0.02}), all six RNA architectures were evaluated on natural E-MTAB-10026 (CanonicalGate "
                "and CrossSite; AllExpressed and MarkerExcluded), controlled true-absent CD14_Mono (removing both "
                "ADT-gated and author CD14/Mono_prolif from Healthy), ADT-only CD14_Mono, Plasmablast, RBC, three "
                "independent large retrospective cohorts (Liu 46d, RA 36d, MARS-seq 66d), Wilk 13d, and BMMC. For Table "
                "S58, donor-WLS evaluated w_d ∈ {1, √N_d, N_d} via shared W^{1/2} pre-multiplication; de novo clustering "
                "ran strictly group-blind 1,200-HVG TruncatedSVD (30 PCs), donor-Harmony (10 iterations), kNN (k = 15), "
                "and igraph Leiden (resolutions 0.5 and 0.8), evaluated via both OpenKit Proposition 2 "
                "(DeNovo_HarmonyLeiden_OpenKit3Way) and cell-count-weighted per-cluster log2(CP10K+1) Smyth EB "
                "moderated-t aggregated across bilaterally supported clusters via proportion-weighted Stouffer meta-t "
                "(StratLog2EB_Meta) or Cauchy ACAT omnibus (StratLog2EB_Omnibus). For the non-circular NB count benchmark "
                "(Fig. 7A–B; Table S59), raw integer UMI matrices (3 replicates × 32 donors × 1,500 genes across 8–10 "
                "states, 16,000 cells/cohort) were drawn from Gamma–Poisson distributions with shared donor-level random "
                "effects and known generative within-state fold changes plus lineage-exclusive trap markers across five "
                "regimes (NB_CompShift_CompleteRef, NB_OmittedLineages_2Missing, NB_SingleArm_Emergent_Sinsuff, "
                "NB_PureNull_CompleteRef, and NB_SingleLineageDE_Omitted2 with zero pan-lineage DE and 2×/0.5× fold "
                "changes restricted exclusively to CD4_T [150 genes] and minor B_Cell [150 genes]), benchmarked against "
                "official PyDESeq2 0.7.0, official edgeR quasi-likelihood "
                "(inmoose 0.9.1), and official limma paired with official BiocPy SingleR 0.5.0 and CellTypist 1.7.1. "
                "Across all stratified count-DE comparators, per-state p-values were combined strictly via the "
                "correlation-valid Cauchy Combination Test (ACAT; Liu & Xie [@ACAT2020]) implemented in "
                "combine_acat_omnibus (inference.py:911–945), following the Liu–Xie convention of mapping untested/exact "
                "p = 1 states to 1 − 1/max(K, 2) (upper-clipped at 1 − 10⁻⁴) to prevent negative Cauchy singularities "
                "(verified calibrated on 100,000 correlated-null draws). OpenKit-Gated Two-Stage "
                "(apply_openkit_conservation_gate, inference.py:948–1031) couples Stage-1 Proposition 2 conservation "
                "fractions R_within(g) = |β̂_within(g)| / (|β̂_within(g)| + |β̂_shift(g)| + |β̂_unident(g)| + ε) ≥ 0.50 "
                "and unident_frac(g) ≤ 0.25 with Stage-2 stratified count-DE ACAT p-values on S_shared, computing BH-FDR "
                "strictly over all expressed genes (full-universe denominator) so gated calls remain a strict subset of "
                "full-universe Stage-2 calls under the global null. For unified E-MTAB-10026 validation (Fig. 7C; Tables "
                "S60–S61), all analyses locked strictly to the canonical V24 3,000-gene panel (547 CanonicalGate TP, 482 "
                "CrossSite TP, 7/7 ISGs); multimodal TPM4 platelet-doublet depletion audited CanonicalGate CD14_Mono across "
                "three tiers up to AB_ITGA2B < 0 & AB_SELP < 0 & full-transcriptome PPBP = 0 & PF4 = 0 (16,792 cells, 49 "
                "donors). For natural zero-deletion multiple myeloma validation (Fig. 7D; Table S62), the healthy Hao "
                "8-state reference was transferred directly onto untouched GSE117156 (54,753 cells, 55 MM vs 11 controls, "
                "min_group_prop = 0.005) and audited against independent author-pure Plasma-cell edgeR QL DE (975 strong "
                "drivers) and 22 non-plasma-enriched single-arm trap markers (pure-plasma p > 0.10). For Spine IVDD (Fig. "
                "5; Table S31), a pre-locked three-cohort surgical discovery consensus (SHA256 = 28273433...) was tested "
                "on unseen GSE230809 via ΔR with pass criteria ΔR ≥ +0.10 and bootstrap 95% CI > 0."
            ),
            (
                "Comparator suite, resampling symmetry, BLAS pinning, and open-source archiving",
                "All 16 master-benchmark methods—plus scAdam (scParadise 1.2.0 [@scAdam2026]) on E-MTAB-10026—shared "
                "identical full-library CP10K inputs, 3,000 genes, covariate designs, and (for state-anchored methods) "
                "Proposition 2 EB-IUT (Python/SciPy [@SciPy2020]). Official reference-transfer packages BiocPy singler "
                "0.5.0 [@SingleR2019] and celltypist 1.7.1 (majority_voting=True [@CellTypist2022]) were executed "
                "directly via openkit_sc/baselines.py across every CPU benchmark and jackknife block; GPU scPoli "
                "[@scArches2022, scPoli2023], scANVI [@scANVI2021, scviTools2022], and scAdam [@scAdam2026] ran on one "
                "RTX 5090, alongside Whole-cohort PB [@muscat2020, Smyth2004] and Soft-kMeans-Nbhd (a 24-cluster soft "
                "k-means reference-free neighborhood baseline conceptually distinct from miloDE [@miloDE2024]). Single-"
                "thread BLAS (OMP/OPENBLAS/MKL/NUMEXPR = 1) was pinned uniformly across ALL CPU master benchmarks, "
                "official baselines, ablations, blinded E-MTAB-10026, S_insuff and NB/null/myeloma audits (Tables S1–S62), "
                "and standalone verification (bitwise repeatability max |diff| = 0.0 on BMMC Fold A; Table S45). Paired "
                "uncertainty used leave-one-donor-out (n = 12–13) or stratified delete-group jackknife (22×3d MARS-seq, "
                "23×2d Liu, 18×2d RA, 21 blocks E-MTAB-10026) [@EfronStein1981], with cell-wise invariant and fixed-"
                "upstream GPU rows explicitly flagged in Table 2; multi-regime summary comparisons across Table 3 used "
                "exact two-sided paired Wilcoxon signed-rank tests (scipy.stats.wilcoxon, zero_method='wilcox', discarding "
                "exact zero-difference ties). Source code, all 62 Supplementary Tables, pre-locked protocols, compact "
                "sufficient-statistics fixtures, claims-to-table traceability matrix, and the standalone verification "
                "suite ship in openkit-sc v2.3.0 "
                "(https://github.com/babarose2023/openkit-sc; Zenodo Concept DOI https://doi.org/10.5281/zenodo.24688733)."
            ),
        ],
    ),
    (
        "Additional files",
        [
            (
                None,
                "Additional file 1 (Additional_file_1_Supplementary_Information.pdf): Supplementary Notes S1–S7 "
                "(mathematical proofs of Propositions 1–2 including WLS conservation, pooled-anchor interaction algebra, "
                "and Stage-1 conservation gate / Liu–Xie ACAT omnibus, five-head ensemble & 5-seed ablation, orthogonal "
                "ADT gating, Spine IVDD pre-locked boundary and compartment/endothelial audit, blinded E-MTAB-10026 "
                "protocol disclosure, S_insuff four-method validation, min_group_prop RNA rescue, non-circular NB count "
                "benchmark, unified 3,000-gene E-MTAB gated ISG & ultra-pure TPM4 audit, natural zero-deletion multiple "
                "myeloma discovery, and de novo Leiden/WLS audits, plus guide to Tables S1–S62) and Supplementary "
                "Figures S1–S6."
            ),
            (
                None,
                "Additional file 2 (Additional_file_2_Supplementary_Tables_S1_to_S62.xlsx): Complete zero-truncation "
                "Excel workbook containing README_Index and all 62 audited data tables (Tables S1–S62, including unified "
                "single-thread official SingleR 0.5.0 / CellTypist 1.7.1 tables, 360,000-test null calibration in Table "
                "S3, 10-cohort input hashes and five-design conservation checks in Table S45, blinded E-MTAB-10026 in "
                "Tables S46–S50, four-method S_insuff in Tables S51–S55, known-injection stress test in Table S56, "
                "min_group_prop end-to-end RNA rescue in Table S57, Donor-WLS & De Novo Harmony + Leiden comparison in "
                "Table S58, non-circular NB count benchmark with Liu–Xie ACAT omnibus & OpenKit-Gated Two-Stage in Table "
                "S59, unified 3,000-gene E-MTAB-10026 official SingleR/CellTypist benchmark in Table S60, unified 3,000-"
                "gene OpenKit-Gated Two-Stage ISG/S100/trap & ultra-pure platelet-free TPM4 audit in Table S61, and "
                "natural zero-deletion 66-donor multiple myeloma S_insuff & within-plasma driver discovery in Table S62)."
            ),
        ],
    ),
    (
        "Declarations",
        [
            (
                "Ethics approval and consent to participate",
                "Not applicable. This study exclusively re-analyzed publicly available, de-identified human single-cell "
                "transcriptomic datasets collected under institutional review board approval and informed consent in "
                "their respective original publications."
            ),
            (
                "Consent for publication",
                "Not applicable. No identifiable individual person's data are contained in this manuscript."
            ),
            (
                "Availability of data and materials",
                "All 17 public human single-cell datasets organized into nine benchmark systems (ten assay cohorts) are "
                "openly available via GEO, ArrayExpress/BioStudies, and CZ CELLxGENE Discover (GSE164378 [10x 3' "
                "reference and 10x 5' vaccination of volunteers P1–P8], GSE194122, GSE155673, GSE150728, GSE117156, "
                "GSE161918, CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b [Binvignat et al. RA blood], "
                "E-MTAB-10026, and the nine human IVDD cohorts GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, "
                "GSE160756, GSE244889, GSE230809, and GSE153066; input SHA256 hashes in Supplementary Table S45). "
                "The unified openkit-sc v2.3.0 Python package (MIT license; core composite SHA256 = 0cd3c096...), CLI "
                "tools, all 62 Supplementary Tables (Additional file 2), real-data BMMC Fold A fixture, compact "
                "sufficient-statistics fixtures for E-MTAB-10026, Wilk, and BMMC, pre-locked protocols, standalone "
                "verification scripts, claims-to-table traceability matrix, and verification entry point "
                "(bash reproduce_final_independent_verify.sh) are openly available at "
                "https://github.com/babarose2023/openkit-sc and archived at Zenodo "
                "(Concept DOI https://doi.org/10.5281/zenodo.24688733)."
            ),
            (
                "Competing interests",
                "The authors declare that they have no competing interests."
            ),
            (
                "Funding",
                "This study received no external funding."
            ),
            (
                "Authors' contributions",
                "JZ conceived the study, designed the OpenKit statistical methodology, developed the openkit-sc "
                "software, performed formal benchmarking and independent validation analyses, generated the "
                "visualizations, and wrote the original manuscript draft. ZD assisted with dataset curation, validation "
                "auditing, formal analysis, and manuscript review and editing. ML contributed to clinical cohort "
                "interpretation, methodology validation, and manuscript review and editing. All authors read and "
                "approved the final manuscript."
            ),
            (
                "Acknowledgements",
                "We gratefully acknowledge the institutional and computational support provided by the Department of "
                "Orthopedics, Huashan Hospital, Fudan University, and Shenzhen University Medical School. We also thank "
                "the authors and consortium teams who made all human single-cell and CITE-seq reference and clinical "
                "datasets openly available for secondary methodological benchmarking."
            ),
        ],
    ),
]

# Compact, non-redundant Figure Legends: EVERY title <= 15 words & Figure + Caption <= 225 mm!
_RAW_FIGURE_LEGENDS_EN = [
    (
        "Figure 1. OpenKit architecture, S_insuff isolation rationale, empirical three-way gain, and same-model 2×2 ablations.",
        "(A) Four-stage openkit-sc pipeline (exact thresholds in Table 5): (1) annotated reference (K_ref, 1,200 HVGs) and multi-donor query cohorts (full-library CP10K, design X = [1, cond, Z]); (2) five-head spherical OOD gating (G1–G5, pooled q_ref with anchor recentering, d_cos > τ_query or max p_ens < 0.55); (3) group-blind donor-Harmony OOD subclustering (N_ood ≥ 100, ≤ 15 PCs, k_ood ≤ 4; zero cells deleted) and bilateral donor support split (S_shared: both arms ≥ 10 cells, ≥ min_group_prop, and ≥ min(2, n_arm) donors ≥ 2 cells vs S_insuff); and (4) conserved three-way attribution (≤ 1.24 × 10⁻¹⁴) with Smyth EB 1× IUT, isolating β̂_unident (S_insuff) while abstaining on specific attribution. "
        "(B) Conceptual example of a case-only emergent state (S3*, +2.0) for an S3*-exclusive marker (μ_S1 = μ_S2 = 0): forced two-way decomposition leaks unidentifiable signal (illustrative +1.0 / +1.0 split), whereas OpenKit isolates S3* inside β̂_unident for clean abstention. "
        "(C) Paired two-way (red) versus three-way (navy) emergent false calls @20% on BMMC CaseOnly_EmergentState (4 omitted-reference combinations; single-thread official baselines: open-set OpenKit 16.1% → 7.0% and Simple 1-Bin 17.7% → 12.4% reduced, whereas all five closed-set mappers remained unchanged or higher; Tables S1, S55). "
        "(D) Single-thread BMMC 16-omission same-model ablation across four 2×2 configurations plus closed mode (no OOD) (Table S43). "
        "(E) Five-seed paired Wilk Seq-Well anchor-recentering trajectories (Table S44): top, distance-gate OOD (23.1% → 1.8%) and union OOD (27.3% → 12.2%); bottom, 1-Bin FAR@10% (7.5% → 4.9%, ↓) versus Multi-Cluster FAR@10% (1.3% → 2.9%, ↑ across 5/5 seeds; dashed reference closed mode = 2.5%)."
    ),
    (
        "Figure 2. Fold-stratified omission, open-set routing, and matched-reference comparison in human bone marrow (BMMC).",
        "(A) Unseen-donor Fold A (Donors 6–9; n = 4,515) UMAP under Myeloid* + B* omission (134-ADT CLR ground truth; open circles mark live OpenKit OOD calls). "
        "(B) Row-normalized Fold A confusion matrix (%) with exact lineage counts (n = 236–1,576; cells < 4% omitted for readability): omitted B* (79%) and Myeloid* (67%, with 28% HSPC spillover) route to OOD subclusters, modeled Erythroid, HSPC, and NK retain 85%–93% diagonal fidelity, and transcriptionally convergent naive CD4/CD8 T cells (42%–43%) route to OOD_2. "
        "(C) Fold-stratified 16-omission FAR@10% across 10 reference-anchored methods (Fold A filled circles, Fold B open diamonds; † same-batch RTX 5090 GPU comparators; Tables S4–S5). "
        "(D) Fold-stratified 16-omission Risk–Coverage curves across 10%–50% coverage (Fold A solid, where OpenKit is lowest; Fold B dashed, where Harmony and scANVI OpenOOD converge slightly lower). "
        "(E) Matched 7-lineage reference comparison (10 Complete_Ref combos, zero omitted lineages; OpenKit ranks #1 at 5.07% ahead of scANVI OpenOOD 5.43%, official SingleR 0.5.0 11.00%, and official CellTypist 1.7.1 11.50%) on the identical FAR@10% scale and 10-method ordering."
    ),
    (
        "Figure 3. Cross-platform OOD gate comparison, five-transition audit, specificity, and paired jackknife forests.",
        "(A) 2×2 shared-UMAP comparison on Wilk Seq-Well PBMC mapped from the 10x 3' reference (columns: uncalibrated RefPCA-Uncal vs OpenKit; rows: Distance Gate vs Union OOD; stratified 18,344-cell display cache preserving 100% of rare/unmodeled cells, full-cohort 44,721-cell rates in titles; OpenKit Union separates distance-gated modeled cells [navy, n = 149], confidence-only modeled cells [sky blue, n = 1,191], and unmodeled lineages [orange]). "
        "(B) Five-transition dual-metric audit plotting distance-gate OOD (solid) and all-query union OOD (open; *external cohorts; Vacc. 5' RefPCA Union N/A; Table S6). "
        "(C) Wilk per-lineage OpenKit OOD enrichment placing all four unmodeled lineages top-4 (21.2%–62.4% recall; Table S7). "
        "(D) Side-by-side leave-one-donor-out ΔFAR forests at 10% (left, navy) and 20% (right, orange) coverage across Wilk (n = 13) and GSE155673 (n = 12); open arrowheads (←/→) denote clipped bounds with exact unbounded normal-approximation brackets printed inline (full intervals in Table 2)."
    ),
    (
        "Figure 4. External jackknife audit, orthogonal 39-ADT benchmark, and Liu 46-donor COVID-19 attribution.",
        "(A) Full-width paired ΔAURC 95% CI forest across three pre-locked retrospective external cohorts (MARS-seq 66d, Liu 46d, RA 36d; symmetric per-block re-runs incl. official CellTypist 1.7.1) and blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; CanonicalGate and CrossSite; †GPU scANVI/scAdam upstream predictions fixed from full cohort, Proposition 2 recomputed per block; Tables S37–S39, S47): retrospective CIs cross zero while E-MTAB CanonicalGate vs scAdam OpenOOD (+0.0080 [+0.0009, +0.0151]) and scAdam 1-Bin (+0.0423 [+0.0045, +0.0801], red) lie strictly above zero (full 192-ADT & S_insuff audits in Figs. S5–S6; min_group_prop = 0.005 sensitivity in Table S57). "
        "(B) Orthogonal GSE155673 Pure 39-ADT zero-RNA MarkerExcluded benchmark comparing multi-lineage omission (colored bars; scANVI OpenOOD 13.0%, OpenKit 18.7%) against coarse 8-gate natural truth lacking CD41/CD235a (gray bars). "
        "(C) Liu 46d (~COVID + age + sex) nominal BH FDR ≤ 0.05 empirical FAR vs recall frontier across all 15 labeled methods including GPU scPoli (OpenKit achieves the lowest empirical FAR at 10.7% vs 24.8% Whole-cohort PB). "
        "(D) Liu 46d reference attribution quadrant confirming 752 within-state DE genes (navy; 842 total calls), preventing 238/328 (72.6%) Whole-cohort PB false calls (orange), and correctly excluding 8/8 composition-dominant genes (red diamonds)."
    ),
    (
        "Figure 5. Clinical stress test in nine-cohort human intervertebral disc degeneration (374,508 cells, 54 donors).",
        "(A) Seven-cohort multi-compartment human IVD discovery atlas UMAP (253,686 QC cells: 183,344 NP, 33,366 AF, 36,976 CEP across eight states). "
        "(B) Two-part endothelial audit (Table S35): top, grouped raw PECAM1⁺ versus endothelial-specific* (PECAM1⁺ & [CDH5|VWF|CLDN5]⁺ & PTPRC⁻) percentages (60.3% of GSE153066 PECAM1⁺ cells are PTPRC⁺ or CD68⁺ myeloid/leukocytes vs 0.22%–0.28% true endothelial markers); bottom, separate Y-axis plots for donor-equal mean uncentered closed transfer in GSE230809 (88.1% across 11 donors, left) and pooled cell-level OpenKit closed (8.2% GSE230809; 0.52% GSE153066) versus open-set modes (1.15% GSE230809; 0.43% GSE153066, right; *union OOD% in parentheses). "
        "(C) Pre-locked SHA256 external replication boundary on GSE230809 (primary 95% CIs cross 0 below +0.10; Sens. 1–2 point estimates only; Table S31). "
        "(D) Exact donor age distributions showing a 10-year zero-overlap gap in GSE230809 (left; Table S36) and ~Deg + Age Proposition 2 confounding instability (right: 804 → 449 nominal p_dom < 0.05 genes; 0 FDR ≤ 0.05). "
        "(E) Illustrative ~Deg + Age + Sex Proposition 2 conservation check (dimensionless s_pool-scaled β̂) for top nominal genes in GSE153066 (p_dom = 0.015–0.020; all BH FDR = 1.00, strictly non-significant)."
    ),
    (
        "Figure 6. Sparse paired control, nine-regime Pareto frontier, CPU scaling, and deployment workflow.",
        "(A) Cross-chemistry paired longitudinal vaccination control (GSE164378 5' 54-ADT, same 8 Hao volunteers P1–P8, N_TruePos = 85/3,000): top status strip separates nominal BH FDR ≤ 0.10 zero-call methods (0 calls, empirical FAR N/A; conservation 1.85 × 10⁻¹⁵) from the 0% FAR baseline below; dashed teal line marks the 71.7% forced top-10% lower bound, whereas Whole-cohort PB makes 44 calls at 63.6% empirical FAR (Table S24). "
        "(B) Nine-regime mean FAR@10% versus mean AURC Pareto frontier across 15 methods (Whole-cohort PB off-scale at 39.5%, 0.564; inset dual-reports nine-regime mean 12.48% [#1] / 0.3934 alongside equal-weighted six-independent-cohort mean 9.46% CPU #1 / 0.3474 [#1 overall]; Table 3; Figs. S1A, S2). "
        "(C) Post-fit linear O(N) CPU scaling (5k–80k query cells in 4.69 s; 0.59 s/10k) with one-time reference-fit cost inset (10k Liu: 9.36 s; 15.9k Hao: 14.95 s; Table 4; Tables S41–S42). "
        "(D) Practical deployment workflow (openkit_decompose_anndata): select closed mode (2A, enable_ood = False) on >92%-covered references or default open-set spherical gating and multi-cluster substate discovery (2B, enable_ood = True) under omitted lineages or platform shifts—with min_group_prop = 0.005 recommended for large cohorts (n_arm ≥ 20)—before entering the unified three-way engine (OLS/WLS ≤ 1.24 × 10⁻¹⁴; optional Stage-1 conservation gate for Stage-2 count DE) and three attribution outcomes."
    ),
    (
        "Figure 7. OpenKit-Gated Two-Stage count DE resolves NB trap leakage and drives natural myeloma discovery.",
        "(A) Non-circular Gamma–Poisson NB count benchmark (3 replicates × 1,500 genes × 32 donors; strictly correlation-valid Liu–Xie Cauchy ACAT omnibus across all stratified official comparators; Table S59): empirical FDP (bars) and lineage-exclusive trap-marker FPR (diamonds/triangles/squares) across two omitted lineages (navy), single-arm emergent S_insuff (amber), and omitted-lineage single-lineage DE (violet, 150 CD4_T + 150 B_Cell genes only). Official SingleR/CellTypist + PyDESeq2/edgeR/limma ACAT collapse to 37%–64% FDP (43%–100% trap FPR) and ungated S_shared edgeR leaks 25%–33% FDP (43%–52% trap FPR), whereas OpenKit 3-Way and OpenKit-Gated Two-Stage hold 0.00% trap FPR on pan-DE and 0.24% on single-lineage DE. "
        "(B) Recall–FDP Pareto frontier averaging pan-DE omitted-lineage and single-arm NB regimes; inset summarizes CompleteRef Gated PyDESeq2 (4.06% FDP, 91.9% recall), Single-Lineage DE (Omit-2: OpenKit 3-Way 0.0% → Gated PyDESeq2 41.8% recall at 17.6% FDP / 0.24% trap FPR), and Pure-Null calibration (0.00 and 0.33 calls/1,500 genes). "
        "(C) Unified canonical 3,000-gene E-MTAB-10026 sentinel audit comparing Ungated ACAT (gray) versus OpenKit-Gated Two-Stage edgeR (teal/amber/crimson; Table S61): recovers 7/7 monocyte ISGs (FDR 3.1 × 10⁻⁷ to 8.6 × 10⁻⁶) and 3/3 S100 alarmins, blocks 6/6 pure-composition traps (4/6 falsely called by ungated ACAT) and mixed markers (TPM4, VCAN, CD14) to FDR = 1.00, and reports BOTH unmodeled MAIT markers (NCR3 blocked at R_within = 0.34 vs KLRB1 passing gate at R_within = 0.72, FDR = 1.04 × 10⁻⁴ due to concomitant lymphocyte within-state downregulation); yellow inset confirms platelet-independent monocyte TPM4 upregulation in ultra-pure platelet-depleted 192-ADT CD14_Mono (16,792 cells, 49 donors; log2FC = +1.05, FDR = 3.35 × 10⁻⁸). "
        "(D) Natural zero-deletion 66-donor human multiple myeloma audit (GSE117156, 54,753 cells, 55 MM vs 11 controls, 2 natural S_insuff states; Table S62): top, all six pipelines including CellTypist+edgeR (99.8% recall, 1/22 traps) alongside OpenKit 3-Way (sole 0/22 traps at 52.9% recall) and OpenKit-Gated edgeR (69.7% recall, 4/22 traps); bottom, top discovered within-plasma proteostasis/proteasome/OXPHOS drivers (all gated FDR ≤ 2 × 10⁻⁵, including RPS19 rescued from Stage-1 FDR = 0.208 → 6.9 × 10⁻⁷)."
    ),
]

# Deterministic monotonic 1 -> 86 citation numbering in exact reading order!
_READING_STREAM_EN = (
    [p for _, blocks in _RAW_SECTIONS_EN for _, p in blocks]
    + [
        s
        for k in ["Table_1", "Table_2", "Table_3", "Table_4", "Table_5"]
        for s in (
            [_RAW_TABLES_EN[k]["title"]]
            + _RAW_TABLES_EN[k]["headers"]
            + [c for r in _RAW_TABLES_EN[k]["rows"] for c in r]
            + [_RAW_TABLES_EN[k]["footnote"]]
        )
    ]
    + [s for t, b in _RAW_FIGURE_LEGENDS_EN for s in (t, b)]
)

CITATION_ORDER, REFERENCES_EN = build_citation_order(_READING_STREAM_EN)
SECTIONS_EN = resolve_sections(_RAW_SECTIONS_EN, CITATION_ORDER)
TABLES_EN = resolve_tables(_RAW_TABLES_EN, CITATION_ORDER)
FIGURE_LEGENDS_EN = resolve_legends(_RAW_FIGURE_LEGENDS_EN, CITATION_ORDER)
