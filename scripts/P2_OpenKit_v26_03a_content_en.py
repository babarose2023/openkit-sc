#!/usr/bin/env python3
"""
P2_OpenKit_v26_03a_content_en.py
Complete, frozen-code-verified and Excel-audited *Genome Biology* Method English
manuscript content for OpenKit (openkit-sc).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_en() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified S_insuff independent 4-method validation paragraphs."""
    p_m = _V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv"
    p_j = _V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv"
    p_r = _V17 / "V25_Sinsuff_3Way_vs_2Way_RNATransfer_Check.tsv"
    p_s = _V17 / "V26_Sinsuff_SentinelGenes_Audit.tsv"
    p_b = _V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv"
    dm = pd.read_csv(p_m, sep="\t")
    dma = dm[dm["GeneSet"] == "AllExpressed"].set_index(["Scenario", "Method"])
    dj = pd.read_csv(p_j, sep="\t").set_index(["Scenario", "Comparator"])
    dr = pd.read_csv(p_r, sep="\t")
    ds = pd.read_csv(p_s, sep="\t")
    db = pd.read_csv(p_b, sep="\t").groupby(["Label_Source", "Method"])[
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "Indep_WTop20"]
    ].mean()

    def pct(sc, m, col):
        return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"

    def jci(sc, comp, c_pt, c_lo, c_hi):
        r = dj.loc[(sc, comp)]
        return f"{float(r[c_pt]):+.1f} pp [{float(r[c_lo]):+.1f}, {float(r[c_hi]):+.1f}]"

    r_cd14 = dr[dr["Scenario"] == "Ctrl_Asym_CD14_Mono_0Hlt"]
    max_sins_rna = int(r_cd14["N_Sinsuff_Triggered"].max())
    ok_rna_u20 = float(r_cd14[r_cd14["RNA_Architecture"] == "OpenKit_v2_RNA"]["TwoWay_Unident_FC_Cov20"].iloc[0]) * 100.0
    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())

    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    p1 = (
        "Because the 12-state E-MTAB-10026 panel contained 0 single-arm S_insuff states, we executed a dedicated "
        "independent validation comparing OpenKit Three-Way against three matched two-way baselines—classical Forced "
        "Two-Way (2W_Forced), an abstention-capable Drop-and-Renormalize baseline (2W_DropReNorm, which removes "
        "S_insuff cells and renormalizes shared-state proportions), and an abstaining Shared-Only Two-Term IUT "
        "baseline (2W_Shared2IUT, which masks S_insuff without including Y_d^unident inside Berger's IUT)—holding "
        "cell labels W, covariate design X, and the frozen Smyth EB-IUT scoring transform identical (Methods; "
        "Supplementary Note S6; Fig. S6; Supplementary Tables S51–S55). Pure within-state recall was computed "
        "strictly on true Within-State genes (PureWithin_Rec20 in the joint top 20% and PureWithin_WTop20 ranked by "
        "score_dom_within, separated from combined Comp+Within Power_cov20), corroborated by an independent "
        "non-circular stratified per-state donor-OLS ground truth (Indep_WTop20, using no OpenKit three-way "
        "formula), with zero-positive scenarios (N_Unident = 0) strictly marked not estimable (N/E) rather than "
        "zero error. First, on BMMC CaseOnly_EmergentState (4 outer-fold omission regimes; Table S55; Fig. S6A–B), "
        "OpenKit Three-Way cut unidentifiable false calls at 20% coverage roughly in half against all three two-way "
        f"baselines under end-to-end RNA transfer ({bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% 2W_Forced, "
        f"{bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% 2W_DropReNorm, and "
        f"{bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% 2W_Shared2IUT → "
        f"{bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}% OpenKit Three-Way; FAR@10% "
        f"{bm_r.loc['2W_Forced','FAR10']*100:.1f}% / {bm_r.loc['2W_DropReNorm','FAR10']*100:.1f}% / "
        f"{bm_r.loc['2W_Shared2IUT','FAR10']*100:.1f}% → {bm_r.loc['OpenKit_3Way','FAR10']*100:.1f}%; "
        f"PureWithin_WTop20 {bm_r.loc['OpenKit_3Way','PureWithin_WTop20']*100:.1f}%; Indep_WTop20 "
        f"{bm_r.loc['OpenKit_3Way','Indep_WTop20']*100:.1f}% vs {bm_r.loc['2W_Shared2IUT','Indep_WTop20']*100:.1f}%–"
        f"{bm_r.loc['2W_DropReNorm','Indep_WTop20']*100:.1f}%) and eliminated them to "
        f"{bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}% under exact 134-ADT labels (vs "
        f"{bm_a.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / {bm_a.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_a.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}%; Indep_WTop20 "
        f"{bm_a.loc['OpenKit_3Way','Indep_WTop20']*100:.1f}%). Second, in natural zero-deletion blood cohorts "
        "(no cells or donors deleted), N_Unident = 0 under the reference rule across all three natural regimes, so "
        "unidentifiable error is strictly N/E; nevertheless, on E-MTAB-10026 pure-antibody CD14_Mono_CD169hi "
        "(2,107 COVID vs 8 Healthy cells; noting that CD169hi represents a continuous interferon-activated substate "
        "rather than a discrete developmental lineage), OpenKit Three-Way directionally lowered FAR@10% "
        f"({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','FAR10')} in 2W_Forced and 2W_DropReNorm → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','FAR10')}, 21/21 block wins, symmetric 95% CI "
        f"{jci('EMTAB_Pure192ADT_CD169hi','2W_Forced','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}), improved "
        f"PureWithin_WTop20 ({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_WTop20')} / "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_WTop20')}, 21/21 wins) and independent "
        f"Indep_WTop20 ({pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','Indep_WTop20')}, 21/21 wins; N = 371), and raised "
        f"nominal BH FDR ≤ 0.05 recall over 2W_Forced ({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_FDR05')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_FDR05')}; rescuing ISG15, MX1, and OAS1: "
        f"{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}, while 2W_DropReNorm reached "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','PureWithin_FDR05')}; Table S54), with near-zero "
        "differences versus 2W_Shared2IUT (ΔPureWithin_WTop20 = "
        f"{jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"ΔPureWithin_FDR05 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WiFDR05_pp','CI95_WiFDR05_Lo','CI95_WiFDR05_Hi')}) "
        "because N_Unident = 0. Untouched clinical 51-state clustering (9 natural S_insuff states; FAR@10% 51.7% → "
        f"40.3%, PureWithin_WTop20 66.8% / 65.7% → 74.2%, vs 2W_Shared2IUT "
        f"{jci('EMTAB_Clinical_FullClustering','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        "nominal BH FDR ≤ 0.05 recall contracting from 53.7% [2W_Forced] and 51.9% [2W_DropReNorm] to 35.6% [vs "
        "39.6% in 2W_Shared2IUT]) and Wilk Activated Granulocyte (200 vs 6 cells; PureWithin_WTop20 unchanged at "
        f"98.4%, vs 2W_Shared2IUT {jci('Wilk_Natural_ActivatedGranulocyte','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}) "
        "confirmed that OpenKit Three-Way and 2W_Shared2IUT closely agree when N_Unident = 0."
    )

    p2 = (
        "Third, across all four controlled pure-antibody asymmetric-support lineages on E-MTAB-10026 (0-Healthy and "
        "1-Healthy boundaries; Fig. S6A–D; Tables S51–S52), OpenKit Three-Way matched 2W_Shared2IUT on within-state "
        "ranking while outperforming both 2W_Forced and abstaining 2W_DropReNorm under strictly symmetric 21-block "
        "jackknives: (1) Platelet_CD41 (N_Unident = 0, unidentifiable rate N/E; FAR@10% "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_Forced','FAR10')} / "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_DropReNorm','FAR10')} → "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','OpenKit_3Way','FAR10')}; PureWithin_WTop20 "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_Forced','PureWithin_WTop20')} / "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','OpenKit_3Way','PureWithin_WTop20')}; Indep_WTop20 "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','OpenKit_3Way','Indep_WTop20')}; nominal FDR ≤ 0.05 recall "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_Forced','PureWithin_FDR05')} / "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','2W_DropReNorm','PureWithin_FDR05')} → "
        f"{pct('Ctrl_Asym_Platelet_CD41_0Hlt','OpenKit_3Way','PureWithin_FDR05')}); "
        f"(2) Plasmablast (N_Unident = 5; PureWithin_WTop20 "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','OpenKit_3Way','PureWithin_WTop20')}, "
        f"{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"vs 2W_Shared2IUT {jci('Ctrl_Asym_Plasmablast_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        f"Indep_WTop20 {pct('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','OpenKit_3Way','Indep_WTop20')}; FAR@10% 32.7% → 17.3%, "
        f"{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}); "
        f"(3) RBC_CD235ab (N_Unident = 2; PureWithin_WTop20 62.2% → 83.5%, "
        f"{jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"vs 2W_Shared2IUT {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        f"FAR@10% 28.3% → 5.7%, {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}; "
        "2W_DropReNorm falsely called 1/2 unidentifiable genes at nominal FDR ≤ 0.05 vs 0/2 for OpenKit); and "
        "(4) CD14_Mono (N_Unident = 716; an internal same-estimand consistency boundary under fixed 192-ADT labels "
        "where OpenKit Three-Way adds decisive gains over 2W_Shared2IUT by eliminating Unident_FC@20% from 23.3% "
        "2W_Forced, 19.2% 2W_DropReNorm, and 14.3% 2W_Shared2IUT down to 0.0%, Δ vs 2W_Shared2IUT = "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}, "
        "21/21 wins, while restoring exact total conservation [vs max error 0.84 in 2W_Shared2IUT]; PureWithin_WTop20 "
        "52.3% 2W_DropReNorm → 100.0%, "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"vs 2W_Shared2IUT {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        "independent Indep_WTop20 30.7% → 40.3% vs 2W_DropReNorm "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_IndepWTop20_pp','CI95_IndepWTop20_Lo','CI95_IndepWTop20_Hi')}, "
        "21/21 wins, while trailing 2W_Shared2IUT [44.9%, Δ = −4.5 pp, non-significant]; whereas 2W_DropReNorm "
        "suffered 92.3% FAR@10% and 190/716 false unidentifiable calls at nominal FDR ≤ 0.05). Three practical "
        "trade-offs bound S_insuff deployment (Fig. S6C–D; Tables S51, S53): (i) on CD14_Mono, joint-budget "
        "PureWithin_Rec20 dropped (60.5% / 52.3% → 29.1%) because 436 true Composition genes occupied joint top-20% "
        "slots while pure within-state ranking WTop20 reached 100.0%; (ii) on high-variance single-arm compartments, "
        "nominal BH FDR ≤ 0.05 recall contracted markedly (Plasmablast 71.0% [2W_Forced] / 74.5% [2W_DropReNorm] → "
        "56.7% [vs 61.3% 2W_Shared2IUT]; RBC_CD235ab 77.0% / 72.4% → 11.9% [vs 12.8% 2W_Shared2IUT]; CD14_Mono "
        "37.2% / 81.4% → 0.0% [vs 1.2% 2W_Shared2IUT]), reflecting simplex proportion dilution of S_shared plus "
        "Y_d^unident inside Berger's IUT trading nominal FDR sensitivity for zero unidentifiable calls; and (iii) "
        "across all five frozen RNA-transfer architectures on controlled blood (Table S53), minor control-arm "
        "bleed-through (only ~0.019% misclassification across 52,500 healthy cells suffices to place ≥ 2 cells in "
        f"≥ 2 Healthy donors and ≥ 10 cells total) kept N_Sinsuff_Triggered = {max_sins_rna} (OpenKit RNA "
        f"Unident_FC@20% unchanged at {ok_rna_u20:.1f}%), highlighting that O(1) absolute support thresholds are "
        "vulnerable to trace RNA bleed-through at large control-arm scales (n_ctrl ≥ 20)."
    )

    return [
        ("Independent real-cohort validation of Three-Way (S_insuff) versus forced and abstaining Two-Way baselines", p1),
        (None, p2),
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

# Strictly <= 100 words unstructured Abstract per Genome Biology Method Guidelines (verified 97 words!)
ABSTRACT_EN = (
    "Separating cell-composition shifts from within-state transcriptional changes fails when diseased tissues "
    "harbor unmodeled states or platform shifts. OpenKit (openkit-sc) unites full-library CP10K normalization, "
    "dataset-standardized spherical out-of-distribution (OOD) gating, donor-harmonized OOD subclustering, "
    "explicit isolation of single-arm states (S_insuff), and an exact covariate-adjusted three-way identity "
    "(≤1.24×10⁻¹⁴). Across 1,279,832 cells (340 donors, nine human benchmark systems), OpenKit achieves the "
    "lowest reference-anchored 9-regime false attribution rate (12.48%), cuts bone marrow omission error from "
    "24.6% (1-Bin) to 0.31% (0.9% multithreaded), halves emergent-state RNA false calls (13.6%→6.8%), "
    "eliminates fixed-ADT CD14-monocyte leakage (23.3%→0.0%, trading nominal FDR recall), and defines "
    "high-coverage boundaries in 33s CPU."
)

# Tables strictly ordered 1 -> 2 -> 3 -> 4 -> 5 matching first mention in manuscript text!
TABLES_EN = {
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
            ["RA Autoimmune Blood (CELLxGENE)*", "Retrospective 3 (Locked)", "10x 3' v3 multi-batch", "108,717", "36", "Author PBMC + Mono/B omit", "~RA+Sex+Stage+Batch"],
            ["Vaccination 5' 54-ADT (GSE164378)§", "Cross-Chem Sparse Ctrl", "10x 5' + 54-ADT", "49,147", "8×2§", "Pure 54-ADT zero-RNA (85 TP)", "~Day2 + Donor"],
            ["Stephenson 192-ADT (E-MTAB-10026)†", "Blinded External (Locked)", "10x 5' + 192-ADT", "214,362", "96", "192-ADT CanGate & CrossSite + S_insuff", "~COVID+Site+Sex+Age"],
            ["Human Spine IVDD (9 cohorts)‖", "Clinical Stress Test", "10x 3' scRNA / snRNA", "374,508", "54", "Locked GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["Total Audited Inventory", "9 systems / 10 assay cohorts", "4 platforms (+snRNA)", "1,279,832", "340§", "4 Pure-ADT + 3 Retro + Spine", "Exact Theorem 2"],
        ],
        "footnote": "§Donor deduplication: Row 1 (10x 3' reference) and Row 8 (10x 5' Day 0/Day 2 vaccination) derive from Hao et al. GSE164378 [23] profiling the identical eight volunteers (P1–P8); summing ten cohort rows gives 348 donor-cohort entries minus 8 overlapping volunteers = 340 unique human donors across 17 public datasets organized into nine human benchmark systems (ten assay cohorts; Spine = 7 discovery + 2 external studies, 54 distinct donors). *Pre-locked retrospective external validation cohorts untouched during OpenKit hyperparameter design (Row 7: Binvignat et al. [57], CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b). †Timestamp-locked blinded external validation cohort (blinded external protocol SHA256 = ffca4b46..., independent S_insuff protocol SHA256 = 1a6f46ab...; Cambridge + Newcastle 96 ADT+ baseline donors, ≤2,500 cells/donor; GSE228597 excluded prior to modeling due to 100% case–batch collinearity). Protocol §3 named CrossSite primary whereas §5 named CanonicalGate (pure antibody rule, zero author labels; 68.55% cell concordance); both are reported side-by-side. ‖Spine IVDD comprises 10x 3' whole-cell scRNA-seq surgical discovery cohorts (GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889), external surgical scRNA-seq (GSE153066), and cadaveric nucleus pulposus (GSE230809; 10x 3' nuclei/whole-cell dissociation, Methods). Input SHA256 hashes are archived in Supplementary Table S45 (Additional file 2)."
    },
    "Table_2": {
        "title": "Table 2. Paired-donor and delete-group jackknife contrasts at 10% and 20% coverage (negative values favor OpenKit; symmetric per-block re-runs except fixed-upstream rows§).",
        "headers": ["Cohort / Regime (Resampling)", "Comparator", "ΔFAR@10% (95% CI, pp)", "ΔFAR@20% (95% CI, pp)", "ΔAURC (95% CI)", "Win Subsets (AURC)"],
        "rows": [
            ["Wilk Seq-Well 13d (LOO-13)", "Harmony 3-Way", "−7.00 [−36.25, +22.25]", "−9.00 [−57.59, +39.59]", "−0.0495 [−0.3074, +0.2084]", "12/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "Scanpy 3-Way§", "−8.67 [−31.22, +13.88]", "−9.50 [−54.71, +35.71]", "−0.0583 [−0.2830, +0.1664]", "12/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "CellTypist 3-Way", "−3.67 [−17.61, +10.27]", "−4.66 [−23.71, +14.39]", "−0.0253 [−0.1085, +0.0579]", "13/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "scPoli OpenOOD§", "−3.00 [−23.22, +17.22]", "−5.83 [−41.39, +29.73]", "−0.0240 [−0.1970, +0.1490]", "11/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "Whole-cohort PB", "−49.67 [−127.52, +28.18]", "−40.83 [−119.01, +37.35]", "−0.2599 [−0.7720, +0.2522]", "13/13"],
            ["GSE155673 12d (LOO-12)", "Harmony 3-Way", "−15.33 [−112.22, +81.56]", "−14.33 [−100.01, +71.35]", "−0.1134 [−0.6369, +0.4101]", "9/12"],
            ["GSE155673 12d (LOO-12)", "CellTypist 3-Way", "−13.67 [−79.89, +52.55]", "−14.67 [−69.09, +39.75]", "−0.1156 [−0.4221, +0.1909]", "12/12"],
            ["GSE155673 12d (LOO-12)", "scPoli OpenOOD§", "−16.33 [−54.90, +22.24]", "−18.17 [−46.88, +10.54]", "−0.1072 [−0.2454, +0.0310]", "12/12"],
            ["GSE155673 12d (LOO-12)", "scANVI OpenOOD§", "+6.67 [−8.45, +21.79]", "+5.17 [−5.14, +15.48]", "+0.0220 [−0.0238, +0.0678]", "1/12"],
            ["MARS-seq 66d* (22×3d blk)", "Harmony 3-Way", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0017 [−0.0385, +0.0351]", "15/22"],
            ["MARS-seq 66d* (22×3d blk)", "CellTypist 3-Way†", "0.00 [−12.21, +12.21]", "0.00 [−12.47, +12.47]", "−0.0267 [−0.2234, +0.1700]", "19/22"],
            ["Liu COVID 46d* (23×2d blk)", "Harmony 3-Way", "0.00 [−3.12, +3.12]", "−1.16 [−6.91, +4.59]", "−0.0056 [−0.0231, +0.0119]", "19/23"],
            ["Liu COVID 46d* (23×2d blk)", "CellTypist 3-Way†", "−1.00 [−8.09, +6.09]", "−2.16 [−16.87, +12.55]", "−0.0197 [−0.1119, +0.0725]", "17/23"],
            ["RA Blood 36d* (18×2d blk)", "Harmony 3-Way", "−0.33 [−21.18, +20.52]", "−3.83 [−15.85, +8.19]", "−0.0092 [−0.0453, +0.0269]", "17/18"],
            ["RA Blood 36d* (18×2d blk)", "CellTypist 3-Way†", "+1.67 [−15.26, +18.60]", "−3.00 [−16.69, +10.69]", "−0.0028 [−0.0336, +0.0280]", "15/18"],
            ["Pure 39-ADT Omit (LOO-12)", "Harmony 3-Way", "−7.39 [−46.35, +31.57]", "+0.18 [−28.53, +28.89]", "−0.0066 [−0.1495, +0.1363]", "10/12"],
            ["Pure 39-ADT Omit (LOO-12)", "scPoli OpenOOD§", "−5.28 [−43.55, +32.99]", "−2.82 [−18.61, +12.97]", "−0.0111 [−0.0918, +0.0696]", "10/12"],
            ["Pure 39-ADT Omit (LOO-12)", "scANVI OpenOOD§", "+3.52 [−47.99, +55.03]", "+10.39 [−30.58, +51.36]", "+0.0466 [−0.1498, +0.2430]", "1/12"],
            ["E-MTAB CanGate‡ (pure Ab)", "scANVI OpenOOD§", "+1.33 [−4.55, +7.21]", "+1.00 [−3.68, +5.68]", "+0.0089 [−0.0065, +0.0243]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "scAdam OpenOOD§", "+2.00 [−8.03, +12.03]", "+1.84 [−3.63, +7.31]", "+0.0080 [+0.0009, +0.0151]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "scAdam 1-Bin§", "+7.33 [−3.33, +17.99]", "+6.00 [−2.16, +14.16]", "+0.0423 [+0.0045, +0.0801]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "OpenKit 1-Bin", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Harmony 3-Way", "+5.33 [−8.30, +18.96]", "+5.67 [−7.68, +19.02]", "+0.0306 [−0.0314, +0.0926]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Whole-cohort PB", "+11.33 [−7.06, +29.72]", "+8.34 [−4.00, +20.68]", "+0.0526 [−0.0162, +0.1214]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scANVI OpenOOD§", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam OpenOOD§", "+2.00 [−7.15, +11.15]", "+1.50 [−2.88, +5.88]", "+0.0016 [−0.0062, +0.0094]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam 1-Bin§", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "OpenKit 1-Bin", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "Whole-cohort PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "Unbounded normal-approximation jackknife 95% CIs (point ± 1.96 × SE_jack) are reported verbatim; on small n = 12–13 cohorts (Wilk, GSE155673), non-smooth top-k rank fluctuations can produce unbounded normal-approximation intervals extending past ±100 pp. *Pre-locked retrospective external cohorts evaluated via stratified delete-group jackknife (22×3d MARS-seq 66d, 23×2d Liu 46d, 18×2d RA 36d). †In all three retrospective external cohorts, OpenKit, Harmony, and CellTypist (majority_voting=True) were re-run from scratch inside every block (Tables S37–S39). ‡Timestamp-locked blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; Tables S46–S47): both CanonicalGate (pure antibody rule, protocol §5) and CrossSite (192-ADT classifier trained on author cluster labels, protocol §3; 68.55% cell concordance) are reported; all ΔFAR@10% intervals vs strong baselines cross the ±2 pp equivalence band, while CanonicalGate ΔAURC intervals vs scAdam 1-Bin and scAdam OpenOOD lie strictly above zero under fixed-upstream GPU resampling. §Fixed-upstream comparators (GPU scANVI, scPoli, scAdam across all cohorts, plus cell-wise Scanpy in LOO-13) sliced full-cohort cell predictions with Theorem 2 recomputed per block/subset, whereas OpenKit, OpenKit 1-Bin, OpenKit Closed, Harmony, and CellTypist (where shown) re-ran query transfer and clustering per block."
    },
    "Table_3": {
        "title": "Table 3. Unified nine-regime zero-NaN master benchmark across all 16 harmonized methods (ranked by nine-regime mean FAR@10%).",
        "headers": ["Method", "Arch.", "Mean FAR@10%", "Mean FAR@20%", "Mean AURC", "BMMC Omit16 (FAR@10%)", "BMMC Comp10 (FAR@10%)", "Wilk SeqWell (FAR@10%)", "GSE155673 12d (FAR@10%)", "Liu 46d (AURC)", "RA Nat (AURC)"],
        "rows": [
            ["OpenKit", "Open 3-Way CPU", "12.48%", "21.18%", "0.3952", "0.9%", "7.5%", "2.3%", "15.0%", "0.2788", "0.5639"],
            ["kNN Nbhd DE", "Ref-free kNN", "12.66%", "20.80%", "0.3920", "0.4%", "7.0%", "4.0%", "17.0%", "0.2879", "0.5920"],
            ["scANVI OpenOOD", "GPU Deep Open", "13.06%", "22.46%", "0.4016", "2.9%", "5.4%", "3.0%", "8.3%", "0.2775", "0.5756"],
            ["scANVI 1-Bin", "GPU Deep 1-Bin", "14.09%", "23.33%", "0.4076", "7.5%", "5.4%", "3.7%", "11.3%", "0.2787", "0.5760"],
            ["scPoli Closed", "GPU Deep Closed", "14.59%", "24.28%", "0.4157", "5.3%", "7.6%", "1.0%", "20.0%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU Deep 1-Bin", "15.14%", "24.37%", "0.4209", "6.6%", "8.1%", "19.7%", "8.3%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU Deep Open", "15.79%", "25.38%", "0.4234", "3.6%", "7.5%", "5.3%", "31.3%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "1-Bin Unknown", "15.87%", "25.24%", "0.4237", "24.4%", "8.3%", "4.3%", "11.0%", "0.2743", "0.5715"],
            ["Harmony 3-Way", "Closed 3-Way", "16.26%", "25.81%", "0.4241", "4.5%", "8.0%", "9.3%", "30.3%", "0.2844", "0.5731"],
            ["CellTypist 3-Way", "Closed 3-Way", "16.68%", "26.80%", "0.4348", "14.1%", "10.2%", "6.0%", "28.7%", "0.2985", "0.5667"],
            ["Hard LogReg", "Closed 3-Way", "17.71%", "27.42%", "0.4346", "15.1%", "8.8%", "2.7%", "31.0%", "0.2731", "0.5729"],
            ["SingleR 3-Way", "Closed 3-Way", "18.61%", "28.35%", "0.4420", "15.0%", "4.4%", "6.7%", "38.7%", "0.2775", "0.5671"],
            ["scANVI Closed", "GPU Deep Closed", "18.91%", "28.24%", "0.4370", "14.5%", "8.8%", "3.0%", "37.3%", "0.2749", "0.5746"],
            ["Scanpy 3-Way", "Closed 3-Way", "19.26%", "28.56%", "0.4394", "13.4%", "11.4%", "11.0%", "30.0%", "0.2734", "0.5765"],
            ["RefPCA-Uncal", "Uncal Ref-PCA", "20.55%", "28.52%", "0.4358", "11.2%", "9.4%", "10.3%", "10.7%", "0.3041", "0.6317"],
            ["Whole-cohort PB", "Total Contrast", "39.28%", "46.25%", "0.5630", "69.5%", "68.7%", "52.0%", "49.3%", "0.2876", "0.5790"],
        ],
        "footnote": "All 16 methods share identical full-library CP10K inputs, identical donor matrices, and (for all 14 state-anchored methods) the exact Theorem 2 three-way EB-IUT backend. 'Whole-cohort PB' denotes unstratified whole-cohort pseudobulk DE treated as a bulk-level reference bound; 'RefPCA-Uncal' denotes the uncalibrated reference-PCA ablation baseline (Methods). Means average across all nine high-signal regimes: (1) BMMC_Omit16, (2) BMMC_Comp10, (3) BMMC_Emerg4, (4) GSE155673_12d, (5) Wilk_SeqWell_13d, (6) MARSseq_66d, (7) Liu_5P_46d, (8) RA_Natural_36d, and (9) RA_Omit_36d (complete 16×10 matrices in Supplementary Tables S32–S34 and Figs. S1A, S2); sparse-signal GSE164378 (N_TruePos = 85/3,000) is reported separately in Fig. 6A and Table S24."
    },
    "Table_4": {
        "title": "Table 4. CPU runtime breakdown (one-time reference fitting vs post-fit query scaling), Theorem 2 conservation, and practical method selection guide.",
        "headers": ["Benchmark / Operational Stage", "Scale / Design", "Wall Time / Conservation Error", "Operational Interpretation & Boundary"],
        "rows": [
            ["One-Time Reference Model Fit", "10,000 Liu cells × 1,200 HVGs", "9.36 s (once per reference)", "Reusable across unlimited query cohorts (Table S42)"],
            ["One-Time Reference Model Fit", "15,916 Hao PBMC × 1,200 HVGs", "14.95 s (once per reference)", "4-fold donor-grouped CV calibration + pooled q_ref"],
            ["Post-Fit Query: 5,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "0.352 s; β err = 5.55 × 10⁻¹⁶", "Transfer + OOD + clustering + Theorem 2 EB-IUT"],
            ["Post-Fit Query: 20,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "1.217 s; β err = 7.77 × 10⁻¹⁶", "CPU single-node (donor err = 5.77 × 10⁻¹⁵)"],
            ["Post-Fit Query: 40,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "2.322 s; β err = 8.88 × 10⁻¹⁶", "Linear O(N) scaling (0.59 s / 10k query cells)"],
            ["Post-Fit Query: 80,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "4.693 s; β err = 1.55 × 10⁻¹⁵", "Zero GPU needed (donor err = 2.22 × 10⁻¹⁴)"],
            ["Blinded 96-Donor End-to-End", "214,362 PBMCs (~COVID+Site+Sex+Age)", "32.6 s single-thread CPU (7.5 s fit)", "4.4× faster than GPU scANVI; 52.6× faster than scPoli"],
            ["Paired Longitudinal Conservation", "49.1k cells, 8×2 (~Day2+Donor)", "β err = 1.85 × 10⁻¹⁵; 0 FDR≤0.10 calls", "Sparse signal (85 TP): use FDR decision, not forced top-10%"],
            ["Spine IVDD Covariate Conservation", "GSE230809 (~Deg+Age) / GSE153066 (+Sex)", "β err = 6.99 × 10⁻¹⁵ / 1.24 × 10⁻¹⁴", "Audit covariate positivity; abstain on FDR when n ≤ 16"],
            ["Omitted Lineages / Cross-Platform", "BMMC, Seq-Well, MARS-seq, RA", "Dist OOD 0.00%–1.65% (OpenKit)", "Use OpenKit (or GPU scANVI OpenOOD on same-platform 10x)"],
            ["High-Coverage Ref / Ref-Free", "BMMC Comp10, E-MTAB >92% / No Atlas", "Comp10 7.5% / kNN 9-reg 0.3920", "Complete ref: SingleR/1-Bin/closed lower; kNN lacks named 3-way"],
        ],
        "footnote": "All CPU timings were measured single-node without GPU acceleration using frozen openkit-sc (SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29; Supplementary Tables S41–S42, S45–S46). The 7.5 s reference fit on E-MTAB-10026 vs 14.95 s on 15,916 Hao PBMCs reflects a smaller shared-gene/subsampled reference matrix in the blinded benchmark."
    },
    "Table_5": {
        "title": "Table 5. Verbatim frozen openkit-sc parameter specification, reproducibility scope, and statistical versus evaluation rules.",
        "headers": ["Module / Protocol Layer", "Frozen Code Location", "Exact Parameter / Implementation Specification", "Verification / Boundary Note"],
        "rows": [
            ["Five-Head Ensemble (G1–G5)", "transfer.py:87–245", "G1 uncentered row-L2 cosine; G2 within-dataset gene-wise (col axis=0) z-scored ([−8,8]) row-L2 cosine; G3 col-z spherical PCA L2 LogReg (C=2.0, ≤40 PCs); G4 col-z spherical PCA MLP (64,32, α=0.01, ≤80 ep); G5 ref-standardized PCA LogReg (C=0.5); G3–G5 trained on ≤15k balanced ref cells", "NLL temperature T_g via min(n_ref_d, 4) donor folds; w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["Spherical OOD Gate", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2); pooled OOD q_ref = quantile(oof_d_cos, 0.98); z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "Anchors A={max p_ens ≥ 0.70}; if |A|≥200 & recenter: τ_query = max(q_ref, m_anc + z_ref·MAD_anc); all-query union OOD: d_cos>τ_query or max p_ens<0.55"],
            ["OOD Subclustering", "pipeline.py:28–76", "Trigger min_ood_cells = 100; top min(800, G) dispersed genes; TruncatedSVD n_pc = min(15, n_ood−1, n_hvg−1); donor Harmony (8 iter)", "nc = min(4, max(1, n_ood // 200)) via MiniBatchKMeans (n_init=5, batch=2048); below 100 OOD cells K_open = K_ref"],
            ["Bilateral Support & Scaling", "inference.py:320–466", "S_shared iff both arms have total cell weight ≥ 10.0, group proportion ≥ min_group_prop, AND ≥ min(2, n_arm) donors with ≥ 2.0 cells/donor; s_pool(g) = mean_d(e_d(g)) + 0.1", "Exact donor conservation Y_d^tot = (e_d − E_0)/s_pool ≡ Y_d^shift + Y_d^within + Y_d^unident; OLS P_X = (X^T X)^+ X^T"],
            ["Statistical Dominance IUT", "inference.py:482–523", "1× strict magnitude dominance |β_within| > max(|β_shift|, |β_unident|) on paired contrasts Y_wi ± Y_sh (and Y_wi ± Y_unid)", "Smyth EB moderated-t on active genes (mean e_d > 0.05); p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) passed directly to BH-FDR (no separate outer max step)"],
            ["Benchmark Truth Labeler", "inference.py:730–745", "Evaluation margin (mag_thresh = 0.15): Comp/Within if ≥ 0.15 & > 1.5× others; Unident if ≥ 0.15 & > 1.25× others; Null if all < 0.075", "Separate 1.5×/1.25× margin on the same linear CP10K estimand (audits upstream routing fidelity; corroborated by non-circular stratified-OLS Indep_WTop20 in Fig. S6)"],
            ["Tie-Safe Risk–Coverage & Zero-Call", "inference.py:805–878", "Stable mergesort descending confidence; tied blocks replaced by exact block mean; 40-grid trapezoid AURC (5%–100% cov)", "When N_Called = 0 at nominal BH FDR ≤ 0.05/0.10, empirical FAR is reported as N/A (never plotted at 0%)"],
            ["Input Hashes & Repro Scope", "Table S45; S37–S39", "Single-thread BLAS (1/1/1/1): exact array repeatability (max |diff|=0.0 in d_cos & p_ens) on bundled BMMC Fold A; exact FAR_cov10 repeatability (max |diff|=0.0) on Wilk seed=42; 40-row S45 separates Public_Raw_Input vs Processed_Analysis_Object", "Full historical 16-method suite was not re-run under 1-thread BLAS; retrospective JKs re-run OpenKit, Harmony, and CellTypist inside every block"],
        ],
        "footnote": "All specifications were audited verbatim against frozen openkit_sc core files (transfer.py, inference.py, pipeline.py, baselines.py; sorted composite SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29) and the 10-cohort input manifest (Supplementary Table S45) archived at https://github.com/babarose2023/openkit-sc and https://doi.org/10.5281/zenodo.24688734."
    },
}

SECTIONS_EN = [
    (
        "Background",
        [
            (
                None,
                "Multi-donor single-cell RNA sequencing (scRNA-seq) enables case–control transcriptional profiling across "
                "human cohorts [1–4], yet almost every cohort study confronts a foundational inferential ambiguity: when a "
                "gene changes in whole-tissue abundance between cases and controls, does that change reflect intrinsic "
                "within-cell-state transcriptional regulation, a compositional artifact driven by shifting cell-type "
                "proportions, or an unidentifiable contribution from states lacking adequate donor support in one "
                "experimental arm? [5–8]. Classical donor-level pseudobulk differential expression (DE) methods (DESeq2, "
                "edgeR, limma-voom, muscat) suppress cell-level pseudoreplication [5, 9–13], but treating an unstratified "
                "whole-cohort pseudobulk (Whole-cohort PB) contrast as within-state DE conflates composition and "
                "regulation [6, 14]. Conversely, compositional differential abundance tools (scCODA, Milo, DAseq, MELD, "
                "sccomp) test proportion shifts [15–19] and neighborhood DE methods (miloDE) test local "
                "k-nearest-neighbor (kNN) expression [20], yet none yields an algebraically conserved donor-level "
                "accounting identity partitioning each gene's total contrast across named biological states under "
                "arbitrary clinical covariates."
            ),
            (
                None,
                "In routine reference-anchored workflows, investigators map query cells to a healthy reference atlas—via "
                "Seurat, Harmony, Scanpy ingest, SingleR, CellTypist, Symphony, Azimuth, scArches, scANVI, scPoli, or "
                "recent open-set unknown-cell neural classifiers such as scAdam (scParadise) [21–32]—and perform "
                "stratified pseudobulk DE. Clinical tissues routinely break the closed-world assumption [33–35]: diseased "
                "cohorts harbor infiltrating granulocytes, platelets, circulating erythrocytes, malignant plasma clones, "
                "or pathology-emergent niches absent from healthy atlases [36–40]. Forced closed-world mapping absorbs "
                "such cells into the nearest modeled state, injecting lineage-marker contamination that masquerades as "
                "within-state DE. Even modern unknown-cell classifiers like scAdam [32] stop at cell-level annotation "
                "without resolving donor-level gene attribution under asymmetric arm support. Three structural barriers "
                "have limited open-set workarounds: (i) classical two-way Kitagawa–Oaxaca–Blinder decompositions "
                "[41–43] force unidentifiable contrasts whenever a state lacks bilateral donor support; (ii) pooling "
                "rejected cells into one monolithic 'Unknown' bin recreates severe compositional confounding inside that "
                "bin; and (iii) cross-platform shifts (10x 3' to Seq-Well, MARS-seq, 10x 5', or multi-batch clinical "
                "blood) distort Euclidean distances in reference principal component analysis (PCA) space and saturate "
                "distance-based out-of-distribution (OOD) gates [44–46]. Simultaneously, clinical cohorts carry age, sex, "
                "batch, or paired repeated-measures confounding that breaks conservation if unadjusted compositional "
                "terms are subtracted post hoc [39, 47–49], while evaluating attribution solely on RNA-derived labels "
                "risks circularity [50, 51]."
            ),
            (
                None,
                "We present OpenKit (package openkit-sc), an open-set three-way linear counts-per-10,000 (CP10K) "
                "accounting framework that enforces explicit identifiability boundaries in multi-donor scRNA-seq, "
                "complementing stratified count-based pseudobulk DE pipelines. OpenKit unites full-library CP10K "
                "normalization, explicit isolation of cell states lacking bilateral donor support (S_insuff), a five-head "
                "out-of-donor calibrated transfer ensemble (G1–G5) with dataset-standardized spherical cosine OOD gating "
                "[52, 53] and optional anchor recentering, group-blind donor-harmonized multi-cluster OOD subclustering "
                "(≤ 15 PCs, zero cells deleted), and an exact covariate-adjusted three-way conservation identity "
                "(Theorems 1–2) paired with Smyth empirical Bayes (EB) moderated-t [54] and Berger two-sided 1× "
                "intersection-union dominance testing (IUT) [55]. Because exact conservation under a shared linear "
                "projection is an internal estimator identity rather than proof of biological accuracy, we benchmark "
                "OpenKit against 15 harmonized CPU and GPU methods (including an uncalibrated reference-PCA ablation "
                "baseline, RefPCA-Uncal)—plus scAdam [32] on a blinded 96-donor 192-antibody-derived-tag (ADT) CITE-seq "
                "cohort [49, 56]—across 1,279,832 quality-controlled (QC) cells from 340 unique human donors spanning "
                "17 public datasets organized into nine human benchmark systems (ten assay cohorts, deduplicating "
                "volunteers P1–P8 shared across GSE164378 3' and 5'), quantifying false attribution rate (FAR), area "
                "under the risk–coverage curve (AURC), nominal Benjamini–Hochberg (BH) false discovery rate (FDR) "
                "behavior, and empirical operating boundaries (Table 1; Additional file 1: Supplementary Notes S1–S7 and "
                "Figs. S1–S6; Additional file 2: Supplementary Tables S1–S56; verbatim parameters in Methods)."
            ),
        ],
    ),
    (
        "Results",
        [
            (
                "Open-set three-way architecture, S_insuff isolation, and locked multi-seed same-model ablations",
                "OpenKit executes a four-stage pipeline taking a donor-annotated reference atlas (K_ref states; zero "
                "disease labels) and a multi-donor query cohort with arbitrary donor design matrix X = [1, cond, Z] "
                "(Fig. 1A; verbatim code specification in Methods). Stage 1 computes full-library CP10K normalization "
                "from total transcriptome unique molecular identifier (UMI) counts prior to selecting H = 1,200 shared "
                "highly variable genes (HVGs). Stage 2 scores query cells with a five-head out-of-donor "
                "temperature-calibrated ensemble: G1 uncentered row-L2-normalized cosine centroids; G2 within-dataset "
                "gene-wise (column-wise across cells, clipped [−8, 8]) z-scored row-L2 cosine centroids; G3 and G4 L2 "
                "logistic regression and two-layer MLP on spherical PCA derived from within-dataset gene-wise z-scored "
                "expression; and G5 reference-standardized PCA L2 logistic regression, adaptively weighted by group-blind "
                "agreement between G1–G4 and G5. Spherical cosine distance d_cos combines spherical PCA and G2 cosine "
                "distances against a pooled out-of-donor 98th-percentile reference threshold q_ref, adjusted on "
                "high-confidence query anchors (max p_ens ≥ 0.70, |A| ≥ 200) via τ_query = max(q_ref, m_anc + z_ref · "
                "MAD_anc); all-query union OOD flags any cell with d_cos > τ_query or max p_ens < 0.55. Stage 3 triggers "
                "donor-harmonized OOD subclustering when N_ood ≥ 100 (top ≤ 800 dispersed genes, ≤ 15 PCs, donor-only "
                "Harmony, k_ood = min(4, max(1, floor(N_ood/200))) subclusters; zero cells deleted) and partitions "
                "states into shared bilateral support S_shared (both arms having total cell weight ≥ 10.0, group "
                "proportion ≥ min_group_prop, and ≥ min(2, n_arm) donors each contributing ≥ 2.0 cells) versus S_insuff. "
                "Stage 4 applies Theorems 1–2 via a shared ordinary least squares (OLS) projection to obtain donor outcomes "
                "conserving β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) to ≤ 1.24 × 10⁻¹⁴ "
                "(Fig. S1B), coupled with Smyth EB moderated-t [54] and Berger 1× IUT dominance testing [55]."
            ),
            (
                None,
                "Figure 1B illustrates why isolating S_insuff is structurally necessary whenever a pathology-emergent "
                "state S3* appears exclusively in cases: for an S3*-exclusive marker (μ_S1 = μ_S2 = 0), no control mean "
                "exists for S3*, so classical two-way Kitagawa–Oaxaca–Blinder decompositions leak its excess expression "
                "(+2.0) into anchor-dependent composition-shift and within-state terms (depicted as an illustrative "
                "+1.0 / +1.0 split), whereas OpenKit's three-way identity isolates it cleanly inside β̂_unident "
                "(S_insuff), leaving β̂_shift = β̂_within = 0 and abstaining cleanly (for genes also expressed across "
                "shared states, simplex closure induces non-zero proportion dilution in β̂_shift, quantified empirically "
                "below). On human bone marrow mononuclear cell (BMMC) CITE-seq (GSE194122; 90,261 cells, 9 donors, "
                "orthogonal 134-ADT ground truth) [58], replacing two-way with matched three-way decomposition on "
                "CaseOnly_EmergentState omission regimes lowered unidentifiable false calls at 20% coverage across 5 of "
                "7 transfer architectures—reducing Harmony from 16.5% to 11.7%, CellTypist from 15.8% to 10.8%, Scanpy "
                "from 15.0% to 10.1%, Simple 1-Bin from 17.6% to 12.7%, and halving OpenKit from 14.3% to 7.0%—while "
                "closed-set SingleR (15.8% → 15.8%) and Hard LogReg (16.4% → 16.4%) showed negligible change because "
                "control-arm misclassification prevented S_insuff triggering (Fig. 1C; Supplementary Table S1; the "
                "single-thread unified t_dom four-method audit on the same four regimes yields 13.6% 2W_Forced → 6.8% "
                "OpenKit Three-Way, Table S55)."
            ),
            (
                None,
                "To isolate each architectural component without cross-model confounding and assess multi-seed stability, "
                "we ran a same-model ablation inside a single fitted OpenKitTransferModel under deterministic "
                "single-thread BLAS (Methods; Table S45) evaluating four 2×2 factorial configurations "
                "(enable_anchor_recenter ∈ {False, True} × OOD routing ∈ {1-Bin_Unknown, MultiCluster_OOD}) plus a "
                "Closed_NoOOD reference across all 30 BMMC combinations (Fig. 1D; Table S43) and five random seeds "
                "({42, 101, 202, 303, 404}) on cross-platform Wilk Seq-Well and GSE155673 (Fig. 1E; Table S44). Inside "
                "the identical five-head model on BMMC 16-omission (single-thread Fold A / Fold B FAR@10%; Fig. 1D), "
                "Closed_NoOOD suffered 30.1% / 0.2% error (15.1% mean, AURC = 0.4137); pooling OOD cells into 1-Bin "
                "Unknown degraded error severely to 44.0% / 5.3% (Anchor Off, 24.6% mean) and 44.2% / 5.0% (Anchor On, "
                "24.6% mean, AURC = 0.5028) by conflating omitted Myeloid and B lineages; whereas donor-harmonized "
                "multi-cluster OOD slashed error to 1.0% / 0.2% (Anchor Off, 0.56% mean) and 0.5% / 0.2% (Anchor On = "
                "full OpenKit, 0.31% mean, AURC = 0.3164). Under multithreaded BLAS in the 16-method benchmark (Fig. 2C; "
                "Table S4), trace floating-point boundary shifts near max p_ens = 0.55 moved Fold A from 0.5% to 1.5% "
                "(two-fold mean 0.9%), still >27-fold below 1-Bin Unknown (43.2% / 5.5%). Plotting all five Wilk "
                "Seq-Well seeds as paired trajectories (Fig. 1E; Table S44) exposes both the benefit and boundary of "
                "anchor recentering: toggling Anchor Off → On reduced spherical distance-gate triggering 13.0-fold across "
                "5/5 seeds (23.10 ± 0.22% → 1.77 ± 0.18%; distinct from the 44-fold overall reduction versus "
                "RefPCA-Uncal's 73.50%), cut all-query union OOD more than twofold (27.29 ± 0.21% → 12.22 ± 0.55%), and "
                "lowered 1-Bin FAR@10% across 5/5 seeds (7.53 ± 0.56% → 4.87 ± 0.51%, AURC 0.439 → 0.382); however, in "
                "the multi-cluster branch, Anchor On increased Seq-Well FAR@10% across 5/5 seeds from 1.27 ± 0.28% (AURC "
                "0.364) to 2.87 ± 0.61% (AURC 0.378)—just above Closed_NoOOD (2.53 ± 0.22%, dashed reference in Fig. 1E)—"
                "demonstrating that anchor recentering suppresses distance-gate over-triggering while attribution error "
                "depends on cohort and downstream routing. On GSE155673 (5-seed mean; Table S44), OOD gating more than "
                "halved Closed_NoOOD error (30.8% → 12.9% Natural; 34.4% → 12.8% Multi-Omit), with Anchor On modestly "
                "improving Multi-Cluster Natural (14.1% → 12.9%, AURC 0.373 → 0.369) and matching Multi-Omit (12.9% vs "
                "12.8%; AURC 0.381 vs 0.388)."
            ),
            (
                None,
                "Across 20 balanced 4-vs-4 BMMC global-null permutations (60,000 tests; Fig. S1C, displaying all 20 "
                "permutations unclipped; Table S3), within-state marginal p_within < 0.05 matched nominal 5% (4.91% ± "
                "0.70% SEM), total (5.95% ± 1.12%) and shift (6.67% ± 2.21%, with three permutations reaching 24.0%–"
                "31.7%) showed finite-sample dispersion, Berger 1× IUT stayed conservative (0.65% ± 0.22%), and nominal "
                "BH FDR ≤ 0.05/0.10 yielded 0.00% false discoveries (compared with 1.52% ± 0.30% heuristic Score > 2.0 "
                "exceedances in RefPCA-Uncal). Because global-null permutations do not probe misattribution under active "
                "compositional and single-arm shifts, we further ran a 20-replicate known-injection semi-synthetic "
                "misattribution stress test on real 96-donor E-MTAB-10026 proportions and covariates (~COVID + Site + "
                "Sex + Age_z; 80% non-injected δ_within ≡ 0 genes and 20% 1.45× within-state injected genes alongside "
                "real composition shifts and case-only S_insuff states; Methods; Table S56). Explicitly noting that "
                "binary injection status differs from strict 1× IUT dominance on 33–52/600 CD14_Mono injected genes and "
                "that Whole-cohort PB tests total expression rather than within-state dominance: under case-only "
                "Plasmablast, OpenKit yielded an empirical non-injected false discovery proportion (FDP) of 0.37% among "
                "nominal BH FDR ≤ 0.05 calls (1.9 non-injected calls/run; 0.00% on S_insuff-enriched non-injected genes; "
                "83.67% injected detection), closely matching abstaining 2W_Shared2IUT (0.51% FDP / 84.48% detection) "
                "versus 6.46% (39.8 calls/run) for Whole-cohort PB; under major case-only CD14_Mono, both OpenKit and "
                "2W_Shared2IUT called 0.0 non-injected genes across all 20 replicates (0.00% FDP vs 34.12% / 271.9 "
                "calls/run for Whole-cohort PB), with injected-signal detection rates of 32.07% (OpenKit) versus 47.67% "
                "(2W_Shared2IUT). Throughout all real-cohort benchmarks below, nominal BH thresholds (FDR ≤ 0.05/0.10) "
                "are strictly distinguished from empirical FAR evaluated against reference attribution labels."
            ),
            (
                "Fold-stratified multi-donor omission and complete-reference comparison in human bone marrow",
                "On BMMC GSE194122, ground-truth states were derived strictly from 134 surface-protein antibodies "
                "(centered log-ratio, CLR), while all 16 methods received only RNA counts across unseen cross-site donors "
                "(Fold A: test Donors 6–9; Fold B: test Donors 2–5) [58]. Under simultaneous Myeloid_Mono_DC and "
                "B_Lineage omission on Fold A (n = 4,515 unseen cells; Fig. 2A–B), OpenKit routed 78.5% of omitted B* "
                "cells (n = 419) to OOD_3 and 66.7% of omitted Myeloid* cells (n = 1,576) to OOD_1 (50.8%) plus OOD_4 "
                "(15.9%, with 28.0% spillover into transcriptionally adjacent HSPC), while maintaining high diagonal "
                "fidelity on modeled Erythroid (92.7%, n = 468), HSPC (92.1%, n = 491), and NK (85.0%, n = 401). "
                "Because sparse CD4 mRNA capture dropout makes naive CD4 T (n = 924) and CD8 T (n = 236) cells poorly "
                "separable from RNA alone without CD4/CD8 antibodies, 42.2% and 43.2% of these modeled T cells fell "
                "below max p_ens = 0.55 and were routed into OOD_2—a benign false-positive OOD split that preserved "
                "within-state attribution accuracy while reflecting RNA-to-protein ambiguity."
            ),
            (
                None,
                "Aligning omitted-reference (Fig. 2C; 16 combos) directly above complete-reference (Fig. 2E; 10 combos) "
                "on the exact same FAR@10% metric, 0–50% axis scale, and 10-method order clarifies both where open-set "
                "subclustering excels and its trade-off when references are complete (Supplementary Tables S4–S5). Under "
                "lineage omission on the hard cross-site Fold A (Fig. 2C), OpenKit achieves 1.5% FAR@10% (AURC = "
                "0.3636), substantially lower than same-batch RTX 5090 GPU scANVI OpenOOD (5.7%, 3.8×), GPU scPoli "
                "OpenOOD (7.2%, 4.8×), Harmony 3-Way (8.7%), GPU scPoli Closed (10.5%), RefPCA-Uncal (16.9%), "
                "CellTypist (27.8%), GPU scANVI Closed (28.3%), SingleR (29.6%), Simple 1-Bin (43.2%), and "
                "Whole-cohort PB (68.3%), trailing only reference-free kNN Nbhd DE (0.8% Fold A / 0.0% Fold B, 0.4% "
                "mean; Table S33). On Fold B, modern methods converge near zero (0.1%–0.6%, OpenKit = 0.3% CPU / 0.1% "
                "GPU batch), while Simple 1-Bin (5.5%), RefPCA-Uncal (5.4%), and Whole-cohort PB (70.7%) still fail. "
                "Across 10%–50% coverage (Fig. 2D), OpenKit traces the lowest reference-anchored risk curve on the hard "
                "cross-site Fold A, while converging closely on Fold B where Harmony 3-Way (0.25%–29.53%) and scANVI "
                "OpenOOD slightly edge OpenKit (0.29%–29.95%). In the descriptive complete-reference comparison "
                "(Fig. 2E; zero omitted lineages), OpenKit (Fold A 10.7% / Fold B 4.3%, mean 7.5%, AURC 0.361) performs "
                "comparably to scPoli OpenOOD (10.7% / 4.3%), scPoli Closed (10.8% / 4.4%), Harmony (11.7% / 4.3%), and "
                "CellTypist (9.1% / 11.3%), whereas SingleR (4.3% / 4.5%, mean 4.4%, AURC 0.351), scANVI OpenOOD "
                "(4.7% / 6.2%, mean 5.4%, AURC 0.351), scANVI 1-Bin (5.4%), and kNN Nbhd DE (7.0%) achieve lower "
                "complete-reference FAR@10%—confirming that OpenKit's decisive value arises when atlases are incomplete "
                "or cross-platform rather than replacing closed-set mappers on complete same-platform references."
            ),
            (
                "Anchor-recentered spherical OOD gating reduces cross-platform distance saturation across five transitions",
                "Transferring the 10x 3' healthy peripheral blood mononuclear cell (PBMC) reference (Hao et al., 8 "
                "leukocyte states) [23] onto the Wilk et al. Seq-Well microwell COVID-19 cohort (GSE150728; 44,721 "
                "cells, 13 donors; author-annotated reference attribution) [36] cleanly separates distance-gate "
                "saturation from confidence-based OOD detection in a 2×2 shared-UMAP comparison (Fig. 3A; stratified "
                "18,344-cell display cache preserving 100% of rare/unmodeled cells, exact full-cohort 44,721-cell rates "
                "annotated; OpenKit Union distinguishes distance-gated modeled cells [navy, n = 149], confidence-only "
                "modeled cells [sky blue, n = 1,191], and unmodeled lineages [orange]). The uncalibrated reference-PCA "
                "baseline (RefPCA-Uncal) flooded 73.5% of cells via its Euclidean distance gate (76.1% all-query union "
                "OOD), whereas OpenKit's anchor-recentered spherical cosine gate cut distance-gate triggering 44-fold to "
                "1.65% (12.1% all-query union OOD; with 13-fold directly attributable to same-model anchor recentering in "
                "Fig. 1E and Table S44). Across all five tested assay transitions (Fig. 3B; Table S6), distance-gate "
                "triggering dropped sharply: 73.50% → 1.65% (Seq-Well), 52.00% → 1.49% (multi-batch rheumatoid arthritis "
                "[RA] blood), 39.31% → 0.21% (10x 5' Liu COVID), 20.46% → 0.00% (plate MARS-seq), and 3.27% → 0.61% "
                "(paired 5' vaccination, where OpenKit union OOD was 14.66% and RefPCA-Uncal union was not logged). "
                "Reporting both metrics transparently shows all-query union OOD fell markedly in Seq-Well (76.10% → "
                "12.09%), RA (64.59% → 27.52%), and Liu 5' (44.80% → 19.96%), whereas in sparse plate-based MARS-seq "
                "myeloma union OOD rose (54.95% → 71.61%) via the confidence gate (max p_ens < 0.55), routing malignant "
                "plasma and low-UMI cells into OOD subclusters while improving AURC from 0.0581 to 0.0395. In Wilk "
                "Seq-Well, all four unmodeled lineages—RBC* (62.4%), Platelets* (38.3%), Granulocytes* (35.7%), and "
                "γδ T* (21.2%)—occupied the exact top four positions of OpenKit OOD enrichment (Fig. 3C; Table S7)."
            ),
            (
                None,
                "Evaluating natural-missingness attribution at 10% and 20% coverage in side-by-side leave-one-donor-out "
                "jackknife forests (Fig. 3D; Table 2; Supplementary Tables S8–S13) confirms directional cross-platform "
                "gains alongside wide small-sample confidence intervals (CIs, in percentage points [pp]). On Wilk "
                "Seq-Well (AuthorCoarse13), OpenKit achieved 2.33% FAR@10% (#2/16) and 15.17% FAR@20% (AURC = 0.3745, "
                "#4/16), improving over Harmony 3-Way (9.33% / 24.17%, 12/13 AURC subsets), Scanpy 3-Way (11.00% / "
                "24.67%, 12/13), CellTypist 3-Way (6.00% / 19.83%, 13/13), GPU scPoli OpenOOD (5.33% / 21.00%, 11/13), "
                "RefPCA-Uncal (10.33% / 25.67%), and Whole-cohort PB (52.00% / 56.00%, 13/13), closely matching GPU "
                "scANVI OpenOOD (3.00% / 15.00%) while trailing GPU scPoli Closed (1.00% / 13.00%); MarkerExcluded "
                "genes yielded 4.23% vs 13.38% for Harmony, and AuthorFine20 placed OpenKit #3/13 at 3.0% (behind "
                "CellTypist [1.0%] and scANVI OpenOOD [2.3%], while outperforming Harmony [32.7%] and Whole-cohort PB "
                "[71.7%]; Fig. S4B, note scPoli was not evaluated on Fine20). On 12-donor GSE155673 (10x 3' COVID-19) "
                "[37], OpenKit achieved 15.00% FAR@10% (#6/16) and 24.00% FAR@20% (AURC = 0.376), outperforming Harmony "
                "(30.33%, 9/12), CellTypist (28.67%, 12/12), GPU scPoli OpenOOD (31.33%, 12/12), and Whole-cohort PB "
                "(49.33%, 12/12), while five methods achieved lower point-estimate FAR@10% on this same-platform 10x 3' "
                "cohort—GPU scANVI OpenOOD (8.33%, Δ = +6.67 pp [−8.45, +21.79], 1/12 wins), scPoli 1-Bin (8.33%), "
                "RefPCA-Uncal (10.67%), Simple 1-Bin (11.00%), and scANVI 1-Bin (11.33%). Separating 10% and 20% "
                "coverages across [−60, +32] pp panels keeps 10 of 16 intervals completely unclipped (6/8 at 10% and "
                "4/8 at 20%), with exact unbounded normal-approximation jackknife bounds printed inline and in Table 2."
            ),
            (
                "Pre-locked retrospective external validation across three clinical cohorts (148 donors) and symmetric jackknife audit",
                "Using the frozen openkit-sc release, we performed pre-locked retrospective external validation across "
                "three untouched clinical cohorts (288,587 cells, 148 donors; author-annotated reference attribution; "
                "Fig. 4A, C–D; Supplementary Tables S14–S23, S37–S39). In Retrospective Cohort 1 (MARS-seq 66-donor "
                "multiple myeloma, mapped from 10x 3' BMMC) [38], OpenKit achieved 0.00% empirical FAR across 613 "
                "nominal BH FDR ≤ 0.05 calls under Complete_7Lineage_BMMC_Ref (AURC = 0.0395, #10/16 overall), "
                "outperforming GPU scPoli OpenOOD (0.0873, 152 calls), CellTypist (0.0662, 0 calls), RefPCA-Uncal "
                "(0.0581), GPU scANVI OpenOOD (0.0549, 1 call), SingleR (0.0435), and Harmony (0.0412), while nine "
                "simpler or closed-set methods achieved slightly lower AURC (0.0327–0.0394) on this heavily within-state "
                "myeloma contrast. Under B-lineage omission stress (Fig. S4A), OpenKit maintained 0.00% FAR across 834 "
                "nominal FDR ≤ 0.05 calls (AURC = 0.0395, #9/13, outperforming Scanpy [0.0415], RefPCA-Uncal [0.0445], "
                "CellTypist [0.0577], and scANVI OpenOOD [0.1003], while eight baselines including Whole-cohort PB "
                "[0.0327], Simple 1-Bin [0.0333], Harmony [0.0340], and scANVI 1-Bin [0.0341] recorded lower AURC)."
            ),
            (
                None,
                "In Retrospective Cohort 2 (Liu et al. 10x 5' v1 COVID-19, 46 donors, ~COVID + age + sex) [47], OpenKit "
                "delivered a substantial reduction in nominal BH FDR ≤ 0.05 false attributions relative to Whole-cohort "
                "PB alongside an explicit recall trade-off (Fig. 4C–D; Supplementary Tables S17–S20): compared with "
                "Whole-cohort PB (24.8% empirical FAR, 328 false discoveries among 1,324 calls [996 TP], 81.4% recall), "
                "OpenKit cut nominal FDR ≤ 0.05 FAR more than twofold to 11.5% at 64.2% recall (785 confirmed "
                "within-state DE genes among 887 calls; AURC = 0.2788, #10/16 across the 16-method benchmark), "
                "preventing 68.9% (226/328) of Whole-cohort PB false calls—including correctly excluding 100% (8/8) of "
                "pure composition-shift genes (NRGN, TPM4, LST1, CUX1, LYN, UNC119, MPP1, FAM110A; Fig. 4D)—while "
                "unmodeled granulocytes (36.2%) and platelets (36.0%) ranked top-2 in OpenKit OOD enrichment "
                "(Table S18). As shown across all 12 labeled methods in Fig. 4C, all three-way transfer architectures "
                "sharply outperformed Whole-cohort PB, with GPU scANVI OpenOOD (11.0% FAR, 64.3% recall) slightly "
                "Pareto-dominating OpenKit on this cohort. In Retrospective Cohort 3 (multi-batch RA autoimmune blood, "
                "36 donors, ~RA + sex + stage + batch) [57], OpenKit ranked #1 of all 16 methods in AURC under both "
                "natural transfer (0.5639 vs 0.5667 CellTypist, 0.5731 Harmony, 0.5756 scANVI OpenOOD, 0.5920 kNN Nbhd "
                "DE, and 0.6317 RefPCA-Uncal; FAR@10% = 19.0%, #4/16 vs 17.3% CellTypist) and Mono+B omission (0.5635). "
                "Auditing resampling symmetry across all three retrospective cohorts by re-running CellTypist "
                "(majority_voting=True), Harmony, and OpenKit from scratch inside every delete-group block (22×3d "
                "MARS-seq, 23×2d Liu, 18×2d RA; Fig. 4A; Fig. S3A; Table 2; Tables S37–S39) showed that every strictly "
                "symmetric single-cohort 95% CI spanned zero despite majority block wins against Harmony and CellTypist "
                "(MARS-seq vs CellTypist ΔAURC = −0.0267, 19/22; Liu vs CellTypist −0.0197, 17/23; RA vs Harmony "
                "−0.0092, 17/18), whereas on Liu MarkerExcluded genes (Fig. S3A) OpenKit trailed fixed-upstream Scanpy "
                "(+0.0053, 0/23) and SingleR (+0.0012, 0/23)."
            ),
            (
                "Orthogonal zero-RNA surface-protein audits and blinded 96-donor 192-ADT external validation",
                "To minimize RNA marker circularity, we evaluated two additional zero-RNA surface-protein (ADT) "
                "benchmarks beyond BMMC 134-ADT (Fig. 4A–B, Fig. S5; Supplementary Tables S26–S27, S46–S50; a third "
                "cross-chemistry 54-ADT sparse paired control is evaluated with the cross-regime synthesis below). First, "
                "on GSE155673 (39-ADT, 12 donors, MarkerExcluded genes; Fig. 4B), under genuine multi-lineage omission "
                "(Omit Mono+B+Plasmablast) OpenKit achieved 16.55% FAR@10% (#2/11), outperforming Harmony 3-Way (23.94%, "
                "10/12 AURC wins), CellTypist (24.65%, 11/12), GPU scPoli OpenOOD (21.83%, 10/12), GPU scANVI Closed "
                "(25.35%), and Whole-cohort PB (28.17%), while GPU scANVI OpenOOD led this same-platform 10x cohort at "
                "13.03% (ΔFAR@10% = +3.52 pp [−47.99, +55.03], 1/12 wins; Table 2). Conversely, under coarse 8-gate "
                "Pure39ADT_Natural8Ref—where the 39-ADT panel lacks CD41 and CD235a so platelets and erythrocytes are "
                "collapsed into eight leukocyte gates—every open-set or neighborhood method (OpenKit 31.3%, kNN 31.3%, "
                "scPoli OpenOOD 44.7%, scANVI OpenOOD 22.2%) showed higher apparent FAR than closed 8-state classifiers "
                "(Harmony 13.0%, scPoli Closed 9.5%) and even Whole-cohort PB (28.2%) due to state-granularity mismatch "
                "against coarse protein truth."
            ),
            (
                None,
                "Second, to test natural-missingness generalization on an independent multi-donor CITE-seq cohort with "
                "full antibody coverage (CD41 platelets, CD235ab erythrocytes, CD34 HSPCs, Vα7.2 MAIT cells), we "
                "executed a blinded external validation under a protocol timestamp-locked before running any RNA model "
                "(Methods; Supplementary Note S5). During pre-modeling screening, candidate cohort GSE228597 [59] was "
                "excluded due to 100% case–batch collinearity; two balanced UK centers of Stephenson et al. E-MTAB-10026 "
                "(Cambridge: 36 COVID vs 11 Healthy; Newcastle: 39 vs 10; single-arm Sanger excluded) qualified, "
                "yielding 96 ADT+ baseline donors (214,362 PBMCs, ≤ 2,500 cells/donor; ~COVID + Site + Sex + Age_z, "
                "df = 91; 92.7% of cells covered by the Hao 8-state reference and 0 single-arm S_insuff states at "
                "12-state resolution) [49]. Auditing the locked protocol revealed an internal discrepancy: Section 3 "
                "named Pure192ADT_CrossSite_12State (zero-RNA 192-ADT classifier trained on author cluster labels; 482 "
                "within-state DE genes, 92 pure composition-shift genes) primary, whereas Section 5 specified "
                "Pure192ADT_CanonicalGate_12State (pure antibody-gating rule with zero author labels; 547 within-state "
                "DE genes) for the primary ΔFAR@10% endpoint (68.55% cell concordance between labelers). We therefore "
                "report both definitions side-by-side (Fig. 4A; Fig. S5; Table 2; Tables S46–S50). OpenKit completed "
                "end-to-end in 32.6 s on single-thread CPU (7.5 s fit + 25.1 s query/OOD/attribution) versus RTX 5090 "
                "GPU scAdam (52.3 s, scParadise 1.2.0 [32]), GPU scANVI (142.4 s, 4.4× slower), and GPU scPoli "
                "(1,715.4 s, 52.6× slower; Fig. S5D; Table S46). Pure 192-ADT OOD enrichment placed unmodeled lineages "
                "top-3—Platelet_CD41* (42.4% union / 23.4% distance OOD), MAIT_Va72* (23.8%), and HSPC_CD34* (23.2%), "
                "with RBC_CD235ab* at 13.4%—versus 1.1%–5.7% across modeled B, DC, monocyte, NK, plasmablast, and CD4 T "
                "lineages, while modeled CD8_T showed 13.7% union OOD (7.39% overall union OOD; Fig. S5A; Table S48). "
                "In the protein-verified biological decision audit (Tables S49–S50), all three-way methods made 0/92 "
                "(0.0%) false within-state calls on pure-composition genes versus 26/92 (28.3%) for Whole-cohort PB "
                "(falsely calling CD3E, S100A8/9/12, VCAN, CD14); on the 1.92×-expanded unmodeled Platelet_CD41 "
                "(2.20% → 4.22%) marker TPM4 (pseudobulk log2FC = +0.78, within-platelet +0.25, p = 0.17 NS), closed "
                "Harmony and Whole-cohort PB falsely called Within (nominal BH FDR ≤ 0.05) whereas all open-set "
                "methods abstained cleanly, while OpenKit, scANVI OpenOOD, scAdam, and Harmony recovered protein-verified "
                "within-CD14_Mono interferon genes (IFI44L +2.37, p = 9.3 × 10⁻⁴; EPSTI1 +1.81, p = 3.0 × 10⁻⁶; scPoli "
                "missed both)."
            ),
            (
                None,
                "Crucially, however, across both truth definitions on this high-coverage (>92%) natural blood cohort, "
                "OpenKit established neither superiority nor practical equivalence (±2.0 pp margin) over strong "
                "baselines, ranking #9/10 at forced top-10% coverage (Fig. S5B–D; Table 2; Tables S46–S47). Under "
                "pure-antibody CanonicalGate, OpenKit recorded 40.00% FAR@10% and 48.36% empirical FAR at nominal BH "
                "FDR ≤ 0.05—higher than same-model OpenKit 1-Bin (34.33% / 46.95%), OpenKit Closed (35.00% / 46.52%), "
                "Harmony (34.67% / 46.56%), scANVI Closed (36.00% / 46.61%), scANVI OpenOOD (38.67% / 48.09%; "
                "ΔFAR@10% = +1.33 pp [−4.55, +7.21]), scAdam OpenOOD (38.00% / 49.30%; ΔAURC = +0.0080 [+0.0009, "
                "+0.0151]), scAdam 1-Bin (32.67% / 48.44%; ΔFAR@10% = +7.33 pp [−3.33, +17.99]; AURC 0.6031 vs 0.6454, "
                "ΔAURC = +0.0423 [+0.0045, +0.0801] under fixed-upstream GPU resampling), and Whole-cohort PB at forced "
                "top-10% (28.67%; ΔFAR@10% = +11.33 pp [−7.06, +29.72]), while remaining well below Whole-cohort PB at "
                "nominal BH FDR ≤ 0.05 (57.01% empirical FAR). Under CrossSite, forced top-10% ordering was identical—"
                "OpenKit 43.00% vs scAdam 1-Bin 37.67%, OpenKit 1-Bin 38.67%, OpenKit Closed 39.33%, Harmony 39.33%, "
                "Whole-cohort PB 40.00%, scANVI Closed 40.67%, scAdam OpenOOD 41.00%, and scANVI OpenOOD 42.00%—while "
                "OpenKit achieved the lowest nominal BH FDR ≤ 0.05 empirical FAR under CrossSite (51.45% vs 52.29% "
                "scANVI OpenOOD, 54.43% Harmony, 68.94% Whole-cohort PB) and Author18State (52.79%), but not under "
                "CanonicalGate. Importantly, empirical FAR at nominal BH FDR ≤ 0.05 (~46%–54% across all reference "
                "methods) exceeds the nominal 5% threshold because RNA-to-protein classification noise shifts estimated "
                "compartments and because genes lying between the 1× IUT statistical boundary and the 1.5× / 0.15 "
                "evaluation margin are labeled Mixed by the benchmark truth rule. Together, both truths establish a "
                "crisp operating boundary: when >92% of cells are already covered by a healthy reference with zero "
                "S_insuff states, multi-cluster OOD over-splits modeled states and raises forced top-10% error relative "
                "to same-model 1-Bin or closed routing (see deployment workflow below)."
            ),
            *_v25_sinsuff_paragraphs_en(),
            (
                "Clinical stress test in human intervertebral disc degeneration: endothelial audit, replication boundary, and age confounding",
                "Complementing the positive clinical attribution demonstrations in COVID-19 blood (Liu, 46 donors) and "
                "multiple myeloma (MARS-seq, 66 donors), we stress-tested OpenKit on a nine-cohort human intervertebral "
                "disc degeneration (IVDD) nucleus pulposus (NP) atlas totaling 374,508 QC cells across 54 donors: seven "
                "surgical scRNA-seq discovery cohorts (253,686 cells, 27 donors), external cadaveric GSE230809 (59,943 "
                "cells, 11 donors), and external surgical scRNA-seq GSE153066 (60,879 cells, 16 donors; Fig. 5A–E; "
                "Supplementary Tables S28–S31, S35–S36) [39, 48, 60–64]. Because healthy adult NP is physiologically "
                "avascular whereas surgical herniated specimens can incorporate vascularized granulation or "
                "neovascularized annular margins (alongside scRNA-seq vs nuclear capture differences), auditing raw "
                "PECAM1⁺ UMI counts directly (Fig. 5B, top; Table S35) provides a concrete biological sanity check: raw "
                "PECAM1⁺ detection was extremely sparse in cadaveric GSE230809 NP (18/59,943 = 0.030% of cohort QC "
                "cells), compared with 4.23% in surgical discovery (10,731/253,686) and 5.23% in surgical GSE153066 "
                "(3,184/60,879). Uncentered closed-world transfer sharply contradicted this sparse raw signal in "
                "GSE230809, assigning 84.43% (Healthy 3d) and 89.46% (Degenerated 8d; pooled 88.1% across cells; Fig. 5B, "
                "bottom) to Endothelial_Vascular. OpenKit's dataset-standardized five-head closed ensemble alone lowered "
                "this discordant assignment to 8.23% (4,932/59,943), and full OpenKit open-set gating reduced it further "
                "to 1.15% (687/59,943; routing 80.68% all-query union OOD into ≤ 4 donor-harmonized subclusters whose "
                "identities require independent annotation). By contrast, in surgical GSE153066 (5.23% raw PECAM1⁺), "
                "full OpenKit assigned only 0.43% (261/60,879; 23.29% union OOD) to Endothelial_Vascular—illustrating "
                "potential OOD over-rejection when dataset-wise z-scoring encounters severe tissue-composition shifts."
            ),
            (
                None,
                "Adhering to our pre-locked external replication protocol on GSE230809 (Methods; Fig. 5C; Table S31), "
                "both primary consensus correlation-gain endpoints were negative and crossed zero well below the +0.10 "
                "pass threshold (ΔR vs All-Cell = −0.0885 [−0.2058, +0.0953]; vs Conv. Log2 = −0.1367 [−0.2296, "
                "+0.0757]), with sensitivity slices also falling below +0.10 (excluding trauma cohort GSE165722: "
                "Sens. 1 point estimate +0.0149; excluding age-imbalanced GSE244889: Sens. 2 point estimate −0.0950; "
                "bootstrap CIs not computed for sensitivity slices), formally triggering negative replication boundary "
                "reporting. Exact donor ages (Fig. 5D, left; Table S36) expose a severe covariate positivity violation "
                "in GSE230809 analogous to our pre-modeling exclusion of GSE228597: healthy cadaveric controls (21–27 y) "
                "and degenerated donors (37–68 y) share zero age overlap (10-year gap). Consequently, fitting ~Deg + Age "
                "via Theorem 2 (conservation error = 6.99 × 10⁻¹⁵; Fig. 5D, right) relies on linear extrapolation and "
                "demonstrates severe confounding instability—shifting nominal p_dom < 0.05 within-state genes from 804 "
                "to 449 (−44.2% net: 159 retained, 645 lost, +290 newly nominal; 0 genome-wide FDR ≤ 0.05)—confirming "
                "that GSE230809 degeneration effects cannot be reliably separated from age. In surgical GSE153066, where "
                "donor ages partially overlap (32–40 y vs 38–47 y) with sex metadata, adjusting ~Deg + Age + Sex "
                "(conservation error = 1.24 × 10⁻¹⁴) increased nominal candidates from 19 to 50 (p_dom < 0.05); the top "
                "six clean protein-coding HGNC genes are NAB1 (+0.43, p_dom = 0.015), AKIRIN1 (+0.55, p_dom = 0.016), "
                "DNAJB6 (+0.73, p_dom = 0.019), GSDMD (−0.54, p_dom = 0.019), RRM2B (+0.37, p_dom = 0.020), and AFF4 "
                "(+0.55, p_dom = 0.020; Fig. 5E), all explicitly designated exploratory because all six had genome-wide "
                "BH FDR = 1.00 at n = 16 donors."
            ),
            (
                "Sparse paired control, cross-regime synthesis, CPU runtime breakdown, and diagnostic deployment workflow",
                "Before synthesizing cross-regime averages, we audited the cross-chemistry 10x 5' paired-longitudinal "
                "vaccination CITE-seq assay of the same eight Hao et al. volunteers (P1–P8; GSE164378 10x 5' + 54-ADT; "
                "Day 0 vs Day 2; 49,147 QC cells; paired design ~Day2 + Donor; Fig. 6A, Fig. S3B; Supplementary Tables "
                "S24–S25, S40) [23], explicitly accounting for donor overlap with the 10x 3' reference. Pure 54-ADT "
                "gating confirmed modest CD14 monocyte contraction (27.0% → 19.2% pooled across cells [Table S25]; "
                "27.5% → 20.4% per-donor mean [Fig. S3B; Table S40]), while only 85 of 3,000 expressed genes (2.8%) met "
                "the true within-state signal threshold. Forcing any method to call the top 10% (300 genes) therefore "
                "imposes an exact mathematical lower bound of (300 − 85)/300 = 71.7% FAR, and observed FAR@10% clustered "
                "near 86.0%–87.0% across all 16 methods (AURC 0.893–0.896; Fig. 6A; Fig. S2). Under nominal BH "
                "FDR ≤ 0.10 control—separated from the 0% FAR baseline in a dedicated top status strip in Fig. 6A—"
                "OpenKit, Harmony, scANVI OpenOOD, and scPoli OpenOOD all made 0 calls (empirical FAR undefined / N/A) "
                "with exact paired-design conservation (1.85 × 10⁻¹⁵), whereas Whole-cohort PB made 44 calls at 63.6% "
                "empirical FAR."
            ),
            (
                None,
                "Synthesizing all nine high-signal benchmarks across all 16 harmonized methods (Table 3; Fig. 6B; Figs. "
                "S1A, S2; Supplementary Tables S32–S34) places OpenKit's component gains in multi-regime context. Across "
                "the nine regimes, OpenKit achieves the lowest mean FAR@10% overall (12.48% vs reference-free kNN Nbhd "
                "DE 12.66%, GPU scANVI OpenOOD 13.06%, scPoli Closed 14.59%, scPoli OpenOOD 15.79%, Simple 1-Bin "
                "15.87%, Harmony 16.26%, CellTypist 16.68%, RefPCA-Uncal 20.55%, and Whole-cohort PB 39.28%) and ranks "
                "#1 among all 14 reference-anchored methods across all three aggregate metrics—mean FAR@10% (12.48%), "
                "mean FAR@20% (21.18% vs scANVI OpenOOD 22.46%), and mean AURC (0.3952 vs scANVI OpenOOD 0.4016)—while "
                "reference-free kNN Nbhd DE slightly leads point-estimate mean FAR@20% (20.80%) and mean AURC (0.3920) "
                "via strong synthetic BMMC scores yet degrades on multi-batch clinical blood (RA 36d: 0.5920 vs OpenKit "
                "0.5639; Liu 46d: 0.2879 vs 0.2788). OpenKit achieves this multi-regime mean lead by avoiding "
                "catastrophic omission or cross-platform failures rather than winning every single column (ranking #1 in "
                "2/10 AURC columns and 0/10 single-column FAR@10% columns; worst-case single-regime FAR@10% regret = "
                "6.67 pp within the 14 reference-anchored methods [vs 6.00 pp scANVI OpenOOD] and 14.08 pp across all "
                "16 methods [vs 8.67 pp kNN Nbhd DE])."
            ),
            (
                None,
                "Separating one-time reference fitting from post-fit query execution documents OpenKit's CPU efficiency "
                "(Fig. 6C; Table 4; Tables S41–S42). One-time 4-fold donor-grouped cross-validation reference calibration "
                "requires 9.36 s for 10,000 Liu cells and 14.95 s for 15,916 Hao PBMC cells (1,200 HVGs) and is reused "
                "across unlimited query cohorts (and 7.5 s on the smaller shared-gene reference matrix in E-MTAB-10026). "
                "Post-fit query-to-attribution execution scales linearly O(N) from 0.352 s (5k cells) to 4.693 s (80,000 "
                "query cells; 0.59 s / 10k cells; β conservation ≤ 1.55 × 10⁻¹⁵). Figure 6D summarizes the practical "
                "openkit_decompose_anndata() deployment workflow: analysts select either direct closed-world routing "
                "(2A, enable_ood=False) when reference coverage exceeds >92% with low OOD triggering, or default "
                "open-set spherical gating and multi-cluster substate discovery (2B, enable_ood=True) when atlases omit "
                "lineages or cross platforms, before both pathways enter the unified bilateral support check, Theorem 2 "
                "EB-IUT engine, and three-way clinical attribution report."
            ),
        ],
    ),
    (
        "Discussion",
        [
            (
                "Empirical component ablation: S_insuff abstention, multi-cluster OOD routing, and the bounded role of anchor recentering",
                "Our locked single-thread and five-seed same-model 2×2 factorial ablations (Fig. 1D–E; Tables S43–S45) "
                "and paired two-way versus three-way comparison (Fig. 1B–C; Table S1) disentangle three empirical "
                "mechanisms behind OpenKit without cross-model confounding. First, isolating S_insuff directly removes "
                "unidentifiable single-arm contrasts, lowering emergent-state false calls across 5 of 7 transfer "
                "architectures and halving them in OpenKit (14.3% → 7.0% in Table S1; 13.6% → 6.8% in the single-thread "
                "Table S55 audit). Second, under genuine multi-lineage omission (BMMC Fold A), donor-harmonized "
                "multi-cluster OOD subclustering is the dominant driver of attribution accuracy—slashing FAR@10% from "
                "30.1% (Closed_NoOOD) and 44.2% (1-Bin Unknown; 24.6% two-fold mean) down to 0.5% (0.31% two-fold mean) "
                "under locked single-thread BLAS (and 43.2% → 1.5% on Fold A, 0.9% two-fold mean, under multithreaded "
                "BLAS) inside the identical five-head model, refuting the common heuristic of pooling rejected cells into "
                "one monolithic Unknown bin. Third, across sequencing platforms (10x 3' → Seq-Well, 5-seed paired "
                "trajectories in Fig. 1E; Table S44), query anchor recentering specifically prevents cross-platform "
                "distance-gate saturation (cutting distance OOD 13-fold within the identical model, 23.1% → 1.8%, versus "
                "44-fold overall against RefPCA-Uncal), cuts all-query union OOD from 27.3% to 12.2%, and improves 1-Bin "
                "routing (7.5% → 4.9%, AURC 0.439 → 0.382); however, in the Seq-Well multi-cluster branch, Anchor On "
                "consistently raises FAR@10% from 1.27 ± 0.28% to 2.87 ± 0.61% (slightly above Closed_NoOOD at 2.53%) "
                "across 5/5 seeds while modestly improving or tying Multi-Cluster on GSE155673, demonstrating that "
                "anchor recentering curbs distance-gate saturation whereas optimal downstream routing is cohort-dependent."
            ),
            (
                "Positioning against deep variational transfer, reference-free neighborhoods, abstaining two-way baselines, and complete references",
                "Our 16-method benchmark, complete-reference comparison (Fig. 2E), blinded 96-donor 192-ADT validation "
                "(Fig. S5), and four-method S_insuff audit (Fig. S6) define clear, realistic operating niches rather than "
                "universal dominance. When a same-platform atlas covers every query state cleanly (BMMC Complete_Ref, "
                "Fig. 2E), OpenKit (7.5% mean FAR@10%, AURC 0.361) matches Harmony and scPoli while SingleR (4.4%, "
                "0.351) and GPU scANVI OpenOOD (5.4%, 0.351) achieve lower descriptive error; similarly, on same-platform "
                "10x 3' GSE155673 (both author truth and Pure 39-ADT omission, Fig. 4B), GPU scANVI OpenOOD—empowered by "
                "OpenKit's own OOD subclustering and Theorem 2 engine—leads point estimates (8.3% vs 15.0%; 13.0% vs "
                "16.6%), yet suffers severe power collapse on cross-platform MARS-seq myeloma (1 nominal FDR ≤ 0.05 call "
                "vs 613 for OpenKit) and requires GPU training. On strongly within-state cohorts such as MARS-seq 66d "
                "(#10/16 Complete, #9/13 B-Omit) and Liu 46d (#10/16 AURC, where scANVI OpenOOD slightly Pareto-dominates "
                "Fig. 4C), simpler closed or 1-Bin pipelines achieve competitive AURC, though OpenKit delivers 0.00% FAR "
                "on MARS-seq (613–834 calls) and prevents 68.9% of Whole-cohort PB false calls on Liu 46d. On the blinded "
                "96-donor 192-ADT Stephenson cohort (92.7% covered by Hao 8-state with 0 single-arm states), OpenKit "
                "completed in 32.6 s on CPU (vs 142.4 s GPU scANVI and 52.3 s GPU scAdam) and prevented closed-world "
                "platelet TPM4 leakage, but ranked #9/10 at forced top-10% coverage and established neither superiority "
                "nor ±2.0 pp equivalence under either CanonicalGate (40.00% vs 34.33% OpenKit 1-Bin, 35.00% OpenKit "
                "Closed, 32.67% scAdam 1-Bin [ΔAURC = +0.0423 [+0.0045, +0.0801]], 38.00% scAdam OpenOOD [ΔAURC = "
                "+0.0080 [+0.0009, +0.0151]], 28.67% Whole-cohort PB) or CrossSite (43.00% vs 37.67%–42.00%; Fig. S5B–C). "
                "Conversely, when genuine bilateral donor-support asymmetry exists (Fig. S6; Tables S51–S56), only full "
                "OpenKit Three-Way simultaneously preserves exact total-tissue conservation, eliminates unidentifiable "
                "false attribution on major single-arm compartments (avoiding 2W_DropReNorm's 190/716 false calls and "
                "2W_Shared2IUT's 14.3% leakage on fixed 192-ADT CD14_Mono, and halving BMMC RNA emergent false calls), "
                "and matches 2W_Shared2IUT's 0.00% non-injected FDP in the Table S56 known-injection CD14_Mono stress "
                "test—while transparently trading injected-signal detection (32.07% vs 47.67% in 2W_Shared2IUT) and "
                "nominal FDR ≤ 0.05 sensitivity on extreme single-arm compartments for strict zero-leakage abstention. "
                "Reference-free kNN neighborhood DE (aligned with Milo/miloDE [16, 20]) achieves slightly lower "
                "nine-regime mean FAR@20% (20.80% vs 21.18%) and AURC (0.3920 vs 0.3952), yet degrades in multi-batch "
                "clinical blood (RA 36d: #15/16 at 0.5920 vs OpenKit 0.5639; Liu 46d: 0.2879 vs 0.2788) and cannot "
                "yield a conserved named-state three-way identity. OpenKit thus occupies a well-defined niche: fast "
                "CPU reference-anchored accounting—ranking #1 across all 14 reference-anchored methods on mean FAR@10%, "
                "FAR@20%, and AURC—whenever atlases omit lineages, cross platforms, or face asymmetric donor support, "
                "while advising users to toggle enable_ood=False on >92%-covered same-platform cohorts without S_insuff "
                "states."
            ),
            (
                "Methodological limitations, statistical assumptions, and clinical operating boundaries",
                "Six operational and statistical boundaries warrant explicit acknowledgment. First, our benchmarks "
                "contrast OpenKit primarily against reference-anchored transfer methods and an unstratified Whole-cohort "
                "PB bound rather than de novo clustering plus stratified negative-binomial pseudobulk DE (e.g., Harmony "
                "+ Leiden + muscat/edgeR/limma-voom); OpenKit is designed as a complementary cell-averaged linear CP10K "
                "accounting layer that enforces exact additive conservation rather than a replacement for count-based "
                "within-state DE pipelines. Second, exact additive conservation on the cell-averaged linear CP10K scale "
                "(e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)) entails three structural properties: (a) cells of widely varying "
                "library size (e.g., platelets vs plasmablasts) receive equal unit weight and CP10K normalization is "
                "subject to intracellular compositional closure under extreme immunoglobulin or hemoglobin expression; "
                "(b) summing within-state shifts across S_shared can cancel opposing lineage-specific regulation and "
                "downweight rare states, while proportion-weighted anchors μ_pool absorb interaction terms (Δπ)(Δμ) into "
                "β̂_shift; and (c) unweighted homoscedastic donor OLS ignores unequal donor cell counts and unequal "
                "arm variance under unbalanced designs (e.g., 75:21 in E-MTAB-10026). Third, our O(1) absolute bilateral "
                "support rule (≥ 10 cells and ≥ 2 donors with ≥ 2 cells/arm) is vulnerable to trace RNA misclassification "
                "(~0.019%) at large control-arm scales (n_ctrl ≥ 20, keeping N_Sinsuff_Triggered = 0 across 5/5 RNA "
                "architectures in Table S53) and currently assumes two-group contrasts without per-batch support checks; "
                "proportion-adaptive or posterior-filtered support rules represent a clear next step. Fourth, within-"
                "dataset gene-wise z-scoring (_zscore_cols, axis = 0) and capped k_ood ≤ 4 MiniBatchKMeans subclustering "
                "can over-reject or over-compress when query composition diverges dramatically from the reference—as seen "
                "in cadaveric spine GSE230809 (80.68% union OOD compressed into ≤ 4 clusters, negative replication "
                "ΔR = −0.0885/−0.1367, and a 10-year zero-overlap age gap violating positivity) and surgical GSE153066 "
                "(0.43% OpenKit endothelial assignment vs 5.23% raw PECAM1⁺, 0 FDR ≤ 0.05 genes at n = 16). Fifth, "
                "resampling variance in delete-group jackknives—strictly symmetric in the three retrospective cohorts "
                "and fixed-upstream for GPU comparators in E-MTAB-10026 and LOO-12/13—shows that single-cohort 95% CIs "
                "against strong baselines typically cross zero and ±2 pp equivalence bands (Fig. 4A; Table 2), "
                "underscoring that rigorous evaluation requires multi-cohort consistency, controlled ablations, and "
                "biological decision audits. Finally, small clinical cohorts (n = 11–16) support exploratory screening, "
                "whereas n = 36–96 cohorts enable FDR-controlled discovery (e.g., halving Liu 46d FAR from 24.8% to "
                "11.5%), and in sparse-signal regimes (GSE164378, 85 TP), nominal BH FDR ≤ 0.10 abstention (0 calls, "
                "FAR N/A) prevents Whole-cohort PB's 44 false-heavy calls. Extending OpenKit with weighted/Huber donor "
                "regression, proportion-adaptive S_insuff thresholds, adaptive k_ood selection, and direct integration "
                "with stratified count-GLM pipelines remains an important direction for future work."
            ),
        ],
    ),
    (
        "Conclusions",
        [
            (
                None,
                "OpenKit (openkit-sc) provides a fast, CPU-native open-set attribution framework that formalizes an "
                "explicit identifiability boundary for multi-donor single-cell differential expression—isolating "
                "unidentifiable single-arm cell-state contributions (S_insuff) while separating composition shifts from "
                "covariate-adjusted within-state transcriptional regulation across imperfect atlases and cross-platform "
                "cohorts. By uniting explicit S_insuff abstention, group-blind donor-harmonized multi-cluster OOD "
                "subclustering, dataset-standardized spherical OOD gating with anchor recentering, an exact "
                "covariate-adjusted three-way conservation identity (Theorems 1–2), and Smyth EB 1× IUT dominance "
                "inference—alongside transparent delineation of recall trade-offs, strong baselines, resampling variance, "
                "and high-coverage operating boundaries—OpenKit offers a reproducible accounting framework complementing "
                "stratified pseudobulk differential expression in multi-donor single-cell genomics."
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
                "GSE164378 3' and 5'; Table 1; 40-row input manifest distinguishing Public_Raw_Input vs "
                "Processed_Analysis_Object in Table S45) were curated from public repositories retaining raw integer UMI "
                "matrices: (1) Hao et al. PBMC 3' CITE-seq reference (161,764 cells, 8 donors; Day 0 healthy reference "
                "subsampled to ≤ 2,500 cells per state across 8 major leukocyte lineages—B_Cell, CD14_Mono, CD16_Mono, "
                "CD4_T, CD8_T, DC_pDC, NK, Plasmablast—yielding 15,916 fitted cells in Table S42) [23]; (2) Luecken et "
                "al. BMMC 134-ADT CITE-seq (GSE194122; 90,261 cells, 9 donors across 4 sites, 7 major lineages—B_Lineage, "
                "CD4_T, CD8_T, Erythroid, HSPC, Myeloid_Mono_DC, NK; strict cross-site outer folds with zero test "
                "leakage: Fold A trains on sites 1–2 and tests unseen Donors 6–9 in sites 3–4; Fold B trains on sites "
                "3–4 and tests unseen Donors 2–5 in sites 1–2, excluding donor1 present across sites; 30 combinations = "
                "2 folds × 3 reference regimes × 5 scenarios) [58]; (3) COVID-19 39-ADT CITE-seq (GSE155673; 56,482 "
                "cells, 12 donors) [37]; (4) Wilk et al. Seq-Well COVID-19 (GSE150728; 44,721 cells, 13 donors; "
                "AuthorCoarse13 & AuthorFine20) [36]; (5) Ledergor et al. MARS-seq multiple myeloma (GSE117156; 54,753 "
                "cells, 66 donors; pre-locked retrospective) [38]; (6) Liu et al. 10x 5' v1 COVID-19 (GSE161918; "
                "125,117 cells, 46 donors, ~COVID+Age+Sex; pre-locked retrospective) [47]; (7) multi-batch RA autoimmune "
                "blood (Binvignat et al. [57], CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b; 108,717 "
                "10x 3' v3 PBMCs, 36 donors [18 RA vs 18 matched healthy controls], ~RA+Sex+Stage+Batch; pre-locked "
                "retrospective); (8) Hao et al. 10x 5' 54-ADT paired vaccination assay of the identical eight volunteers "
                "P1–P8 (GSE164378; 49,147 cells, 8 volunteers × Day 0/Day 2, ~Day2+Donor; cross-chemistry sparse control, "
                "deduplicated in the 340 unique-donor total) [23]; (9) Stephenson et al. 10x 5' 192-ADT COVID-19 PBMC "
                "(E-MTAB-10026; 214,362 cells across 96 unique ADT+ baseline donors from balanced Cambridge [36v11] and "
                "Newcastle [39v10] centers after excluding single-arm Sanger and applying a group-blind ≤ 2,500 "
                "cells/donor cap, ~COVID+Site+Sex+Age_z; timestamp-locked blinded external validation, protocol SHA256 = "
                "ffca4b46...; candidate GSE228597 [59] excluded prior to modeling due to 100% case–batch collinearity) "
                "[49]; and (10) nine-cohort human IVDD NP atlas (374,508 cells, 54 distinct donors across 8 disc states "
                "[Chondrocyte/NP subpopulations, Fibro-ECM, Immune/Myeloid, Endothelial_Vascular, Pericyte/Stromal]: "
                "seven surgical 10x 3' scRNA-seq discovery cohorts [GSE165722, GSE251686, GSE199866, GSE205535, "
                "GSE255768, GSE160756, GSE244889; 253,686 cells, 27 donors], external cadaveric GSE230809 [59,943 "
                "cells, 11 donors, 10x 3' NP dissociation], and external surgical 10x 3' scRNA-seq GSE153066 [60,879 "
                "cells, 16 donors]) [39, 48, 60–64]. Full-library CP10K computes total raw library size L_i = "
                "Σ_{all g'} C_{i,g'} across all genes prior to selecting the top 3,000 expressed shared genes: "
                "X_{i,g}^CP10K = 10⁴ · C_{i,g} / max(L_i, 1), and X_{i,g}^log = ln(1 + X_{i,g}^CP10K) (chosen for "
                "transfer stability alongside shifted-logarithm recommendations [65], while donor-level conservation uses "
                "linear X_{i,g}^CP10K)."
            ),
            (
                "Orthogonal zero-RNA surface-protein (ADT) reference definitions",
                "To minimize RNA marker circularity in four CITE-seq benchmarks, cell identities were predicted or gated "
                "strictly from surface-protein antibody features (ADT) with zero RNA input at inference (explicitly "
                "distinguishing deterministic pure-antibody rules from ADT classifiers trained on multimodal author "
                "labels): (i) in BMMC GSE194122 (134-ADT), CLR-transformed ADT features were standardized exclusively on "
                "each outer training fold (clipped to [−8, 8]) to fit an L2 logistic classifier (C = 0.5) against the "
                "curated multimodal 7-lineage annotations (inner leave-one-donor-out for reference labels, outer model "
                "for unseen test donors), while all 16 evaluated methods received only RNA counts; (ii) in GSE155673 "
                "Pure 39-ADT, deterministic zero-RNA lineage gating used strictly CLR-transformed surface antibodies "
                "across 8 leukocyte gates (evaluating both Natural8Ref lacking CD41/CD235a and Omit Mono+B+Plasmablast "
                "where CD14 monocytes, B cells, and plasmablasts are omitted from the RNA reference, alongside "
                "MarkerExcluded filtering removing 158 canonical lineage, mitochondrial, ribosomal, HLA, and IG genes); "
                "(iii) in GSE164378 Pure 54-ADT, longitudinal Day 0 vs Day 2 states were gated exclusively from the "
                "54-antibody panel across all 8 paired donors; and (iv) in blinded E-MTAB-10026 Pure 192-ADT, cell-wise "
                "CLR normalization of 188 non-isotype TotalSeq-C antibodies minus donor-matched isotype baselines drove "
                "two parallel 12-state definitions reported side-by-side to resolve our protocol Section 3 vs Section 5 "
                "discrepancy (68.55% cell concordance): Pure192ADT_CanonicalGate_12State (deterministic pure antibody-"
                "gating rule with zero author labels and zero RNA, protocol §5; augmented with natural AB_CD14 > 0.45 & "
                "AB_SIGLEC1 > 1.0 CD14_Mono_CD169hi for natural S_insuff validation) and Pure192ADT_CrossSite_12State "
                "(cross-site L2 logistic protein classifier Cambridge ↔ Newcastle using zero RNA features but trained on "
                "author cluster labels, protocol §3; Supplementary Notes S5–S6; Tables S46–S54)."
            ),
            (
                "Five-head calibrated ensemble, anchor-recentered spherical OOD gate, and RefPCA-Uncal ablation (transfer.py)",
                "Verbatim to frozen openkit_sc/transfer.py:87–364 (Table 5), OpenKitTransferModel selects H = 1,200 "
                "shared HVGs by reference variance on X^log (fallback to all shared genes if G < 1,200) and fits five "
                "group-blind transfer heads (zero disease labels). Column-wise standardization _zscore_cols(X) standardizes "
                "each gene column across cells within the given dataset (axis = 0, subtracting column mean and dividing "
                "by column SD + 10⁻⁶, clipped to [−8, 8]), while _row_l2_normalize(X) normalizes each cell vector to unit "
                "L2 norm (axis = 1): (G1, cosine_uncentered) row-L2-normalized uncentered HVG class centroids; (G2, "
                "cosine_zscored) within-dataset gene-wise z-scored, row-L2-normalized HVG class centroids; (G3, "
                "logreg_selfz_sph) L2 logistic regression (C = 2.0, max_iter = 300) on TruncatedSVD (n_pcs = min(40, H−1, "
                "N−1)) of within-dataset gene-wise z-scored expression followed by dataset-wise PC column standardization "
                "(axis = 0) and row L2-normalization (axis = 1); (G4, mlp_selfz_sph) two-layer MLP ((64, 32), alpha = "
                "10⁻², max_iter = 80, early stopping) on the same spherical PCA features; and (G5, logreg_ref_pca) L2 "
                "logistic regression (C = 0.5) on reference-standardized PCA (using reference gene and PC means/SDs; "
                "G3–G5 trained on up to 15,000 class-balanced reference cells). Reference donors are partitioned into "
                "min(n_ref_donors, 4) donor folds to fit scalar NLL calibration temperatures T_g (log T_g ∈ [−2, 5]) per "
                "head and to collect out-of-donor spherical cosine distances d_cos(i) = 0.5(1 − max_k cos(z_self_unit(i), "
                "C_pca_unit[k])) + 0.5(1 − max_k cos(x_self_unit(i), C_2[k])). From pooled out-of-donor distances, "
                "OpenKit computes m_ref = median, MAD_ref = max(1.4826 · MAD, 10⁻³), pooled 98th percentile q_ref = "
                "quantile(oof_d_cos, 0.98), and tail multiplier z_ref = max((q_ref − m_ref)/MAD_ref, 2.0). At query "
                "prediction, G1–G4 average into p_inv, group-blind agreement a = mean(argmax p_inv == argmax p_ref) sets "
                "w_ref = clip((a − 0.55)/0.30, 0, 1) × 0.20, and p_ens = (1 − w_ref) p_inv + w_ref p_ref. High-confidence "
                "query anchors A = {i : max_k p_ens(i,k) ≥ 0.70} (when enable_anchor_recenter = True and |A| ≥ 200) yield "
                "m_anc = median(d_cos[A]), MAD_anc = max(1.4826 · MAD(d_cos[A]), MAD_ref), and τ_query = max(q_ref, "
                "m_anc + z_ref · MAD_anc) (else τ_query = q_ref). Query cell i enters the all-query union OOD set iff "
                "d_cos(i) > τ_query or max_k p_ens(i,k) < 0.55 (Supplementary Note S2). For direct ablation of "
                "dataset-standardized spherical gating and moderated inference, RefPCA-Uncal standardizes query HVGs "
                "using fixed reference gene means/SDs, computes un-recentered Euclidean distance in reference PCA space "
                "against a reference quantile threshold, and scores within-state dominance with an uncalibrated "
                "bootstrap z-score heuristic (Score > 2.0 in Fig. S1C)."
            ),
            (
                "Group-blind donor-harmonized OOD subclustering (pipeline.py)",
                "Verbatim to frozen openkit_sc/pipeline.py (Table 5), OpenKit discards zero query cells and never "
                "accesses condition labels during transfer, OOD gating, or subclustering. Whenever N_ood ≥ 100 "
                "(min_ood_cells = 100), OOD cells select up to min(800, G) top dispersed genes within OOD, standardize "
                "features, compute TruncatedSVD with n_pc = min(15, N_ood − 1, n_hvg − 1) (at most 15 PCs), apply "
                "donor-only Harmony batch correction (max_iter_harmony = 8) whenever ≥ 2 unique donors (or pair_ids) "
                "occur among OOD cells [22], and partition into nc = min(4, max(1, N_ood // 200)) subclusters "
                "(min_cells_per_cluster = 200) using MiniBatchKMeans (n_init = 5, batch_size = 2,048, fixed seed), "
                "yielding K_open = K_ref + nc mutually exclusive states. When N_ood < 100, no OOD clusters are added "
                "(K_open = K_ref)."
            ),
            (
                "Theorem 1 & Theorem 2: Exact donor-level conservation and covariate-adjusted linear projection (inference.py)",
                "Verbatim to frozen openkit_sc/inference.py (Table 5), let d ∈ {1, ..., D} index donors with condition "
                "c_d ∈ {0, 1}, soft/hard state weights W_{i,k} (Σ_k W_{i,k} = 1), donor state proportions π_{d,k}, and "
                "cell-averaged full-library CP10K pseudobulk expression e_d(g) = Σ_k π_{d,k} μ_{d,k}(g). State k enters "
                "S_shared iff both arms have total cell weight ≥ 10.0, group-mean proportion ≥ min_group_prop, AND at "
                "least min(2, n_arm) donors each contribute ≥ 2.0 cells (min_donor_cell_weight = 2.0); remaining states "
                "enter S_insuff. Defining group-blind pooled anchors q_pool[k] = mean_d(π_{d,k}), μ_pool[k,g] = "
                "mean_d(π_{d,k} μ_{d,k}(g)) / max(q_pool[k], 10⁻¹²), baseline E_0(g) = Σ_{k ∈ S_shared} q_pool[k] "
                "μ_pool[k,g], and pooled scaling denominator s_pool(g) = mean_d(e_d(g)) + 0.1 (EPS_CP10K = 0.1), "
                "Theorem 1 defines Y_d^tot(g) = (e_d(g) − E_0(g)) / s_pool(g), Y_d^shift(g) = [Σ_{k ∈ S_shared} "
                "(π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g), Y_d^within(g) = [Σ_{k ∈ S_shared} π_{d,k} "
                "(μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g), and Y_d^unident(g) = [Σ_{k ∈ S_insuff} π_{d,k} μ_{d,k}(g)] / "
                "s_pool(g), satisfying Y_d^tot(g) ≡ Y_d^shift(g) + Y_d^within(g) + Y_d^unident(g) pointwise for every "
                "donor d and gene g. Theorem 2: For any full-rank donor design matrix X ∈ ℝ^{D × p} containing "
                "intercept, condition column, and arbitrary covariates Z (age, sex, batch, or paired donor indicators), "
                "applying the common pseudoinverse OLS projection P_X = (X^T X)^+ X^T yields exact conservation "
                "β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) to IEEE-754 machine precision "
                "(≤ 1.24 × 10⁻¹⁴ across all tested designs; Fig. S1B). Operating on the cell-averaged linear CP10K "
                "scale (scaled per gene by s_pool) rather than a nonlinear log or negative-binomial link is "
                "mathematically required for exact additive conservation across states; finite-sample donor variance is "
                "stabilized across genes via Smyth empirical Bayes shrinkage below."
            ),
            (
                "Empirical Bayes moderated-t inference, Berger 1× IUT dominance, matched two-way baselines, and evaluation metrics",
                "Verbatim to inference.py:482–523, residual variances s_m²(g) (df = D − p) across active genes "
                "(mean_d e_d(g) > 0.05) undergo Smyth empirical Bayes shrinkage [54] yielding moderated t-statistics "
                "with df_tot = d_0 + df. To test strict 1× magnitude dominance |β_within(g)| > max(|β_shift(g)|, "
                "|β_unident(g)|), OpenKit fits Smyth EB moderated-t tests on the exact paired donor linear contrasts "
                "Y_d^within − Y_d^shift and Y_d^within + Y_d^shift (and Y_d^within ± Y_d^unident whenever S_insuff is "
                "non-empty), evaluates positive and negative half-space intersection p-values p_w,pos(g) = "
                "max(p_{W−S>0}, p_{W+S>0}, ...) and p_w,neg(g) = max(p_{−(W+S)>0}, p_{−(W−S)>0}, ...), and computes "
                "p_dom,within(g) = clip(2 · min(p_w,pos(g), p_w,neg(g)), 0, 1) directly (symmetrically for β_shift)—"
                "passing p_dom,within directly to Benjamini–Hochberg FDR adjustment across active genes [66] (because "
                "W − S > 0 ∧ W + S > 0 entails W > |S| ≥ 0, no separate outer max with marginal p_within is applied in "
                "inference.py:518). For independent S_insuff validation (Tables S51–S55), three matched two-way baselines "
                "held W, X, and the Smyth EB-IUT scoring transform identical: 2W_Forced forces all K_open states into "
                "S_shared (S_insuff = ∅); 2W_DropReNorm removes S_insuff cells and renormalizes π_{d,k} over S_shared "
                "before running two-way decomposition; and 2W_Shared2IUT retains un-renormalized π_{d,k} over S_shared "
                "and omits Y_d^unident from Berger's IUT (breaking total conservation when S_insuff ≠ ∅). Separate from "
                "the 1× statistical IUT, the benchmark reference-truth labeler (inference.py:730–745) assigns ground-"
                "truth classes on the same linear CP10K estimand using a 1.5× / 1.25× evaluation margin (mag_thresh = "
                "0.15): Composition if |β_shift| ≥ 0.15 and > 1.5 max(|β_within|, |β_unident|); Within if |β_within| ≥ "
                "0.15 and > 1.5 max(|β_shift|, |β_unident|); Unidentifiable if |β_unident| ≥ 0.15 and > 1.25 max("
                "|β_shift|, |β_within|); Null if all three < 0.075; Mixed otherwise. Tie-safe Risk–Coverage "
                "(inference.py:805–878; selective-classification AURC [67]) ranks active genes by descending dominance "
                "confidence via stable mergesort, replaces tied-score blocks by their exact block-mean false attribution "
                "rate (FAR, fraction of called genes whose predicted class disagrees with reference truth), reports "
                "FAR@10% and FAR@20% at pre-specified 10% and 20% reporting coverages, and integrates AURC via "
                "trapezoidal quadrature across 40 evenly spaced coverage points (5%–100%). In the S_insuff benchmark, "
                "PureWithin_Rec20 and PureWithin_WTop20 measure recall strictly among true Within genes inside the joint "
                "top-20% budget and within-score top-20% ranking respectively, while Indep_WTop20 replaces the three-way "
                "truth labeler with an independent non-circular stratified per-state donor-OLS meta-contrast across "
                "shared states (zero OpenKit three-way formula)."
            ),
            (
                "Known-injection semi-synthetic stress test and Spine IVDD pre-locked replication protocol",
                "For the 20-replicate known-injection stress test (Table S56), each replicate retained the exact real "
                "96-donor E-MTAB-10026 covariate matrix (~COVID + Site + Sex + Age_z) and empirical 12-state donor "
                "proportions (including active real composition shifts and case-only S_insuff Plasmablast or CD14_Mono "
                "compartments), generated baseline state-specific log-normal donor expression with realistic lineage "
                "specificity across 3,000 genes, left 80% (2,400 genes) strictly non-injected (δ_within ≡ 0 across all "
                "shared states), and injected a 1.45× multiplicative within-state fold change in 20% (600 genes); "
                "empirical non-injected FDP was defined as N_called(non-injected) / max(N_called(all), 1) at nominal BH "
                "FDR ≤ 0.05 (with N_called = 0 recorded as 0.00% FDP and 0.0 calls/run). For the Spine IVDD clinical "
                "stress test (Fig. 5; Table S31), a pre-locked discovery consensus model (SHA256 = 28273433...) trained "
                "on three multi-donor surgical discovery cohorts (GSE165722, GSE251686, GSE244889) was evaluated on "
                "unseen cadaveric GSE230809 (n = 11) via ΔR—the difference in gene-wise Pearson correlation r between "
                "discovery and external degeneration log-effect profiles achieved by OpenKit's within-state estimate "
                "minus either all-cell unstratified pseudobulk (All-Cell) or conventional log2 pseudobulk (Conv. Log2)—"
                "with pre-specified replication pass criteria requiring ΔR ≥ +0.10 and simultaneous donor-bootstrap 95% "
                "CI > 0, alongside two sensitivity slices excluding trauma-control GSE165722 (Sens. 1) or age-imbalanced "
                "GSE244889 (Sens. 2)."
            ),
            (
                "Comparator suite, resampling symmetry, BLAS verification scope, and reproducibility",
                "All 16 master-benchmark methods—plus scAdam (scParadise 1.2.0 [32], evaluated in both native 1-Bin "
                "Unknown and OpenKit multi-cluster OpenOOD variants on blinded E-MTAB-10026)—shared identical "
                "full-library CP10K inputs, 3,000 expressed genes, covariate designs, and (for all state-anchored "
                "methods) OpenKit's exact Theorem 2 EB-IUT backend (implemented in Python/SciPy [68]). GPU scPoli "
                "[29, 31], scANVI via scvi-tools [30, 69], and scAdam [32] ran on a single NVIDIA RTX 5090 (32 GB VRAM), "
                "while Whole-cohort PB [5, 54] and reference-free kNN Neighborhood DE [20] (24 donor-harmonized soft "
                "neighborhoods) completed the suite. Because multithreaded BLAS floating-point reduction can perturb "
                "~0.01% of cells near the max p_ens = 0.55 OOD boundary, our same-model 2×2 ablations (Tables S43–S44), "
                "blinded E-MTAB-10026 validation (Tables S46–S50), known-injection stress test (Table S56), and portable "
                "/tmp verification script pin single-thread BLAS (OMP/OPENBLAS/MKL/NUMEXPR = 1). Exact array-level "
                "bitwise repeatability (max |diff| = 0.0 in d_cos and p_ens) was verified on the bundled real human BMMC "
                "Fold A fixture, and exact FAR@10% repeatability (max |diff| = 0.0) on locked Wilk seed=42 (the full "
                "historical 16-method benchmark suite was not re-executed under single-thread BLAS). Complete runtime "
                "versions and 40-row SHA256 hashes for all ten assay cohorts are archived in Table S45."
            ),
            (
                None,
                "Whenever N_Called = 0 at nominal BH FDR ≤ 0.05 or ≤ 0.10 (e.g., GSE164378), empirical FAR is reported "
                "as N/A rather than 0%. Paired uncertainty used leave-one-donor-out (n = 12–13) or stratified "
                "delete-group jackknife (22×3d MARS-seq, 23×2d Liu, 18×2d RA, and 21 Site×Status blocks in E-MTAB-10026) "
                "[70]: in all three retrospective cohorts, OpenKit, Harmony, and CellTypist (majority_voting=True) all "
                "re-ran from scratch inside every block; in Wilk/GSE155673 LOO-12/13 and E-MTAB-10026 10-method "
                "jackknives, OpenKit, 1-Bin, Closed, Harmony, and CellTypist (where included) re-ran query transfer and "
                "clustering per block whereas cell-wise Scanpy/SingleR (in LOO-12/13) and GPU scANVI, scPoli, and "
                "scAdam sliced full-cohort upstream predictions with Theorem 2 recomputed per block (explicitly flagged "
                "in Table 2). In the independent S_insuff validation (Tables S51–S55), cell labels W, covariate matrix "
                "X, and the exact t_dom scoring transform were 100% frozen and symmetric across every block, with "
                "zero-positive denominators strictly reported as N/E. Frozen openkit-sc (core SHA256 = "
                "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29), all 56 Supplementary Tables, "
                "pre-locked validation protocols, compact SHA256-verified sufficient-statistics fixtures for "
                "E-MTAB-10026 (96d), Wilk (13d), and BMMC CaseOnly_EmergentState, standalone validation and "
                "known-injection stress-test scripts, the formal claims-to-table traceability matrix, and the 8-check "
                "single-thread /tmp verification suite ship in the openkit-sc release archive "
                "(https://github.com/babarose2023/openkit-sc; https://doi.org/10.5281/zenodo.24688734)."
            ),
        ],
    ),
    (
        "Additional files",
        [
            (
                None,
                "Additional file 1 (Additional_file_1_Supplementary_Information.pdf): Supplementary Notes S1–S7 "
                "(mathematical proofs of Theorems 1–2, five-head ensemble & 5-seed ablation, orthogonal ADT gating, "
                "Spine IVDD pre-locked replication boundary, blinded E-MTAB-10026 protocol conflict disclosure, "
                "S_insuff four-method & known-injection stress-test notes, and guide to Supplementary Tables S1–S56) "
                "and Supplementary Figures S1–S6."
            ),
            (
                None,
                "Additional file 2 (Additional_file_2_Supplementary_Tables_S1_to_S56.xlsx): Complete zero-truncation "
                "Excel workbook containing README_Index and all 56 audited data tables (Supplementary Tables S1–S56, "
                "including 10-cohort input hashes in Table S45, blinded E-MTAB-10026 audits in Tables S46–S50, "
                "independent four-method S_insuff validation in Tables S51–S55, and 20-replicate known-injection "
                "misattribution stress test in Table S56)."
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
                "GSE160756, GSE244889, GSE230809, and GSE153066; raw/processed input hashes in Supplementary Table S45). "
                "Frozen openkit-sc source code (MIT license), CLI tools, all 56 Supplementary Tables (Additional file 2), "
                "real-data BMMC Fold A fixture, compact sufficient-statistics fixtures for E-MTAB-10026 (96 donors), "
                "Wilk (13 donors), and BMMC CaseOnly_EmergentState, pre-locked validation protocols, standalone "
                "known-injection stress-test script, formal claims-to-table traceability matrix, and the self-contained "
                "8-check isolated /tmp verification entry point (bash reproduce_final_independent_verify.sh; standalone "
                "command python scripts/reproduce_sinsuff_external_validation.py --bundle-dir .) are openly archived "
                "in the openkit-sc release (v2.0.0; GitHub repository: https://github.com/babarose2023/openkit-sc; "
                "permanent Zenodo archive: https://doi.org/10.5281/zenodo.24688734)."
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
FIGURE_LEGENDS_EN = [
    (
        "Figure 1. OpenKit architecture, S_insuff isolation rationale, empirical three-way gain, and same-model 2×2 ablations.",
        "(A) Four-stage openkit-sc pipeline (exact thresholds in Table 5): (1) annotated reference (K_ref, 1,200 HVGs) and multi-donor query cohorts (full-library CP10K, design X = [1, cond, Z]); (2) five-head spherical OOD gating (G1–G5, pooled q_ref with anchor recentering, d_cos > τ_query or max p_ens < 0.55); (3) group-blind donor-Harmony OOD subclustering (N_ood ≥ 100, ≤ 15 PCs, k_ood ≤ 4; zero cells deleted) and bilateral donor support split (S_shared: both arms ≥ 10 cells, ≥ min_group_prop, and ≥ min(2, n_arm) donors ≥ 2 cells vs S_insuff); and (4) conserved three-way attribution (≤ 1.24 × 10⁻¹⁴) with Smyth EB 1× IUT, isolating β̂_unident (S_insuff) while abstaining on specific attribution. "
        "(B) Conceptual example of a case-only emergent state (S3*, +2.0) for an S3*-exclusive marker (μ_S1 = μ_S2 = 0): forced two-way decomposition leaks unidentifiable signal (illustrative +1.0 / +1.0 split), whereas OpenKit isolates S3* inside β̂_unident for clean abstention. "
        "(C) Paired two-way (red) versus three-way (navy) emergent false calls @20% on BMMC CaseOnly_EmergentState (5/7 architectures reduced; closed-set SingleR and Hard LogReg unchanged; Table S1; unified single-thread 4-method audit in Table S55). "
        "(D) Single-thread locked BMMC 16-omission same-model ablation across four 2×2 configurations plus Closed_NoOOD (Table S43). "
        "(E) Five-seed paired Wilk Seq-Well anchor-recentering trajectories (Table S44): top, distance-gate OOD (23.1% → 1.8%) and union OOD (27.3% → 12.2%); bottom, 1-Bin FAR@10% (7.5% → 4.9%, ↓) versus Multi-Cluster FAR@10% (1.3% → 2.9%, ↑ across 5/5 seeds; dashed reference Closed_NoOOD = 2.5%)."
    ),
    (
        "Figure 2. Fold-stratified omission, open-set routing, and complete-reference comparison in human bone marrow (BMMC).",
        "(A) Unseen-donor Fold A (Donors 6–9; n = 4,515) UMAP under Myeloid* + B* omission (134-ADT CLR ground truth; open circles mark live OpenKit OOD calls). "
        "(B) Row-normalized Fold A confusion matrix (%) with exact lineage counts (n = 236–1,576): omitted B* (79%) and Myeloid* (67%, with 28% HSPC spillover) route to OOD subclusters, modeled Erythroid, HSPC, and NK retain 85%–93% diagonal fidelity, and ambiguous naive CD4/CD8 T cells (42%–43%) route to OOD_2. "
        "(C) Fold-stratified 16-omission FAR@10% across 10 reference-anchored methods (Fold A filled circles, Fold B open diamonds; † same-batch RTX 5090 GPU comparators; Tables S4–S5). "
        "(D) Fold-stratified 16-omission Risk–Coverage curves across 10%–50% coverage (Fold A solid, where OpenKit is lowest; Fold B dashed, where Harmony and scANVI OpenOOD converge slightly lower). "
        "(E) Descriptive complete-reference comparison (10 Complete_Ref combos, zero omitted lineages; SingleR 4.4% and scANVI OpenOOD 5.4% lower than OpenKit 7.5%) on the identical FAR@10% scale and 10-method ordering as Panel C."
    ),
    (
        "Figure 3. Cross-platform OOD gate comparison, five-transition audit, specificity, and paired jackknife forests.",
        "(A) 2×2 shared-UMAP comparison on Wilk Seq-Well PBMC mapped from the 10x 3' reference (columns: uncalibrated RefPCA-Uncal vs OpenKit; rows: Distance Gate vs Union OOD; stratified 18,344-cell display cache preserving 100% of rare/unmodeled cells, full-cohort 44,721-cell rates in titles; OpenKit Union separates distance-gated modeled cells [navy, n = 149], confidence-only modeled cells [sky blue, n = 1,191], and unmodeled lineages [orange]). "
        "(B) Five-transition dual-metric audit plotting distance-gate OOD (solid) and all-query union OOD (open; *external cohorts; Vacc. 5' RefPCA Union N/A; Table S6). "
        "(C) Wilk per-lineage OpenKit OOD enrichment placing all four unmodeled lineages top-4 (Table S7). "
        "(D) Side-by-side leave-one-donor-out ΔFAR forests at 10% (left, navy) and 20% (right, orange) coverage across Wilk (n = 13) and GSE155673 (n = 12); open arrowheads (←/→) denote clipped bounds with exact unbounded normal-approximation brackets printed inline (full intervals in Table 2)."
    ),
    (
        "Figure 4. External jackknife audit, orthogonal 39-ADT benchmark, and Liu 46-donor COVID-19 attribution.",
        "(A) Full-width paired ΔAURC 95% CI forest across three pre-locked retrospective external cohorts (MARS-seq 66d, Liu 46d, RA 36d; symmetric per-block re-runs), Pure 39-ADT omission, and blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; showing both CanonicalGate and CrossSite; †GPU scANVI/scAdam upstream predictions fixed from full cohort, Theorem 2 recomputed per block; Tables S37–S39, S47): retrospective CIs cross zero while E-MTAB CanonicalGate vs scAdam 1-Bin (+0.0423 [+0.0045, +0.0801], red) lies strictly above zero (full 192-ADT & S_insuff audits in Figs. S5–S6). "
        "(B) Orthogonal GSE155673 Pure 39-ADT zero-RNA MarkerExcluded benchmark comparing multi-lineage omission (colored bars; scANVI OpenOOD 13.0%, OpenKit 16.6%) against coarse 8-gate natural truth lacking CD41/CD235a (gray bars). "
        "(C) Liu 46d (~COVID + age + sex) nominal BH FDR ≤ 0.05 empirical FAR vs recall frontier across all 12 labeled methods (scANVI OpenOOD slightly Pareto-dominating OpenKit). "
        "(D) Liu 46d reference attribution quadrant confirming 785 within-state DE genes (navy), preventing 226/328 Whole-cohort PB false calls (orange), and correctly excluding 8/8 pure composition-shift genes (red diamonds)."
    ),
    (
        "Figure 5. Clinical stress test in nine-cohort human intervertebral disc degeneration (374,508 cells, 54 donors).",
        "(A) Seven-cohort surgical discovery NP atlas UMAP (253,686 QC cells, eight states). "
        "(B) Two-part raw-UMI endothelial audit (Table S35): top, raw PECAM1⁺ detection (% of cohort QC cells with n/N denominators) contrasting sparse cadaveric GSE230809 (0.03%) against surgical discovery (4.23%) and surgical GSE153066 (5.23%); bottom, pooled cell-level Endothelial assignments comparing uncentered closed transfer in GSE230809 (88.1% pooled; 84.4%/89.5% by arm) against OpenKit dataset-standardized closed (8.2%) and open-set (1.15% in GSE230809, 0.43% in GSE153066). "
        "(C) Pre-locked SHA256 external replication boundary on GSE230809 (primary 95% CIs cross 0 below +0.10; Sens. 1–2 point estimates only; Table S31). "
        "(D) Exact donor age distributions showing a 10-year zero-overlap gap in GSE230809 (left; Table S36) and ~Deg + Age Theorem 2 confounding instability (right: 804 → 449 nominal p_dom < 0.05 genes; 0 FDR ≤ 0.05). "
        "(E) Exploratory ~Deg + Age + Sex Theorem 2 decomposition (dimensionless s_pool-scaled β̂) of top six protein-coding HGNC genes in GSE153066 (nominal p_dom = 0.015–0.020; all BH FDR = 1.00)."
    ),
    (
        "Figure 6. Sparse paired control, nine-regime Pareto frontier, CPU scaling, and deployment workflow.",
        "(A) Cross-chemistry paired longitudinal vaccination control (GSE164378 5' 54-ADT, same 8 Hao volunteers P1–P8, N_TruePos = 85/3,000): top status strip separates nominal BH FDR ≤ 0.10 zero-call methods (0 calls, empirical FAR N/A; conservation 1.85 × 10⁻¹⁵) from the 0% FAR baseline below; dashed teal line marks the 71.7% forced top-10% lower bound, whereas Whole-cohort PB makes 44 calls at 63.6% empirical FAR (Table S24). "
        "(B) Nine-regime mean FAR@10% versus mean AURC Pareto frontier across 15 methods (Whole-cohort PB off-scale at 39.3%, 0.563; Table 3; Figs. S1A, S2). "
        "(C) Post-fit linear O(N) CPU scaling (5k–80k query cells in 4.69 s; 0.59 s/10k) with one-time reference-fit cost inset (10k Liu: 9.36 s; 15.9k Hao: 14.95 s; Table 4; Tables S41–S42). "
        "(D) Practical deployment workflow (openkit_decompose_anndata): analysts select closed routing (2A, enable_ood=False) on >92%-covered references or default open-set spherical gating and multi-cluster substate discovery (2B, enable_ood=True) under omitted lineages or platform shifts before entering the unified three-way engine (≤ 1.24 × 10⁻¹⁴) and three attribution outcomes."
    ),
]

# Full 70 references in verified BMC 6-author Vancouver format (will be auto-renumbered 1->70 in exact order of first citation!)
REFERENCES_EN = [
    "1. Stuart T, Satija R. Integrative single-cell analysis. Nat Rev Genet. 2019;20:257–272.",
    "2. Lähnemann D, Köster J, Szczurek E, McCarthy DJ, Hicks SC, Robinson MD, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31.",
    "3. Heumos L, Schaar AC, Lance C, Litinetskaya A, Drost F, Zappia L, et al. Best practices for single-cell analysis across modalities. Nat Rev Genet. 2023;24:550–572.",
    "4. Rood JE, Maartens A, Hupalowska A, Teichmann SA, Regev A. Impact of the Human Cell Atlas on medicine. Nat Med. 2022;28:2486–2496.",
    "5. Crowell HL, Soneson C, Germain PL, Calini D, Collin L, Raposo C, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun. 2020;11:6077.",
    "6. Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021;12:5692.",
    "7. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021;12:738.",
    "8. Murphy AE, Skene NG. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun. 2022;13:7851.",
    "9. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550.",
    "10. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139–140.",
    "11. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29.",
    "12. Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47.",
    "13. Lun ATL, Marioni JC. Overcoming confounding plate effects in differential expression analyses of single-cell RNA-seq data. Biostatistics. 2017;18:451–464.",
    "14. Soneson C, Robinson MD. Bias, robustness and scalability in single-cell differential expression analysis. Nat Methods. 2018;15:255–261.",
    "15. Büttner M, Ostner J, Müller CL, Theis FJ, Schubert B. scCODA is a Bayesian model for compositional single-cell data analysis. Nat Commun. 2021;12:6876.",
    "16. Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC. Differential abundance testing on single-cell data using k-nearest neighbor graphs. Nat Biotechnol. 2022;40:245–253.",
    "17. Zhao J, Jaffe A, Li H, Lindenbaum O, Sefik E, Jackson R, et al. Detection of differentially abundant cell subpopulations in scRNA-seq data. Proc Natl Acad Sci USA. 2021;118:e2100293118.",
    "18. Burkhardt DB, Stanley JS, Tong A, Perdigoto AL, Gigante SA, Herold KC, et al. Quantifying the effect of experimental perturbations at single-cell resolution. Nat Biotechnol. 2021;39:619–629.",
    "19. Mangiola S, Roth-Schulze AJ, Trussart M, Zozaya-Valdés E, Ma M, Gao Z, et al. sccomp: robust differential composition and variability analysis for single-cell data. Proc Natl Acad Sci USA. 2023;120:e2203828120.",
    "20. Missarova A, Dann E, Rosen L, Satija R, Marioni J. Leveraging neighborhood representations of single-cell data to achieve sensitive DE testing with miloDE. Genome Biol. 2024;25:189.",
    "21. Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019;177:1888–1902.",
    "22. Korsunsky I, Millard N, Fan J, Slowikowski K, Zhang F, Wei K, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16:1289–1296.",
    "23. Hao Y, Hao S, Andersen-Nissen E, Mauck WM, Zheng S, Butler A, et al. Integrated analysis of multimodal single-cell data. Cell. 2021;184:3573–3587.",
    "24. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.",
    "25. Aran D, Looney AP, Liu L, Wu E, Fong V, Hsu A, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. Nat Immunol. 2019;20:163–172.",
    "26. Domínguez Conde C, Xu C, Jarvis LB, Rainbow DB, Wells SB, Gomes T, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science. 2022;376:eabl5197.",
    "27. Kang JB, Nathan A, Weinand K, Zhang F, Millard N, Rumker L, et al. Efficient and precise single-cell reference atlas mapping with Symphony. Nat Commun. 2021;12:5890.",
    "28. Hao Y, Stuart T, Kowalski MH, Choudhary S, Hoffman P, Hartman A, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42:293–304.",
    "29. Lotfollahi M, Naghipourfar M, Luecken MD, Khajavi M, Büttner M, Wagenstetter M, et al. Mapping single-cell data to reference atlases by transfer learning. Nat Biotechnol. 2022;40:121–130.",
    "30. Xu C, Lopez R, Mehlman E, Regier J, Jordan MI, Yosef N. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. Mol Syst Biol. 2021;17:e9620.",
    "31. De Donno C, Hediyeh-Zadeh S, Moinfar AA, Wagenstetter M, Zappia L, Lotfollahi M, et al. Population-level integration of single-cell datasets enables multi-scale analysis across samples. Nat Methods. 2023;20:1683–1692.",
    "32. Chechekhina E, Shcherbakova L, Vigovskiy M, Tukhvatulin A, Logunov D, Tychinin D, et al. scParadise: tunable, highly accurate multi-level cell type annotation, unknown cell type identification, and modality imputation. Nucleic Acids Res. 2026;54:gkag612.",
    "33. Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, et al. A comparison of automatic cell identification methods for single-cell RNA sequencing data. Genome Biol. 2019;20:194.",
    "34. Michielsen L, Lotfollahi M, Strobl D, Sikkema L, Reinders MJT, Theis FJ, et al. Single-cell reference mapping to construct and extend cell-type hierarchies. NAR Genom Bioinform. 2023;5:lqad070.",
    "35. Lotfollahi M, Hao Y, Theis FJ, Satija R. The future of rapid and automated single-cell data analysis using reference mapping. Cell. 2024;187:2343–2358.",
    "36. Wilk AJ, Rustagi A, Zhao NQ, Roque J, Martínez-Colón GJ, McKechnie JL, et al. A single-cell atlas of the peripheral immune response in patients with severe COVID-19. Nat Med. 2020;26:1070–1076.",
    "37. Arunachalam PS, Wimmers F, Mok CKP, Perera RAPM, Scott M, Hagan T, et al. Systems biological assessment of immunity to mild versus severe COVID-19 infection in humans. Science. 2020;369:1210–1220.",
    "38. Ledergor G, Weiner A, Zada M, Wang SY, Cohen YC, Gatt ME, et al. Single cell dissection of plasma cell heterogeneity in symptomatic and asymptomatic myeloma. Nat Med. 2018;24:1867–1876.",
    "39. Gan Y, He J, Zhu J, Xu Z, Wang Z, Yan J, et al. Spatially defined single-cell transcriptional profiling characterizes diverse chondrocyte subtypes and nucleus pulposus progenitors in human intervertebral discs. Bone Res. 2021;9:37.",
    "40. Schulte-Schrepping J, Reusch N, Paclik D, Baßler K, Schlickeiser S, Zhang B, et al. Severe COVID-19 is marked by a dysregulated myeloid cell compartment. Cell. 2020;182:1419–1440.",
    "41. Kitagawa EM. Components of a difference between two rates. J Am Stat Assoc. 1955;50:1168–1194.",
    "42. Oaxaca R. Male–female wage differentials in urban labor markets. Int Econ Rev. 1973;14:693–709.",
    "43. Blinder AS. Wage discrimination: reduced form and structural estimates. J Hum Resour. 1973;8:436–455.",
    "44. Mereu E, Lafzi A, Moutinho C, Ziegenhain C, McCarthy DJ, Álvarez-Varela A, et al. Benchmarking single-cell RNA-sequencing protocols for cell atlas building. Nat Biotechnol. 2020;38:747–755.",
    "45. Luecken MD, Büttner M, Chaichoompu K, Danese A, Interlandi M, Mueller MF, et al. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods. 2022;19:41–50.",
    "46. Tran HTN, Ang KS, Chevrier M, Zhang X, Lee NYS, Goh M, et al. A benchmark of batch-effect correction methods for single-cell RNA sequencing data. Genome Biol. 2020;21:12.",
    "47. Liu C, Martins AJ, Lau WW, Rachmaninoff N, Chen J, Imberti L, et al. Time-resolved systems immunology reveals a late juncture linked to fatal COVID-19. Cell. 2021;184:1836–1857.",
    "48. Cherif H, Mannarino M, Pacis AS, Ragoussis J, Rabau O, Ouellet JA, et al. Single-cell RNA-seq analysis of cells from degenerating and non-degenerating intervertebral discs from the same individual reveals new biomarkers for intervertebral disc degeneration. Int J Mol Sci. 2022;23:3993.",
    "49. Stephenson E, Reynolds G, Botting RA, Calero-Nieto FJ, Morgan MD, Tuong ZK, et al. Single-cell multi-omics analysis of the immune response in COVID-19. Nat Med. 2021;27:904–916.",
    "50. Neufeld A, Gao LL, Popp J, Battle A, Witten D. Inference after latent variable estimation for single-cell RNA sequencing data. Biostatistics. 2024;25:270–287.",
    "51. Song D, Wang Q, Yan G, Liu T, Sun T, Li JJ. PseudotimeDE: inference of differential gene expression along cell pseudotime with well-calibrated p-values from single-cell RNA sequencing data. Genome Biol. 2021;22:124.",
    "52. Hendrycks D, Gimpel K. A baseline for detecting misclassified and out-of-distribution examples in neural networks. Proc Int Conf Learn Represent (ICLR). 2017.",
    "53. Sun Y, Ming Y, Zhu X, Li Y. Out-of-distribution detection with deep nearest neighbors. Proc Int Conf Mach Learn (ICML). 2022;162:20827–20840.",
    "54. Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article 3.",
    "55. Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24:295–300.",
    "56. Stoeckius M, Hafemeister C, Stephenson W, Houck-Loomis B, Chattopadhyay PK, Swerdlow H, et al. Simultaneous epitope and transcriptome measurement in single cells. Nat Methods. 2017;14:865–868.",
    "57. Binvignat M, Miao BY, Wibrand C, Yang MM, Rychkov D, Flynn E, et al. Single-cell RNA-seq analysis reveals cell subsets and gene signatures associated with rheumatoid arthritis disease activity. JCI Insight. 2024;9:e178499.",
    "58. Luecken MD, Burkhardt DB, Cannoodt R, Lance C, Agrawal A, Aliee H, et al. A sandbox for prediction and integration of DNA, RNA, and proteins in single cells. Proc Neural Inf Process Syst Datasets Benchmarks Track. 2021.",
    "59. Blum SM, Zlotoff DA, Smith NP, Kernin IJ, Ramesh S, Zubiri L, et al. Immune responses in checkpoint myocarditis across heart, blood and tumour. Nature. 2024;636:215–223.",
    "60. Tu J, Li W, Yang S, Yang P, Yan Q, Wang S, et al. Single-cell transcriptome profiling reveals multicellular ecosystem of nucleus pulposus during degeneration progression. Adv Sci. 2022;9:2103631.",
    "61. Han S, Zhang Y, Zhang X, Zhang H, Meng S, Kong M, et al. Single-cell RNA sequencing of the nucleus pulposus reveals chondrocyte differentiation and regulation in intervertebral disc degeneration. Front Cell Dev Biol. 2022;10:824771.",
    "62. Ling Z, Liu Y, Wang Z, Zhang Z, Chen B, Yang J, et al. Single-cell RNA-seq analysis reveals macrophage involved in the progression of human intervertebral disc degeneration. Front Cell Dev Biol. 2022;9:833420.",
    "63. Swahn H, Mertens J, Olmer M, Myers K, Mondala TS, Natarajan P, et al. Shared and compartment-specific processes in nucleus pulposus and annulus fibrosus during intervertebral disc degeneration. Adv Sci. 2024;11:2309032.",
    "64. Zhang Y, Han S, Kong M, Tu Q, Zhang L, Ma X. Single-cell RNA-seq analysis identifies unique chondrocyte subsets and reveals involvement of ferroptosis in human intervertebral disc degeneration. Osteoarthritis Cartilage. 2021;29:1324–1334.",
    "65. Ahlmann-Eltze C, Huber W. Comparison of transformations for single-cell RNA-seq data. Nat Methods. 2023;20:665–672.",
    "66. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57:289–300.",
    "67. Geifman Y, El-Yaniv R. Selective classification for deep neural networks. Adv Neural Inf Process Syst. 2017;30:4878–4887.",
    "68. Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods. 2020;17:261–272.",
    "69. Gayoso A, Lopez R, Xing G, Boyeau P, Valiollah Pour Amiri V, Hong J, et al. A Python library for probabilistic analysis of single-cell omics data. Nat Biotechnol. 2022;40:163–166.",
    "70. Efron B, Stein C. The jackknife estimate of variance. Ann Stat. 1981;9:586–596.",
]
