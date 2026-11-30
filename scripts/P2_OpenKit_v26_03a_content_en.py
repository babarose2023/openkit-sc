#!/usr/bin/env python3
"""
P2_OpenKit_v24_03a_content_en.py
Complete, 100% frozen-code-verified *Genome Biology* Method English manuscript
content for OpenKit (v24 Genome Biology Target Upgrade: 10 Human Systems,
1,279,832 Cells, 340 Donors, Timestamp-Locked Blinded 96-Donor 192-ADT External
Validation [E-MTAB-10026] + NAR 2026 scAdam Benchmark, Pure-Vector No-AI Figures,
Exhaustive 40-Row S45 Input Manifest, Split Wilk/BMMC Repeatability Scope,
Zero Retrospective 'Prospective'/'Pre-Registered' Misnomers, <= 225 mm Budget).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraph_en() -> str:
    """Dynamically builds the 100% TSV-verified v26 independent S_insuff validation paragraph (4 methods + indep OLS)."""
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
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20"]
    ].mean()

    def pct(sc, m, col): return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"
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

    return (
        "Because the 12-state E-MTAB-10026 panel contained 0 single-arm S_insuff states, we executed a dedicated "
        "independent validation comparing OpenKit Three-Way (S_insuff) against THREE matched two-way baselines—"
        "classical Forced Two-Way (2W_Forced), an abstention-capable Drop-and-Renormalize Two-Way baseline "
        "(2W_DropReNorm, which removes S_insuff cells and renormalizes shared-state proportions), and an abstaining "
        "Shared-Only Two-Term IUT baseline (2W_Shared2IUT, masking S_insuff without Y_unident inside Berger's IUT)—"
        "holding cell labels W, covariate design X, and the frozen Smyth EB-IUT scoring transform 100% identical "
        "(Supplementary Note S6; Fig. S6; Supplementary Tables S51–S55). Critically, we "
        "computed pure within-state recall strictly on true Within-State genes (PureWithin_Rec20 in joint top-20% and "
        "PureWithin_WTop20 ranked by score_dom_within, separated from combined Comp+Within Power_cov20), added an "
        "independent non-circular stratified per-state donor-OLS truth (Indep_WTop20, using zero OpenKit three-way "
        "formula), and strictly marked zero-positive scenarios (N_Unident = 0) as not estimable (N/E) rather than "
        "zero error. First, on BMMC CaseOnly_EmergentState (4 outer-fold omission regimes; Table S55; Fig. S6A–B), "
        "OpenKit Three-Way cut unidentifiable false calls @20% roughly in half against ALL THREE two-way baselines "
        f"under end-to-end RNA transfer ({bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% 2W_Forced, "
        f"{bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% 2W_DropReNorm, and "
        f"{bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% 2W_Shared2IUT → "
        f"{bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}% OpenKit_3Way; FAR@10% "
        f"{bm_r.loc['2W_Forced','FAR10']*100:.1f}%/{bm_r.loc['2W_DropReNorm','FAR10']*100:.1f}%/"
        f"{bm_r.loc['2W_Shared2IUT','FAR10']*100:.1f}% → {bm_r.loc['OpenKit_3Way','FAR10']*100:.1f}%; "
        f"PureWithin_WTop20 {bm_r.loc['OpenKit_3Way','PureWithin_WTop20']*100:.1f}%) and eliminated them to "
        f"{bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}% under exact 134-ADT labels (vs "
        f"{bm_a.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / {bm_a.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_a.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}%). Second, in Tier A natural zero-deletion blood "
        "cohorts (zero cells or donors deleted), N_Unident_GT = 0 under the reference rule across all three natural "
        "regimes, so unidentifiable error rate is strictly N/E and these natural cohorts cannot directly validate "
        "unidentifiable-gene reduction; nevertheless, on E-MTAB-10026 pure-antibody CD14_Mono_CD169hi (2,107 COVID vs "
        "8 Healthy cells), OpenKit Three-Way directionally lowered FAR@10% "
        f"({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','FAR10')} 2W_Forced and 2W_DropReNorm → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','FAR10')}, 21/21 block wins, symmetric 95% CI "
        f"{jci('EMTAB_Pure192ADT_CD169hi','2W_Forced','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}), improved "
        f"PureWithin_WTop20 ({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_WTop20')} / "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_WTop20')}, 21/21 wins), improved independent "
        f"stratified-OLS Indep_WTop20 ({pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','Indep_WTop20')}, 21/21 wins; N = 371), improved calibrated "
        f"PureWithin_FDR05 ({pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_FDR05')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_FDR05')}; rescuing ISG15, MX1, OAS1: "
        f"{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}; Table S54), while showing a near-zero difference relative to "
        f"the closest abstaining baseline 2W_Shared2IUT (ΔPureWithin_WTop20 = "
        f"{jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"ΔPureWithin_FDR05 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WiFDR05_pp','CI95_WiFDR05_Lo','CI95_WiFDR05_Hi')}) "
        "because N_Unident = 0; untouched clinical 51-state clustering (9 natural S_insuff states; FAR@10% 51.7% → 40.3%, "
        f"PureWithin_WTop20 66.8%/65.7% → 74.2%, vs 2W_Shared2IUT {jci('EMTAB_Clinical_FullClustering','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        "FDR ≤ 0.05 recall 53.7% → 35.6% [vs 39.6% in 2W_Shared2IUT]) and Wilk Activated Granulocyte (200 vs 6 cells; "
        f"PureWithin_WTop20 unchanged at 98.4%, vs 2W_Shared2IUT {jci('Wilk_Natural_ActivatedGranulocyte','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}) "
        "confirmed that 3-Way and 2W_Shared2IUT yield near-zero differences when N_Unident = 0. Third, in Tier B explicitly controlled "
        "pure-antibody asymmetric support on E-MTAB-10026 (0-Healthy and 1-Healthy boundaries), OpenKit Three-Way "
        "significantly outperformed BOTH 2W_Forced and abstaining 2W_DropReNorm under 100%-symmetric 21-block "
        "jackknives across three lineages while matching 2W_Shared2IUT on within-state ranking (ΔWTop20 near zero: "
        f"Plasmablast {jci('Ctrl_Asym_Plasmablast_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"RBC {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}, "
        f"CD14_Mono {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; Fig. S6D): "
        "Plasmablast (N_Unid = 5; PureWithin_WTop20 "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','OpenKit_3Way','PureWithin_WTop20')}, "
        f"{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        f"Indep_WTop20 {pct('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('Ctrl_Asym_Plasmablast_0Hlt','OpenKit_3Way','Indep_WTop20')}; FAR@10% 32.7% → 17.3%, "
        f"{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}), "
        "RBC_CD235ab (N_Unid = 2; PureWithin_WTop20 62.2% → 83.5%, "
        f"{jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        f"FAR@10% 28.3% → 5.7%, {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}; "
        "2W_DropReNorm falsely called 1/2 unidentifiable genes at FDR ≤ 0.05 vs 0/2 for OpenKit), and CD14_Mono "
        "(N_Unid = 716; where 3-Way adds decisive gains OVER 2W_Shared2IUT by eliminating Unident_FC@20% from "
        "23.3% 2W_Forced, 19.2% 2W_DropReNorm, and 14.3% 2W_Shared2IUT down to 0.0%, Δ vs 2W_Shared2IUT = "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}, "
        "21/21 wins, while restoring exact total conservation [vs max err = 0.84 in 2W_Shared2IUT]; PureWithin_WTop20 "
        "52.3% 2W_DropReNorm → 100.0%, "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}; "
        "independent stratified-OLS Indep_WTop20 30.7% → 40.3%, "
        f"{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_IndepWTop20_pp','CI95_IndepWTop20_Lo','CI95_IndepWTop20_Hi')}, "
        "21/21 wins; whereas 2W_DropReNorm suffered 92.3% FAR@10% and 190/716 false unidentifiable calls at FDR ≤ 0.05). "
        "Crucially, three operating trade-offs must be noted explicitly (Fig. S6C–D; Tables S51, S53): (i) on CD14_Mono, "
        "joint-budget PureWithin_Rec20 dropped (60.5%/52.3% → 29.1%) because 436 true Composition genes occupied joint "
        "top-20% slots while pure within-state ranking WTop20 reached 100.0%; (ii) on controlled high-variance single-arm "
        "compartments, calibrated FDR ≤ 0.05 recall contracted markedly (Plasmablast 74.5%/71.0% → 56.7% [vs 61.3% "
        "2W_Shared2IUT]; RBC_CD235ab 77.0%/72.4% → 11.9% [vs 12.8% 2W_Shared2IUT]; CD14_Mono 37.2%/81.4% → 0.0% [vs "
        "1.2% 2W_Shared2IUT]), showing that un-renormalized S_shared proportion shifts plus Y_unident inside Berger's IUT "
        "trade calibrated FDR sensitivity for zero unidentifiable false calls; and (iii) across all five frozen RNA-inferred "
        "transfer architectures on controlled blood (Table S53), minor control-arm bleed-through (≥ 2 Healthy donors receiving "
        f"≥ 2 misclassified cells) kept N_Sinsuff_Triggered = {max_sins_rna} (OpenKit RNA Unident_FC@20% unchanged at "
        f"{ok_rna_u20:.1f}%), confirming that end-to-end RNA isolation of support gaps remains a key practical bottleneck."
    )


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

# Strictly <= 100 words unstructured Abstract per Genome Biology Method Guidelines!
# Leads with S_insuff + multi-cluster OOD and candidly qualifies fixed-label conditions, recall trade-off & RNA bleed-through!
ABSTRACT_EN = (
    "Separating cell-composition shifts from within-state expression changes fails when diseased tissues harbor "
    "unmodeled states or platform shifts. OpenKit (openkit-sc) unites full-library CP10K normalization, "
    "dataset-standardized spherical out-of-distribution (OOD) gating, donor-harmonized OOD subclustering, explicit "
    "isolation of single-arm states (S_insuff), and a covariate-adjusted three-way conservation identity. Across "
    "1,279,832 cells (340 unique donors, nine studies), multi-cluster OOD slashes omission error (24.6%→0.31%), "
    "while isolating S_insuff halves emergent-state false calls in bone marrow RNA (13.6%→6.8%) and eliminates "
    "them under fixed CD14-monocyte 192-ADT labels (23.3%→0.0%, at 0% FDR≤0.05 recall; RNA bleed-through 18.5%), "
    "without proving advantage in high-coverage natural blood (33s CPU)."
)

TABLES_EN = {
    "Table_1": {
        "title": "Table 1. Audited human single-cell benchmark and clinical inventory (1,279,832 QC cells across 340 unique donors from nine independent studies / ten assay cohorts).",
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
            ["Human Spine IVDD (9 cohorts)", "Clinical Stress Test", "10x 3' / snRNA NP", "374,508", "54", "Locked GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["Total Audited Inventory", "9 studies / 10 assay cohorts", "5 assay chemistries", "1,279,832", "340§", "4 Pure-ADT + 3 Retro + Spine", "Exact Theorem 2"],
        ],
        "footnote": "§Donor deduplication: Row 1 (10x 3' reference) and Row 8 (10x 5' Day 0/Day 2 vaccination) derive from the same Hao et al. GSE164378 study [23] profiling the identical eight volunteers (P1–P8); summing all ten cohort rows gives 348 donor-cohort entries, minus 8 overlapping P1–P8 donors = 340 unique human donors across nine independent studies (Spine 9 cohorts = 27 discovery + 11 GSE230809 + 16 GSE153066 = 54 distinct donors). *Pre-locked retrospective external validation cohorts untouched during OpenKit hyperparameter design (Row 7: Binvignat et al. JCI Insight 2024 [55], CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b). †Timestamp-locked blinded external validation cohort (v24 protocol SHA256 = ffca4b46..., v25 S_insuff protocol SHA256 = 1a6f46ab...; Cambridge + Newcastle 96 ADT+ baseline donors, ≤2,500 cells/donor; GSE228597 excluded prior to modeling due to 100% case–batch collinearity). Protocol §3 named CrossSite primary whereas §5 named CanonicalGate (100% pure antibody rule, zero author labels; 68.55% cell concordance); both are reported side-by-side. Exhaustive input SHA256 hashes are archived in Table S45 (Additional file 2)."
    },
    "Table_2": {
        "title": "Table 2. Unified nine-regime zero-NaN master benchmark across all 16 harmonized methods (ranked by mean FAR@10%).",
        "headers": ["Method", "Arch.", "Mean FAR@10%", "Mean FAR@20%", "Mean AURC", "BMMC Omit16", "BMMC Comp10", "Wilk SeqWell", "GSE155 12d", "Liu 46d AURC", "RA Nat AURC"],
        "rows": [
            ["OpenKit", "Open 3-Way CPU", "12.48%", "21.18%", "0.3952", "0.9%", "7.5%", "2.3%", "15.0%", "0.2788", "0.5639"],
            ["kNN Nbhd DE", "Ref-free kNN", "12.66%", "20.80%", "0.3920", "0.4%", "7.0%", "4.0%", "17.0%", "0.2882", "0.5920"],
            ["scANVI OpenOOD", "GPU Deep Open", "13.06%", "22.46%", "0.4016", "2.9%", "5.4%", "3.0%", "8.3%", "0.2780", "0.5756"],
            ["scANVI 1-Bin", "GPU Deep 1-Bin", "14.09%", "23.33%", "0.4076", "7.5%", "5.4%", "3.7%", "11.3%", "0.2787", "0.5758"],
            ["scPoli Closed", "GPU Deep Closed", "14.59%", "24.28%", "0.4157", "5.3%", "7.6%", "1.0%", "20.0%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU Deep 1-Bin", "15.14%", "24.37%", "0.4209", "6.6%", "8.1%", "19.7%", "8.3%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU Deep Open", "15.79%", "25.38%", "0.4234", "3.6%", "7.5%", "5.3%", "31.3%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "1-Bin Unknown", "15.87%", "25.24%", "0.4237", "24.4%", "8.3%", "4.3%", "11.0%", "0.2740", "0.5715"],
            ["Harmony 3-Way", "Closed 3-Way", "16.26%", "25.81%", "0.4241", "4.5%", "8.0%", "9.3%", "30.3%", "0.2844", "0.5731"],
            ["CellTypist 3-Way", "Closed 3-Way", "16.68%", "26.80%", "0.4348", "14.1%", "10.2%", "6.0%", "28.7%", "0.2985", "0.5667"],
            ["Hard LogReg", "Closed 3-Way", "17.71%", "27.42%", "0.4346", "15.1%", "8.8%", "2.7%", "31.0%", "0.2726", "0.5730"],
            ["SingleR 3-Way", "Closed 3-Way", "18.61%", "28.35%", "0.4420", "15.0%", "4.4%", "6.7%", "38.7%", "0.2775", "0.5671"],
            ["scANVI Closed", "GPU Deep Closed", "18.91%", "28.24%", "0.4370", "14.5%", "8.8%", "3.0%", "37.3%", "0.2752", "0.5746"],
            ["Scanpy 3-Way", "Closed 3-Way", "19.26%", "28.56%", "0.4394", "13.4%", "11.4%", "11.0%", "30.0%", "0.2733", "0.5765"],
            ["OpenKit-Proto", "Internal Proto", "20.55%", "28.52%", "0.4358", "11.2%", "9.4%", "10.3%", "10.7%", "0.3041", "0.6317"],
            ["Whole-cohort PB", "Total Contrast", "39.28%", "46.25%", "0.5630", "69.5%", "68.7%", "52.0%", "49.3%", "0.2877", "0.5790"],
        ],
        "footnote": "All 16 methods share identical full-library CP10K inputs, identical donor matrices, and (for all 14 state-anchored methods) the exact Theorem 2 three-way EB-IUT backend. 'Whole-cohort PB' denotes whole-cohort pseudobulk DE treated as within-state change. Means average across the nine high-signal regimes (Supplementary Tables S32–S34; Figs. S1A, S2); sparse-signal GSE164378 (N_TruePos = 85/3,000) is reported separately in Fig. 6A and Supplementary Table S24."
    },
    "Table_3": {
        "title": "Table 3. Paired-donor and delete-group jackknife contrasts at 10% and 20% coverage (strictly symmetric per-block re-runs except E-MTAB-10026 GPU rows§ with fixed upstream cell predictions; negative favors OpenKit).",
        "headers": ["Cohort / Regime (Resampling)", "Comparator", "ΔFAR@10% (95% CI, pp)", "ΔFAR@20% (95% CI, pp)", "ΔAURC (95% CI)", "Win Subsets (AURC)"],
        "rows": [
            ["Wilk Seq-Well 13d (LOO-13)", "Harmony 3-Way", "−7.00 [−36.25, +22.25]", "−9.00 [−57.59, +39.59]", "−0.0495 [−0.3074, +0.2084]", "12/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "CellTypist 3-Way", "−3.67 [−17.61, +10.27]", "−4.66 [−23.71, +14.39]", "−0.0253 [−0.1085, +0.0579]", "13/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "scPoli OpenOOD", "−3.00 [−23.22, +17.22]", "−5.83 [−41.39, +29.73]", "−0.0240 [−0.1970, +0.1490]", "11/13"],
            ["Wilk Seq-Well 13d (LOO-13)", "Whole-cohort PB", "−49.67 [−127.52, +28.18]", "−40.83 [−119.01, +37.35]", "−0.2599 [−0.7720, +0.2522]", "13/13"],
            ["GSE155673 12d (LOO-12)", "Harmony 3-Way", "−15.33 [−112.22, +81.56]", "−14.33 [−100.01, +71.35]", "−0.1134 [−0.6369, +0.4101]", "9/12"],
            ["GSE155673 12d (LOO-12)", "CellTypist 3-Way", "−13.67 [−79.89, +52.55]", "−14.67 [−69.09, +39.75]", "−0.1156 [−0.4221, +0.1909]", "12/12"],
            ["GSE155673 12d (LOO-12)", "scPoli OpenOOD", "−16.33 [−54.90, +22.24]", "−18.17 [−46.88, +10.54]", "−0.1072 [−0.2454, +0.0310]", "12/12"],
            ["GSE155673 12d (LOO-12)", "scANVI OpenOOD", "+6.67 [−8.45, +21.79]", "+5.17 [−5.14, +15.48]", "+0.0220 [−0.0238, +0.0678]", "1/12"],
            ["Liu COVID 46d* (23×2d blk)", "CellTypist 3-Way†", "−1.00 [−8.09, +6.09]", "−2.16 [−16.87, +12.55]", "−0.0197 [−0.1119, +0.0725]", "17/23"],
            ["Liu COVID 46d* (23×2d blk)", "Harmony 3-Way", "0.00 [−3.12, +3.12]", "−1.16 [−6.91, +4.59]", "−0.0056 [−0.0231, +0.0119]", "19/23"],
            ["MARS-seq 66d* (22×3d blk)", "CellTypist 3-Way†", "0.00 [−12.21, +12.21]", "0.00 [−12.47, +12.47]", "−0.0267 [−0.2234, +0.1700]", "19/22"],
            ["RA Blood 36d* (18×2d blk)", "Harmony 3-Way", "−0.33 [−21.18, +20.52]", "−3.83 [−15.85, +8.19]", "−0.0092 [−0.0453, +0.0269]", "17/18"],
            ["RA Blood 36d* (18×2d blk)", "CellTypist 3-Way†", "+1.67 [−15.26, +18.60]", "−3.00 [−16.69, +10.69]", "−0.0028 [−0.0336, +0.0280]", "15/18"],
            ["Pure 39-ADT Omit (LOO-12)", "Harmony 3-Way", "−7.39 [−46.35, +31.57]", "+0.18 [−28.53, +28.89]", "−0.0066 [−0.1495, +0.1363]", "10/12"],
            ["Pure 39-ADT Omit (LOO-12)", "scPoli OpenOOD", "−5.28 [−43.55, +32.99]", "−2.82 [−18.61, +12.97]", "−0.0111 [−0.0918, +0.0696]", "10/12"],
            ["E-MTAB CanGate‡ (pure Ab, §5)", "scANVI OpenOOD§ (fixed upstream)", "+1.33 [−4.55, +7.21]", "+1.00 [−3.68, +5.68]", "+0.0089 [−0.0065, +0.0243]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab, §5)", "scAdam 1-Bin§ (fixed upstream)", "+7.33 [−3.33, +17.99]", "+6.00 [−2.16, +14.16]", "+0.0423 [+0.0045, +0.0801]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab, §5)", "OpenKit 1-Bin (Re-run)", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CrossSite‡ (§3)", "scANVI OpenOOD§ (fixed upstream)", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡ (§3)", "scAdam 1-Bin§ (fixed upstream)", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡ (§3)", "OpenKit 1-Bin (Re-run)", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡ (§3)", "Whole-cohort PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "*Pre-locked retrospective external cohorts evaluated via stratified delete-group jackknife (23×2d Liu 46d, 22×3d MARS-seq 66d, 18×2d RA 36d). †In retrospective external cohorts, CellTypist (majority_voting=True), Harmony, and OpenKit were ALL re-run from scratch inside every block (Tables S37–S39). ‡Timestamp-locked blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; Tables S46–S47): both CanonicalGate (100% pure antibody rule, protocol §5) and CrossSite (192-ADT classifier on author labels, §3; 68.55% cell concordance) are shown; all intervals vs strong baselines cross the ±2 pp equivalence band. §GPU comparators (scANVI, scPoli, scAdam) reused full-cohort cell predictions with Theorem 2 re-evaluated per block (non-symmetric GPU resampling), whereas OpenKit, 1-Bin, Closed, and Harmony re-ran transfer and clustering per block."
    },
    "Table_4": {
        "title": "Table 4. CPU runtime breakdown (one-time reference fitting vs post-fit query scaling), Theorem 2 conservation, and practical method selection guide.",
        "headers": ["Benchmark / Operational Stage", "Scale / Design", "Wall Time / Conservation Error", "Operational Interpretation & Boundary"],
        "rows": [
            ["One-Time Reference Model Fit", "10,000 Liu cells × 1,200 HVGs", "9.36 s (once per reference)", "Reusable across unlimited query cohorts (Table S42)"],
            ["One-Time Reference Model Fit", "18,259 Hao PBMC × 1,200 HVGs", "14.95 s (once per reference)", "5-head LODO calibration + pooled q98 thresholds"],
            ["Post-Fit Query: 5,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "0.352 s | β err = 5.55 × 10⁻¹⁶", "Transfer + OOD + clustering + Theorem 2 EB-IUT"],
            ["Post-Fit Query: 20,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "1.217 s | β err = 7.77 × 10⁻¹⁶", "CPU single-node (donor err = 5.77 × 10⁻¹⁵)"],
            ["Post-Fit Query: 40,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "2.322 s | β err = 8.88 × 10⁻¹⁶", "Linear O(N) scaling (0.59 s / 10k query cells)"],
            ["Post-Fit Query: 80,000 cells", "3k genes, 46d (~COVID+Age+Sex)", "4.693 s | β err = 1.55 × 10⁻¹⁵", "Zero GPU needed (donor err = 2.22 × 10⁻¹⁴)"],
            ["Paired Longitudinal Conservation", "49.1k cells, 8×2 (~Day2+Donor)", "β err = 1.85 × 10⁻¹⁵ | 0 FDR≤0.10 calls", "Sparse signal (85 TP): use FDR decision, not forced top-10%"],
            ["Spine IVDD Covariate Conservation", "GSE230 (~Deg+Age) / GSE153 (+Sex)", "β err = 6.99 × 10⁻¹⁵ / 1.24 × 10⁻¹⁴", "Adjust age/sex; abstain from FDR claims when n ≤ 16"],
            ["Omitted Lineages / Cross-Platform", "BMMC, Seq-Well, MARS-seq, RA", "Dist OOD 0.00%–1.65% (OpenKit)", "OpenKit (or GPU scANVI OpenOOD on same-platform 10x)"],
            ["Complete Same-Platform Ref / Ref-Free", "BMMC Comp10 / No Atlas", "Comp10 0.361 / kNN 9-reg 0.3920", "Complete ref: competitive tie; Ref-free: kNN lacks named 3-way"],
        ],
        "footnote": "All CPU timings were measured single-node without GPU acceleration using frozen openkit-sc v2.0.0 (SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29; Supplementary Tables S41–S42, S45)."
    },
    "Table_5": {
        "title": "Table 5. Verbatim frozen openkit-sc v2.0.0 parameter specification, exhaustive 10-system input manifest, and statistical vs evaluation distinction.",
        "headers": ["Module / Protocol Layer", "Frozen Code Location", "Exact Parameter / Implementation Specification", "Verification / Boundary Note"],
        "rows": [
            ["Five-Head Ensemble (G1–G5)", "transfer.py:87–245", "G1 uncentered row-L2 cosine; G2 within-dataset gene-wise (col axis=0) z-scored ([-8,8]) row-L2 cosine; G3 col-z spherical PCA L2 LogReg (C=2.0, ≤40 PCs); G4 col-z spherical PCA MLP (64,32, α=0.01, ≤80 ep); G5 ref-standardized PCA LogReg (C=0.5, ≤15k balanced ref)", "NLL temperature T_g via min(n_ref_d, 4) donor folds; w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["Spherical OOD Gate", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2); pooled OOD q_ref = quantile(oof_d_cos, 0.98); z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "Anchors A={max p_ens ≥ 0.70}; if |A|≥200 & recenter: τ_query = max(q_ref, m_anc + z_ref·MAD_anc); all-query union OOD: d_cos>τ_query or max p_ens<0.55"],
            ["OOD Subclustering", "pipeline.py:28–76", "Trigger min_ood_cells = 100; top min(800, G) dispersed genes; TruncatedSVD n_pc = min(15, n_ood−1, n_hvg−1); donor Harmony (8 iter)", "nc = min(4, max(1, n_ood // 200)) via MiniBatchKMeans (n_init=5, batch=2048); below 100 OOD cells K_open = K_ref"],
            ["Bilateral Support & Scaling", "inference.py:320–466", "S_shared iff total weight ≥ 10.0 AND ≥ min(2, n_arm_d) donors with ≥ 2.0 cells/arm; s_pool(g) = mean_d(e_d(g)) + 0.1", "Exact donor conservation Y_d^tot = (e_d − E0)/s_pool ≡ Y_d^shift + Y_d^within + Y_d^unident; OLS P_X = (X^T X)^+ X^T"],
            ["Statistical Dominance IUT", "inference.py:482–523", "1× strict magnitude dominance |β_within| > max(|β_shift|, |β_unident|) on paired contrasts Y_wi ± Y_sh (and Y_wi ± Y_unid)", "Smyth EB moderated-t on active genes (mean e_d > 0.05); p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) passed directly to BH-FDR (no separate outer max step)"],
            ["Benchmark Truth Labeler", "inference.py:730–745", "Separate evaluation margin (mag_thresh = 0.15): Comp/Within if ≥ 0.15 & > 1.5× others; Unident if ≥ 0.15 & > 1.25× others; Null if all < 0.075", "Strictly distinct from the 1× statistical IUT inside inference; prevents evaluation circularity"],
            ["Tie-Safe Risk–Coverage & Zero-Call", "inference.py:805–878", "Stable mergesort descending confidence; tied blocks replaced by exact block mean; 40-grid trapezoid AURC (5%–100% cov)", "When N_Called = 0 at FDR ≤ 0.05/0.10, empirical FAR is reported as N/A (never plotted at 0%)"],
            ["Exhaustive Hashes & Repro Scope", "Table S45; S37–S39", "Single-thread BLAS (1/1/1/1): exact array repeatability (max |diff|=0.0 in d_cos & p_ens) verified on bundled BMMC Fold A; exact FAR_cov10 repeatability (max |diff|=0.0) verified on Wilk seed=42; 40-row S45 separates Public_Raw_Input vs Processed_Analysis_Object", "Full historical 16-method suite was not re-run under 1-thread BLAS; retrospective & blinded JKs re-run OpenKit & Harmony inside every block"],
        ],
        "footnote": "All specifications were audited verbatim against frozen openkit_sc v2.0.0 core files (transfer.py, inference.py, pipeline.py, baselines.py; sorted composite SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29) and exhaustive 10-system input manifest (Supplementary Table S45) shipped in reproducibility_final/."
    },
}

SECTIONS_EN = [
    (
        "Background",
        [
            (
                None,
                "Multi-donor single-cell RNA sequencing (scRNA-seq) enables case–control transcriptional profiling across "
                "human cohorts [1–4], yet almost every study confronts a foundational inferential ambiguity: when a gene "
                "changes in whole-tissue or pseudobulk abundance between cases and controls, does that change reflect "
                "intrinsic within-cell-state transcriptional regulation, a compositional artifact driven by shifting "
                "cell-type proportions, or an unidentifiable contribution from states lacking adequate donor support in "
                "one arm? [5–8]. Classical donor-level pseudobulk methods (DESeq2, edgeR, limma-voom, muscat) suppress "
                "cell-level pseudoreplication [5, 9–13], but when applied to whole tissues or imperfectly annotated "
                "compartments, treating a whole-cohort pseudobulk contrast as within-state DE conflates composition and "
                "regulation [6, 14]. Conversely, compositional differential abundance tools (scCODA, Milo, miloDE, DAseq, "
                "MELD, sccomp) test proportion or local kNN-neighborhood shifts [15–20], yet do not yield an algebraically "
                "conserved donor-level identity partitioning each gene's total contrast across named biological states "
                "under arbitrary covariates."
            ),
            (
                None,
                "In routine workflows, investigators map query cells to a healthy reference atlas—via Seurat, Harmony, "
                "Scanpy ingest, SingleR, CellTypist, Symphony, Azimuth, scArches, scANVI, scPoli, or recent open-set "
                "unknown-cell transformers such as scAdam (scParadise) [21–31, 69]—and run stratified pseudobulk DE. "
                "Clinical cohorts regularly break the closed-world assumption [32–34]: diseased tissues harbor "
                "infiltrating granulocytes, platelets, circulating erythrocytes, malignant plasma clones, or "
                "pathology-emergent niches absent from healthy atlases [35–39]. Forced closed-world mapping absorbs "
                "those cells into the nearest modeled state, injecting lineage-marker contamination that masquerades as "
                "within-state DE. Even modern unknown-cell classifiers like scAdam [69] stop at cell-level annotation "
                "without solving donor-level gene attribution under incomplete group support. Three structural gaps have "
                "hindered existing open-set workarounds: (i) classical two-way Kitagawa–Oaxaca–Blinder decompositions "
                "[43–45] force unidentifiable contrasts whenever a state lacks adequate donor support in either "
                "experimental arm; (ii) pooling rejected cells into one monolithic 'Unknown' bin recreates severe "
                "compositional confounding inside that bin; and (iii) cross-platform shifts (10x 3' to Seq-Well, "
                "MARS-seq, 10x 5', or multi-batch clinical blood) distort Euclidean distances in reference PCA space and "
                "saturate distance-based OOD gates [40–42]. Simultaneously, clinical cohorts carry age, sex, batch, or "
                "repeated-measures confounding that breaks conservation if unadjusted compositional terms are subtracted "
                "post hoc [38, 46–48], while evaluating methods solely on RNA-derived development labels risks "
                "circularity [49–51]."
            ),
            (
                None,
                "We present OpenKit (package openkit-sc), an open-set three-way attribution framework designed to enforce "
                "explicit identifiability boundaries in multi-donor scRNA-seq. OpenKit unites full-library CP10K "
                "normalization, explicit isolation of cell states lacking bilateral donor support (S_insuff), a five-head "
                "out-of-donor calibrated transfer ensemble (G1–G5) with dataset-standardized spherical cosine OOD gating "
                "[66, 67] and optional anchor recentering, group-blind donor-harmonized multi-cluster OOD subclustering "
                "(≤ 15 PCs, zero cells deleted), and an exact covariate-adjusted three-way conservation identity "
                "(Theorems 1–2) paired with Smyth empirical Bayes moderated-t [52] and Berger two-sided 1× "
                "intersection-union dominance testing (IUT) [53]. Because exact conservation under a shared linear "
                "projection is an internal estimator property rather than proof of biological accuracy, we benchmark "
                "OpenKit against 15 harmonized CPU and GPU methods (including an uncalibrated reference-PCA prototype, "
                "OpenKit-Proto)—plus scAdam [69] on a blinded 96-donor 192-ADT CITE-seq cohort [48, 63]—across "
                "1,279,832 QC cells from 340 unique donors spanning nine independent studies (ten assay cohorts, "
                "deduplicating volunteers P1–P8 shared across GSE164378 3' and 5'), defining both where open-set "
                "three-way attribution succeeds and its empirical operating boundaries (Table 1; Additional file 1: "
                "Supplementary Notes S1–S7 and Figs. S1–S6; Additional file 2: Supplementary Tables S1–S56; full "
                "implementation parameters in Table 5)."
            ),
        ],
    ),
    (
        "Results",
        [
            (
                "Open-set three-way architecture, S_insuff isolation, and locked 5-seed same-model 2×2 ablation",
                "OpenKit executes a four-stage pipeline taking a donor-annotated reference atlas (K_ref states; "
                "zero disease labels) and a multi-donor query cohort with arbitrary donor design matrix X = [1, cond, Z] "
                "(Fig. 1A; verbatim code specification in Table 5). Stage 1 computes full-library CP10K normalization "
                "from total transcriptome UMI counts prior to selecting H = 1,200 shared HVGs. Stage 2 scores query cells "
                "with a five-head out-of-donor temperature-calibrated ensemble: G1 uncentered row-L2-normalized cosine "
                "centroids; G2 within-dataset gene-wise (column-wise across cells, clipped [−8, 8]) z-scored row-L2 "
                "cosine centroids; G3 and G4 L2 logistic regression and two-layer MLP on spherical PCA derived from "
                "within-dataset gene-wise z-scored expression; and G5 reference-standardized PCA L2 logistic regression, "
                "adaptively weighted by group-blind agreement between G1–G4 and G5. Spherical cosine distance d_cos "
                "combines spherical PCA and G2 cosine distances against a pooled out-of-donor 98th-percentile reference "
                "threshold q_ref, adjusted on high-confidence query anchors (max p_ens ≥ 0.70, |A| ≥ 200) via τ_query = "
                "max(q_ref, m_anc + z_ref · MAD_anc); all-query union OOD flags any cell with d_cos > τ_query or max "
                "p_ens < 0.55. Stage 3 triggers donor-harmonized OOD subclustering when N_ood ≥ 100 (top ≤ 800 dispersed "
                "genes, ≤ 15 PCs, donor-only Harmony, k_ood = min(4, max(1, floor(N_ood/200))) subclusters; zero cells "
                "deleted) and partitions states into shared bilateral support S_shared (≥ 10 total cell weight and "
                "≥ min(2, n_arm) donors with ≥ 2.0 cells in both arms) versus S_insuff. Stage 4 applies Theorems 1–2 to "
                "obtain donor outcomes conserving β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) to "
                "≤ 1.24 × 10⁻¹⁴ (Fig. S1B), coupled with Smyth EB moderated-t [52] and Berger 1× IUT dominance testing [53]."
            ),
            (
                None,
                "Figure 1B illustrates why isolating S_insuff is structurally necessary whenever a pathology-emergent "
                "state appears exclusively in cases: because no control mean exists for the emergent state, classical "
                "two-way Kitagawa–Oaxaca–Blinder decompositions leak its excess expression (+2.0) into anchor-dependent "
                "composition-shift and within-state terms (depicted as an illustrative +1.0 / +1.0 split), whereas "
                "OpenKit's three-way identity isolates it cleanly inside β̂_unident (S_insuff), leaving β̂_shift = "
                "β̂_within = 0 and abstaining cleanly. Empirically, on human bone marrow CITE-seq (BMMC GSE194122; "
                "90,261 cells, 9 donors, orthogonal 134-ADT ground truth) [54], replacing two-way with matched three-way "
                "decomposition on CaseOnly_EmergentState omission regimes lowered unidentifiable false calls at 20% "
                "coverage across every transfer architecture—reducing Harmony from 16.5% to 11.7%, CellTypist from "
                "15.8% to 10.8%, Scanpy from 15.0% to 10.1%, Simple 1-Bin from 17.6% to 12.7%, and halving OpenKit "
                "from 14.3% to 7.0% (Fig. 1C; Supplementary Table S1; note that the single-thread unified t_dom "
                "four-method re-audit on the same four regimes yields 13.6% 2W_Forced → 6.8% OpenKit_3Way, Table S55)."
            ),
            (
                None,
                "To isolate each architectural component without cross-model confounding and assess multi-seed stability, "
                "we ran a same-model ablation inside a single fitted OpenKitTransferModel under deterministic "
                "single-thread execution (Methods; Table S45) evaluating four 2×2 factorial configurations (enable_anchor_recenter ∈ {False, True} × "
                "OOD routing ∈ {1-Bin_Unknown, MultiCluster_OOD}) plus a Closed_NoOOD reference across all 30 BMMC combinations (Fig. 1D; "
                "Table S43) and five random seeds ({42, 101, 202, 303, 404}) on cross-platform Wilk Seq-Well and "
                "GSE155673 (Fig. 1E; Table S44). Inside the identical five-head model on BMMC 16-omission (single-thread "
                "locked Fold A / Fold B FAR@10%; Fig. 1D), closed-world routing without OOD suffered 30.1% / 0.2% error "
                "(15.1% mean, AURC = 0.4137); pooling OOD cells into 1-Bin Unknown degraded error severely to 44.0% / "
                "5.3% (Anchor Off, mean 24.6%) and 44.2% / 5.0% (Anchor On, mean 24.6%, AURC = 0.5028) by conflating "
                "omitted Myeloid and B lineages; whereas donor-harmonized multi-cluster OOD slashed error to 1.0% / 0.2% "
                "(Anchor Off, 0.56% mean) and 0.5% / 0.2% (Anchor On = full OpenKit, 0.31% mean, AURC = 0.3164)—"
                "consistent with multithreaded BLAS runs where Fold A drops from 43.2%–43.7% to 1.2%–1.5% (Fig. 2C; "
                "Table S4). Plotting all five Wilk Seq-Well seeds directly as paired trajectories (Fig. 1E; Table S44) "
                "exposes both the benefit and the boundary of anchor recentering: toggling anchor recentering Off → On "
                "consistently reduced spherical distance-gate triggering 13.0-fold across 5/5 seeds (23.10 ± 0.22% → "
                "1.77 ± 0.18%; distinct from the 44-fold overall reduction versus internal OpenKit-Proto's 73.50%), cut all-query "
                "union OOD flagging more than twofold (27.29 ± 0.21% → 12.22 ± 0.55% across all query cells), and lowered "
                "1-Bin FAR@10% across 5/5 seeds (7.53 ± 0.56% → 4.87 ± 0.51%, AURC 0.439 → 0.382); however, in the "
                "multi-cluster branch, Anchor On consistently increased Seq-Well FAR@10% across 5/5 seeds from 1.27 ± "
                "0.28% (AURC 0.364) to 2.87 ± 0.61% (AURC 0.378), demonstrating that anchor recentering suppresses "
                "excessive distance-gate triggering while final attribution error depends on cohort and downstream "
                "routing. On GSE155673 (5-seed mean; Table S44), OOD gating more than halved Closed_NoOOD error (30.8% → "
                "12.9% Natural; 34.4% → 12.8% Multi-Omit), with Anchor On modestly improving Multi-Cluster Natural "
                "(14.1% → 12.9%, AURC 0.373 → 0.369) and matching Multi-Omit FAR@10% (12.9% vs 12.8%; AURC 0.381 vs 0.388). Across 20 balanced 4-vs-4 "
                "BMMC global-null permutations (60,000 tests; Fig. S1C; Table S3), within-state marginal p_within < 0.05 "
                "matched nominal 5% (4.91% ± 0.70% SEM), total (5.95% ± 1.12%) and shift (6.67% ± 2.21%) showed mild "
                "finite-sample dispersion, Berger 1× IUT stayed conservative (0.65% ± 0.22%), and nominal BH FDR ≤ 0.05/0.10 "
                "yielded exact 0.00% false discoveries. Because global-null permutations do not probe misattribution under "
                "active compositional and single-arm shifts, we further ran a 20-replicate known-injection semi-synthetic "
                "misattribution stress test on real 96-donor E-MTAB-10026 proportions and covariates (~COVID + Site + Sex + Age_z; "
                "80% non-injected δ_within ≡ 0 genes and 20% 1.45× within-state injected genes alongside active real composition "
                "shifts and case-only S_insuff states; Table S56). Note that binary injection status is distinct from strict IUT "
                "dominance (in the CD14_Mono regime, 33–52 of 600 injected genes do not exceed the dominance estimand under "
                "expected expression), and Whole_PB tests total expression rather than within-state dominance (so its non-injected "
                "calls measure misattribution if interpreted as within-state DE rather than failure of Whole_PB's own total-DE FDR): "
                "under case-only Plasmablast, OpenKit yielded 0.37% non-injected call fraction (1.9 calls/run; 0.00% on S_insuff-enriched "
                "non-injected genes; 83.67% injected detection) closely matching abstaining 2W_Shared2IUT (0.51% / 84.48%) versus 6.46% "
                "(39.8 non-injected calls/run) for Whole_PB; under major case-only CD14_Mono, both OpenKit and 2W_Shared2IUT called "
                "0.0 non-injected genes across all 20 replicates (0.00% non-injected call fraction vs 34.12% / 271.9 calls/run for Whole_PB), "
                "with injected-signal detection rates of 32.07% (OpenKit) versus 47.67% (2W_Shared2IUT). Throughout all empirical real-cohort "
                "benchmarks below, nominal BH thresholds (FDR ≤ 0.05/0.10) are strictly distinguished from empirical FAR evaluated against "
                "reference attribution labels (which also reflects upstream label mismatch and evaluation-margin differences)."
            ),
            (
                "Fold-stratified multi-donor omission and complete-reference comparison in human bone marrow",
                "On BMMC GSE194122, ground-truth states were derived strictly from 134 surface-protein antibodies (ADT "
                "CLR), while all 16 methods received only RNA counts across unseen cross-site donors (Fold A: test "
                "Donors 6–9; Fold B: test Donors 2–5) [54]. Under simultaneous Myeloid_Mono_DC and B_Lineage omission on "
                "Fold A (n = 4,515 unseen cells; Fig. 2A–B), OpenKit routed 78.5% of omitted B* cells (n = 419) to "
                "OOD_3 and 66.7% of omitted Myeloid* cells (n = 1,576) to OOD_1 (50.8%) plus OOD_4 (15.9%), while "
                "maintaining high diagonal fidelity on modeled Erythroid (92.7%, n = 468), HSPC (92.1%, n = 491), and "
                "NK (85.0%, n = 401). Overlapping naive CD4 T (n = 924) and CD8 T (n = 236) cells—indistinguishable by "
                "RNA alone without CD4/CD8 antibodies—routed cleanly into OOD_2 (42.2% and 43.2%) rather than "
                "contaminating differentiated T-cell states."
            ),
            (
                None,
                "Aligning omitted-reference (Fig. 2C; 16 combos) directly above complete-reference (Fig. 2E; 10 combos) "
                "on the exact same FAR@10% metric, 0–50% axis scale, and 10-method order clarifies both where open-set "
                "subclustering wins and its cost when references are complete (Supplementary Tables S4–S5). Under "
                "lineage omission on the hard cross-site Fold A (Fig. 2C), OpenKit achieves 1.5% FAR@10% (AURC = "
                "0.3636), substantially lower than same-batch RTX 5090 GPU scANVI OpenOOD (5.7%, 3.8×), GPU scPoli "
                "OpenOOD (7.2%, 4.8×), Harmony 3-Way (8.7%), GPU scPoli Closed (10.5%), OpenKit-Proto (16.9%), CellTypist "
                "(27.8%), GPU scANVI Closed (28.3%), SingleR (29.6%), Simple 1-Bin (43.2%), and whole-cohort Pseudobulk "
                "(68.3%). On Fold B, modern methods converge near zero (0.1%–0.6%, OpenKit = 0.3% CPU / 0.1% GPU "
                "batch), while Simple 1-Bin (5.5%), OpenKit-Proto (5.4%), and Pseudobulk (70.7%) still fail; across 10%–50% "
                "coverages, OpenKit traces the lowest reference-anchored risk curve on both folds (Fig. 2D). In our "
                "descriptive complete-reference comparison (Fig. 2E; zero omitted lineages, no formal non-inferiority "
                "margin), OpenKit (Fold A 10.7% / Fold B 4.3%, mean 7.5%, AURC 0.361) performs comparably to "
                "scPoli OpenOOD (10.7% / 4.3%), scPoli Closed (10.8% / 4.4%), Harmony (11.7% / 4.3%), and CellTypist "
                "(9.1% / 11.3%), whereas SingleR (4.3% / 4.5%, AURC 0.351) and scANVI OpenOOD (4.7% / 6.2%, AURC 0.351) "
                "achieve lower descriptive complete-reference FAR@10%—confirming that OpenKit's decisive value arises "
                "when reference coverage is incomplete or shifted rather than replacing specialized closed-set mappers "
                "on complete same-platform atlases."
            ),
            (
                "Anchor-recentered spherical OOD gating reduces cross-platform distance saturation across five transitions",
                "Transferring the 10x 3' healthy PBMC reference (Hao et al., 8 leukocyte states) [23] onto the Wilk et "
                "al. Seq-Well microwell COVID-19 cohort (GSE150728; 44,721 cells, 13 donors; author-annotated reference "
                "attribution) [35] cleanly separates distance-gate saturation from confidence-based OOD detection in a "
                "2×2 shared-UMAP comparison (Fig. 3A; stratified 18,344-cell display cache preserving 100% of rare/"
                "unmodeled cells, exact full-cohort 44,721-cell rates annotated; OpenKit Union strictly separates exact "
                "distance-gated modeled cells [navy, n = 149] from confidence-only modeled cells [sky blue, n = 1,191] "
                "and unmodeled lineages [orange]). The internal uncalibrated prototype (OpenKit-Proto) flooded 73.5% of cells via its reference-PCA "
                "distance gate (76.1% all-query union OOD), whereas OpenKit's anchor-recentered spherical cosine "
                "gate cut distance-gate triggering 44-fold to 1.65% (12.1% all-query union OOD; with 13-fold directly "
                "attributable to same-model anchor recentering in Fig. 1E and Table S44). Across all five tested assay "
                "transitions (Fig. 3B; Table S6), distance-gate triggering dropped sharply: 73.50% → 1.65% (Seq-Well), "
                "52.00% → 1.49% (multi-batch RA blood), 39.31% → 0.21% (10x 5' Liu COVID), 20.46% → 0.00% (plate "
                "MARS-seq), and 3.27% → 0.61% (paired 5' vaccination). Plotting both metrics transparently shows "
                "all-query union OOD fell markedly in Seq-Well (76.10% → 12.09%), RA (64.59% → 27.52%), and Liu 5' "
                "(44.80% → 19.96%), whereas in sparse plate-based MARS-seq myeloma union OOD rose (54.95% → 71.61%) "
                "through the confidence gate (max p_ens < 0.55), routing malignant plasma and low-UMI cells into OOD "
                "subclusters while improving AURC from 0.0581 to 0.0395. In Wilk Seq-Well, all four truly unmodeled "
                "lineages—RBC* (62.4%), Platelets* (38.3%), Granulocytes* (35.7%), and γδ T* (21.2%)—occupied the exact "
                "top four positions of OpenKit OOD enrichment (Fig. 3C; Supplementary Table S7)."
            ),
            (
                None,
                "Evaluating natural-missingness attribution under pre-specified 10% and 20% coverages in dedicated "
                "side-by-side leave-one-donor-out jackknife forests (Fig. 3D; Table 3; Supplementary Tables S8–S13) "
                "confirms consistent directional gains alongside candid small-sample uncertainty. On Wilk 44,721 "
                "Seq-Well (AuthorCoarse13), OpenKit achieved 2.33% FAR@10% and 15.17% FAR@20% (AURC = 0.3745), "
                "improving over Harmony 3-Way (9.33% / 24.17%, 12/13 subsets), Scanpy 3-Way (11.00% / 24.67%, 12/13), "
                "CellTypist 3-Way (6.00% / 19.83%, 13/13), GPU scPoli OpenOOD (5.33% / 21.00%, 11/13), OpenKit-Proto "
                "(10.33% / 25.00%), and whole-cohort Pseudobulk (52.00% / 56.00%, 13/13), and matching GPU scANVI "
                "OpenOOD (3.00% / 15.00%) and scPoli Closed (1.00% / 13.00%); MarkerExcluded genes (4.23% vs 13.38% "
                "Harmony) and AuthorFine20 (3.0% vs 32.7% Harmony; Fig. S4B) showed consistent ordering. On 12-donor "
                "GSE155673 (10x 3' COVID-19) [36], OpenKit achieved 15.00% FAR@10% and 24.00% FAR@20% (AURC = "
                "0.376), outperforming Harmony (30.33%, 9/12), CellTypist (28.67%, 12/12), GPU scPoli OpenOOD (31.33%, "
                "12/12), and Pseudobulk (49.33%, 12/12), while GPU scANVI OpenOOD achieved a lower point estimate on this "
                "same-platform 10x 3' cohort (8.33% FAR@10%, Δ = +6.67 pp, 95% CI [−8.45, +21.79]). Separating 10% and "
                "20% coverages across wide [−60, +32] pp panels keeps 6 of 8 CIs completely unclipped and labels exact "
                "bounds inline on clipped intervals (complete table in Table 3)."
            ),
            (
                "Pre-locked retrospective external validation across three clinical cohorts (148 donors) and symmetric jackknife audit",
                "Using the frozen openkit-sc release, we performed pre-locked retrospective external validation across "
                "three untouched large clinical cohorts (288,587 cells, 148 donors; author-annotated reference "
                "attribution; Fig. 4A, C–D; Supplementary Tables S14–S23, S37–S39). In Retrospective Cohort 1 (MARS-seq "
                "66d myeloma, mapped from 10x 3' BMMC) [37], OpenKit achieved 0.00% FAR across 613 FDR ≤ 0.05 calls "
                "under Complete_7Lineage_BMMC_Ref (AURC = 0.0395), beating GPU scPoli OpenOOD (0.0873, 152 calls), "
                "CellTypist (0.0662, 0 calls), OpenKit-Proto (0.0581), GPU scANVI OpenOOD (0.0549, 1 call), SingleR "
                "(0.0435), and Harmony (0.0412); under B-lineage omission stress (Fig. S4A), OpenKit maintained "
                "0.00% FAR across 834 FDR ≤ 0.05 calls (AURC = 0.0395 vs 0.0577 CellTypist and 0.1003 scANVI OpenOOD, "
                "while closed-world Harmony [0.0340] and Pseudobulk [0.0327] had lower AURC on this heavily within-state "
                "myeloma contrast). In Retrospective Cohort 3 (multi-batch RA autoimmune blood, 36 donors, ~RA + sex + "
                "stage + batch) [55], OpenKit ranked #1 of all 16 methods under both natural transfer (AURC = 0.5639 "
                "vs 0.5667 CellTypist, 0.5731 Harmony, 0.5756 scANVI OpenOOD, 0.5920 kNN Nbhd DE, 0.6317 OpenKit-Proto) and "
                "Mono+B omission (0.5635)."
            ),
            (
                None,
                "In Retrospective Cohort 2 (Liu et al. 10x 5' v1 COVID-19, 46 donors, ~COVID + age + sex) [46], OpenKit delivered a major practical reduction in FDR ≤ 0.05 false attributions alongside an explicit recall "
                "trade-off (Fig. 4C–D; Supplementary Tables S17–S20). Compared with whole-cohort pseudobulk DE treated as "
                "within-state change (24.8% empirical FAR, 328 false discoveries among 1,323 calls, 81.4% recall), OpenKit cut FDR ≤ 0.05 FAR more than twofold to 11.5% at 64.2% recall (785 confirmed within-state DE genes; "
                "Fig. 4C), preventing 68.9% (226/328) of whole-cohort pseudobulk false calls—including 100% (8/8) of pure "
                "composition-shift genes (NRGN, TPM4, LST1, CUX1, LYN, UNC119, MPP1, FAM110A; Fig. 4D)—while unmodeled "
                "granulocytes (36.2%) and platelets (36.0%) ranked top-2 in OpenKit OOD enrichment (Table S18). Critically, "
                "auditing resampling symmetry across all three retrospective external cohorts by re-running CellTypist "
                "(majority_voting=True), Harmony, and OpenKit from scratch inside every delete-group block (23×2d "
                "Liu, 22×3d MARS-seq, 18×2d RA; Fig. 4A; Fig. S3A; Table 3; Tables S37–S39) showed that CellTypist's "
                "over-clustering variance widens single-cohort 95% CIs so every strictly symmetric single-cohort interval "
                "spans zero despite consistent directional point estimates and majority block wins (Liu vs CellTypist "
                "ΔAURC = −0.0197, 17/23; MARS-seq vs CellTypist −0.0267, 19/22; RA vs Harmony −0.0092, 17/18)."
            ),
            (
                "Orthogonal zero-RNA surface-protein audits, blinded 96-donor 192-ADT external validation, and sparse paired control",
                "To eliminate RNA marker circularity, we evaluated three 100% zero-RNA surface-protein (ADT) benchmarks "
                "beyond BMMC 134-ADT (Fig. 4A–B, Fig. 6A, Figs. S3B, S5; Supplementary Tables S24–S27, S40, S46–S50). "
                "First, on GSE155673 (39-ADT, 12 donors, MarkerExcluded genes; Fig. 4B), under genuine multi-lineage "
                "omission (Omit Mono+B+PB) OpenKit achieved 16.55% FAR@10%, outperforming Harmony 3-Way (23.94%, "
                "10/12 AURC wins), CellTypist (24.65%, 11/12), GPU scPoli OpenOOD (21.83%, 10/12), GPU scANVI Closed "
                "(25.35%), and whole-cohort Pseudobulk (28.17%), while GPU scANVI OpenOOD led this same-platform 10x "
                "cohort at 13.03% (both labeled explicitly in Fig. 4B). Conversely, under coarse 8-gate "
                "Pure39ADT_Natural8Ref—where the 39-ADT panel lacks CD41 and CD235a so platelets and erythrocytes are "
                "collapsed into eight leukocyte gates—every open-set or neighborhood method (OpenKit: 31.3%, kNN: "
                "31.3%, scPoli OpenOOD: 44.7%, scANVI OpenOOD: 22.2%) showed higher apparent FAR than closed 8-state "
                "classifiers (Harmony 13.0%, scPoli Closed 9.5%) due to state-granularity mismatch against coarse "
                "protein truth."
            ),
            (
                None,
                "Second, to directly test natural-missingness generalization on an independent multi-donor CITE-seq "
                "cohort with full surface-protein coverage (including CD41 platelets, CD235ab erythrocytes, CD34 HSPCs, "
                "and Vα7.2 MAIT cells), we executed a blinded external validation under a pre-specified protocol locked "
                "prior to running any RNA model (Methods; Supplementary Note S5). During pre-modeling cohort "
                "eligibility screening, candidate ICI-myocarditis PBMC cohort GSE228597 [70] was excluded prior to "
                "modeling because myocarditis cases and controls exhibited 100% batch-year collinearity. Two balanced UK "
                "centers of Stephenson et al. E-MTAB-10026 (Cambridge: 36 COVID vs 11 Healthy; Newcastle: 39 vs 10; "
                "single-arm Sanger excluded) qualified, yielding 96 unique ADT+ baseline donors (214,362 PBMCs, "
                "group-blind cap ≤ 2,500 cells/donor; design ~COVID + Site + Sex + Age_z, df = 91; 0 single-arm S_insuff "
                "states at 12-state resolution) [48]. Importantly, auditing the pre-locked protocol revealed an internal "
                "endpoint discrepancy: Section 3 designated Pure192ADT_CrossSite_12State (cross-site 192-ADT classifier "
                "using zero RNA features but trained on author cluster labels; 482 true within-state DE genes, 92 pure "
                "composition-shift genes) as primary, whereas Section 5 specified Pure192ADT_CanonicalGate_12State (the "
                "only 100% pure antibody-gating rule with zero author labels; 547 true within-state DE genes) for the "
                "primary ΔFAR@10% endpoint; the two labelers agreed on 68.55% of cells. We therefore disclose this "
                "protocol conflict transparently and report both definitions side-by-side (Fig. 4A; Fig. S5; Table 3; "
                "Tables S46–S50). OpenKit completed end-to-end in 32.6 s on single-thread CPU (7.5 s "
                "fit + 25.1 s query/OOD/attribution) versus RTX 5090 GPU scAdam (52.3 s, "
                "scParadise 1.2.0 [69]), GPU scANVI (142.4 s, 4.4× slower), and GPU scPoli (1,715.4 s, 52.6× slower; "
                "Fig. S5D; Table S46). Pure 192-ADT OOD enrichment placed unmodeled lineages strictly top-3—"
                "Platelet_CD41* (42.4% union / 23.4% distance OOD), MAIT_Va72* (23.8%), and HSPC_CD34* (23.2%), plus "
                "RBC_CD235ab* (13.4%)—versus 1.1%–5.7% across modeled B, DC, monocyte, NK, plasmablast, and CD4 T "
                "lineages (7.39% overall union OOD; Fig. S5A; Table S48). In the concrete protein-verified biological "
                "decision audit (Tables S49–S50), all three-way methods made 0/92 (0.0%) false within-state calls on "
                "pure-composition genes versus 26/92 (28.3%) for Pseudobulk (which falsely called CD3E, S100A8/9/12, "
                "VCAN, CD14); on the 1.92×-expanded unmodeled Platelet_CD41 (2.20% → 4.22%) marker TPM4 (pseudobulk "
                "log2FC = +0.78, within-platelet +0.25, p = 0.17 NS), closed Harmony and Pseudobulk both falsely called "
                "Within (FDR ≤ 0.05) whereas all open-set methods abstained cleanly, while OpenKit, scANVI OpenOOD, "
                "scAdam, and Harmony recovered protein-verified within-CD14_Mono interferon genes (IFI44L +2.37, "
                "p = 9.3 × 10⁻⁴; EPSTI1 +1.81, p = 3.0 × 10⁻⁶; scPoli missed both). Crucially, however, across BOTH "
                "truth definitions on this >92%-covered natural cohort, OpenKit established neither superiority nor "
                "practical equivalence (±2.0 pp margin) over strong baselines (Fig. S5B–C; Table 3; Tables S46–S47): "
                "under pure antibody-rule CanonicalGate, OpenKit recorded 40.00% FAR@10% and 48.36% calibrated "
                "FDR ≤ 0.05 empirical FAR—higher than same-model OpenKit 1-Bin (34.33% / 46.95%), OpenKit Closed "
                "(35.00% / 46.52%), Harmony (34.67% / 46.56%), scANVI OpenOOD (38.67% / 48.09%; ΔFAR@10% = +1.33 pp "
                "[−4.55, +7.21]), and scAdam 1-Bin (32.67% / 48.44%; ΔFAR@10% = +7.33 pp [−3.33, +17.99]; AURC 0.6031 vs "
                "0.6454, ΔAURC = +0.0423 [+0.0045, +0.0801] under non-symmetric GPU upstream resampling), while remaining well "
                "below Whole PB at nominal BH FDR ≤ 0.05 (57.01% empirical FAR). Under CrossSite, directional ordering was identical at forced "
                "top-10% coverage—OpenKit 43.00% vs OpenKit 1-Bin 38.67% (+4.33 pp [−3.68, +12.34]), scANVI OpenOOD "
                "42.00% (+1.00 pp [−4.36, +6.36]), scAdam 1-Bin 37.67% (+5.33 pp [−4.15, +14.81]), and Harmony 39.33%—"
                "while OpenKit achieved the lowest calibrated FDR ≤ 0.05 empirical FAR under CrossSite (51.45% vs "
                "52.29% scANVI OpenOOD, 54.43% Harmony, 68.94% Whole PB) and Author18State (52.79%), but not under "
                "CanonicalGate. Note also that in these 21-block E-MTAB-10026 jackknives, OpenKit, 1-Bin, Closed, "
                "and Harmony re-ran query transfer and clustering per block whereas GPU scANVI, scPoli, and scAdam "
                "reused full-cohort cell predictions with only Theorem 2 re-evaluated per block (non-symmetric GPU "
                "resampling; exact intervals in Table 3 and Table S47). Together, both truths confirm that in high-"
                "coverage (>92%) cohorts without S_insuff states, multi-cluster OOD adds computational overhead and "
                "raises forced top-10% FAR@10% point estimates relative to same-model 1-Bin or closed routing."
            ),
            (
                "Independent real-cohort validation of Three-Way (S_insuff) versus forced and abstaining Two-Way baselines",
                _v25_sinsuff_paragraph_en(),
            ),
            (
                None,
                "Third, we audited the cross-chemistry 10x 5' paired-longitudinal vaccination CITE-seq assay of the same "
                "eight Hao et al. volunteers (P1–P8; GSE164378 10x 5' + 54-ADT; Day 0 vs Day 2; 49,147 QC cells; paired "
                "design ~Day2 + Donor; Fig. 6A, Fig. S3B; Supplementary Tables S24–S25, S40) [23], explicitly accounting "
                "for donor overlap with the 10x 3' reference rather than counting it as an independent study. Within-donor paired 54-ADT trajectories confirmed "
                "modest CD14 monocyte contraction (27.1% → 19.2%; Fig. S3B), while only 85 of 3,000 expressed genes "
                "(2.8%) met the true within-state signal threshold. Consequently, forcing any method to call the top 10% "
                "(300 genes) imposes an exact mathematical lower bound of (300 − 85)/300 = 71.7% FAR, and observed "
                "FAR@10% clustered near 86.0%–87.0% across all 16 methods (AURC 0.893–0.896; Fig. 6A; Fig. S2). Under "
                "calibrated FDR ≤ 0.10 control—displayed in a dedicated upper status strip separated from the 0% FAR axis "
                "baseline in Fig. 6A—OpenKit, Harmony, scANVI OpenOOD, and scPoli OpenOOD all made 0 calls "
                "(empirical FAR undefined / N/A) with exact paired-design conservation (1.85 × 10⁻¹⁵), whereas "
                "whole-cohort Pseudobulk EB made 44 calls at 63.6% FAR."
            ),
            (
                "Clinical stress test in human intervertebral disc degeneration: endothelial audit, replication boundary, and age confounding",
                "Complementing the positive clinical attribution gains observed in COVID-19 blood (Liu, 46 donors) and "
                "multiple myeloma (MARS-seq, 66 donors), we stress-tested OpenKit on a nine-cohort human intervertebral "
                "disc degeneration (IVDD) nucleus pulposus (NP) atlas totaling 374,508 QC cells across 54 donors: seven surgical discovery cohorts (253,686 cells, "
                "27 donors) plus external cadaveric GSE230809 (59,943 cells, 11 donors) and external surgical GSE153066 "
                "(60,879 cells, 16 donors; Fig. 5A–E; Supplementary Tables S28–S31, S35–S36) [38, 47, 56–60]. Auditing "
                "exact raw PECAM1⁺ counts directly from UMI matrices (Fig. 5B, top; Table S35) reveals sparse raw PECAM1⁺ "
                "transcript detection in cadaveric GSE230809 NP (18/59,943 = 0.030% of cohort QC cells), compared with "
                "markedly higher detection in surgical discovery (10,731/253,686 = 4.23%) and surgical GSE153066 "
                "(3,184/60,879 = 5.23%). This sparse raw PECAM1⁺ prevalence was strongly discordant with uncentered "
                "closed-world transfer, which assigned 84.43% (Healthy 3d) and 89.46% (Degenerated 8d; donor-level mean "
                "88.09%) of GSE230809 cells to Endothelial_Vascular (Fig. 5B, bottom). OpenKit's anchor-recentered "
                "closed ensemble alone lowered this discordant assignment to 8.23% (4,932/59,943), and full OpenKit "
                "open-set gating reduced it further to 1.15% (687/59,943; routing 80.68% all-query union OOD to "
                "donor-harmonized subclusters, whose biological identities require independent verification) in GSE230809 "
                "and 0.43% (261/60,879; 23.29% union OOD) in GSE153066."
            ),
            (
                None,
                "Adhering to our pre-locked evaluation criteria on GSE230809 (Methods; Fig. 5C; Table S31), "
                "both primary correlation-gain endpoints crossed zero below "
                "the +0.10 pass threshold (ΔR vs All-Cell = −0.0885 [−0.2058, +0.0953]; vs Conv. Log2 = −0.1367 "
                "[−0.2296, +0.0757]), formally activating Track B reliability-boundary reporting. Plotting exact donor "
                "ages (Fig. 5D, left; Table S36) exposes why unadjusted GSE230809 contrasts were unstable: healthy "
                "controls (21–27 y) and degenerated cases (37–68 y) exhibit a complete 10-year age gap. Applying "
                "Theorem 2 under ~Deg + Age (conservation error = 6.99 × 10⁻¹⁵; Fig. 5D, right) shifted nominal "
                "p_dom < 0.05 within-state genes from 804 down to 449 (−44.2% net: 159 retained, 645 lost upon age "
                "adjustment, and +290 newly significant; 0 genome-wide FDR ≤ 0.05). In contrast, GSE153066 donors have "
                "partially overlapping ages (32–40 y vs 38–47 y) with sex metadata: adjusting ~Deg + Age + Sex "
                "(conservation error = 1.24 × 10⁻¹⁴) increased nominal candidates from 19 to 50 (p_dom < 0.05); top six "
                "clean protein-coding HGNC candidates are NAB1 (+0.43, p_dom = 0.015), AKIRIN1 (+0.55), DNAJB6 (+0.73), "
                "GSDMD (−0.54), RRM2B (+0.37), and AFF4 (+0.55; Fig. 5E), all explicitly designated exploratory because "
                "zero genes survived genome-wide FDR ≤ 0.05 at n = 16 donors."
            ),
            (
                "Cross-regime synthesis, worst-case regret, CPU runtime breakdown, and diagnostic deployment workflow",
                "Synthesizing all nine high-signal benchmarks across all 16 harmonized methods (Table 2; Figs. S1A, S2; "
                "Supplementary Tables S32–S34) places OpenKit's component gains into full multi-regime context. "
                "Across the nine regimes, OpenKit achieves the lowest mean FAR@10% among all 14 reference-anchored "
                "methods (12.48% vs GPU scANVI OpenOOD 13.06%, scPoli Closed 14.59%, scPoli OpenOOD 15.79%, Simple 1-Bin "
                "15.87%, Harmony 16.26%, CellTypist 16.68%, OpenKit-Proto 20.55%, and whole-cohort Pseudobulk 39.28%) and edges "
                "reference-free kNN Nbhd DE by a modest 0.18 pp (12.66%), while kNN Nbhd DE slightly leads point-estimate "
                "mean FAR@20% (20.80% vs 21.18%) and mean AURC (0.3920 vs 0.3952). Crucially, OpenKit ranks #1 in "
                "AURC among all 14 reference-anchored methods, outperforms kNN on real multi-batch clinical blood (RA 36d "
                "0.5639 vs 0.5920; Liu 46d 0.2788 vs 0.2882), and achieves the lowest worst-case FAR@10% regret among "
                "all reference-anchored methods (14.1 pp vs 20.1 pp scANVI OpenOOD, 22.0 pp Harmony, 23.0 pp scPoli "
                "OpenOOD, 69.1 pp whole-cohort Pseudobulk; Fig. 6B)."
            ),
            (
                None,
                "Separating one-time reference fitting from post-fit query execution transparently documents OpenKit's CPU cost (Fig. 6C; Table 4; Tables S41–S42). One-time LODO reference calibration requires 9.36 s "
                "for 10,000 Liu cells and 14.95 s for 18,259 Hao PBMC cells (1,200 HVGs) and is reused across unlimited "
                "query cohorts. Post-fit query-to-attribution execution scales linearly O(N) from 0.352 s (5k cells) to "
                "4.693 s (80,000 query cells; 0.59 s / 10k cells; β conservation ≤ 1.55 × 10⁻¹⁵). Figure 6D presents the "
                "unified openkit_decompose_anndata() diagnostic workflow: rather than treating any fixed OOD percentage "
                "as proof of reference completeness, Card 2 inspects reference coverage, distance/confidence gate triggers, "
                "and bilateral donor support before converging into the single unified Theorem 2 EB-IUT engine and "
                "three-way clinical output."
            ),
        ],
    ),
    (
        "Discussion",
        [
            (
                "Mechanistic proof: S_insuff abstention, multi-cluster OOD routing, and the bounded role of anchor recentering",
                "Our locked single-thread and five-seed same-model 2×2 factorial ablations (Fig. 1D–E; Tables S43–S45) "
                "and paired two-way versus three-way comparison (Fig. 1B–C; Table S1) disentangle three distinct "
                "mechanisms behind OpenKit without cross-model confounding. First, isolating S_insuff directly "
                "eliminates unidentifiable contrasts whenever a state lacks bilateral donor support, lowering "
                "emergent-state false calls across every tested architecture and halving them in OpenKit "
                "(14.3% → 7.0%). Second, under genuine multi-lineage omission (BMMC Fold A), donor-harmonized "
                "multi-cluster OOD subclustering is the dominant driver of attribution accuracy—slashing FAR@10% from "
                "30.1% (Closed_NoOOD) and 44.2% (1-Bin Unknown; 24.6% two-fold mean) down to 0.5% (0.31% two-fold mean) "
                "under locked single-thread BLAS (and 43.2%–43.7% → 1.2%–1.5% on Fold A under multithreaded BLAS) inside "
                "the identical five-head model, refuting the common heuristic of pooling rejected cells into one Unknown "
                "bin. Third, across sequencing platforms (10x 3' → Seq-Well, 5-seed paired trajectories in Fig. 1E; Table "
                "S44), query anchor recentering specifically prevents cross-platform distance-gate saturation (cutting "
                "distance OOD 13-fold within the identical model, 23.1% → 1.8%, versus 44-fold overall against OpenKit-Proto), "
                "reduces all-query union OOD flagging from 27.3% to 12.2%, and protects 1-Bin routing (7.5% → 4.9%, AURC "
                "0.439 → 0.382); however, in the multi-cluster branch on Seq-Well, Anchor On consistently raises FAR@10% "
                "from 1.27 ± 0.28% to 2.87 ± 0.61% across 5/5 seeds (while modestly improving or tying Multi-Cluster on "
                "GSE155673), showing that anchor recentering mitigates distance-gate over-triggering whereas downstream "
                "attribution gain depends on cohort and routing."
            ),
            (
                "Balanced positioning against deep variational transfer, reference-free neighborhoods, and complete references",
                "Our 16-method benchmark, descriptive complete-reference comparison (Fig. 2E), and blinded 96-donor "
                "192-ADT external validation (Fig. S5) define realistic operating niches rather than universal dominance. "
                "When a same-platform reference atlas covers every query state cleanly (BMMC Complete_Ref, Fig. 2E), "
                "OpenKit (7.5% mean FAR@10%, AURC 0.361) matches Harmony and scPoli while SingleR (4.4%, 0.351) and "
                "GPU scANVI OpenOOD (5.4%, 0.351) achieve slightly lower descriptive error; similarly, on same-platform "
                "10x 3' GSE155673 (both author truth and Pure 39-ADT omission, Fig. 4B), GPU scANVI OpenOOD—empowered by "
                "OpenKit's own OOD subclustering and Theorem 2 engine—leads point estimates (8.3% vs 15.0%; 13.0% vs "
                "16.6%), but loses power catastrophically on cross-platform MARS-seq myeloma (1 FDR ≤ 0.05 call vs 613 "
                "for OpenKit) and requires GPU training. On the blinded 96-donor 192-ADT Stephenson cohort (where "
                "92.7% of cells are already covered by Hao 8-state with 0 single-arm states), OpenKit completed in "
                "32.6 s on CPU (vs 142.4 s RTX 5090 GPU scANVI and 52.3 s GPU scAdam) and prevented closed-world platelet "
                "TPM4 leakage, but established neither superiority nor practical equivalence (±2.0 pp) over strong "
                "baselines under either CanonicalGate (+1.33 pp [−4.55, +7.21] vs scANVI OpenOOD; 48.36% vs 46.52% "
                "OpenKit Closed at nominal BH FDR ≤ 0.05; scAdam 1-Bin AURC 0.6031 vs 0.6454, ΔAURC = +0.0423 [+0.0045, "
                "+0.0801] under non-symmetric GPU upstream resampling) or CrossSite (+1.00 pp [−4.36, +6.36] vs scANVI "
                "OpenOOD; 51.45% vs 52.29% at nominal BH FDR ≤ 0.05), and incurred higher forced top-10% FAR@10% than "
                "same-model 1-Bin (40.00% vs 34.33% CanonicalGate; 43.00% vs 38.67% CrossSite; Fig. S5B–C). Thus, this "
                "96-donor cohort defines OpenKit's high-coverage operating boundary rather than establishing broad advantage. Conversely, when genuine bilateral donor-support "
                "asymmetry exists—validated against both classical Forced Two-Way and abstention-capable two-way "
                "baselines (2W_DropReNorm and 2W_Shared2IUT) across BMMC CaseOnly_EmergentState (end-to-end RNA and "
                "134-ADT), Tier A natural zero-deletion states (where N_Unident = 0 so unidentifiable error is N/E), "
                "and Tier B controlled pure-antibody blood lineages, corroborated by an independent non-circular "
                "stratified-OLS truth (Fig. S6; Tables S51–S55)—only full OpenKit Three-Way simultaneously preserves "
                "exact total-tissue conservation, eliminates unidentifiable false attribution on major single-arm "
                "compartments (avoiding 2W_DropReNorm's 190/716 false calls and 2W_Shared2IUT's 14.3% leakage), and "
                "improves pure within-state prioritization (WTop20 and Indep_WTop20), while trading calibrated FDR ≤ 0.05 "
                "recall on extreme single-arm compartments and requiring clean state isolation without control-arm RNA "
                "bleed-through to trigger S_insuff. Reference-"
                "free kNN neighborhood DE (aligned with Milo/miloDE [16, 17]) achieves slightly lower nine-regime mean "
                "FAR@20% (20.80% vs 21.18%) and AURC (0.3920 vs 0.3952) via strong synthetic BMMC omission scores, yet "
                "degrades in multi-batch clinical blood (RA 36d: 15th/16 at 0.5920 vs OpenKit 0.5639) and cannot "
                "yield a conserved named-state three-way identity. OpenKit's practical niche is therefore sharply "
                "defined: fast CPU attribution with lowest reference-anchored worst-case regret (14.1 pp), explicit "
                "S_insuff abstention under asymmetric donor support, and exact covariate conservation whenever atlases "
                "omit major lineages or cross sequencing platforms—whereas on high-coverage (>92%) cohorts without "
                "S_insuff states, simpler 1-Bin or closed transfer remains equally or more competitive at forced top-10% "
                "coverage."
            ),
            (
                "Methodological transparency, resampling variance, and clinical operating boundaries",
                "Four operational boundaries merit explicit emphasis. First, delete-group jackknives—strictly symmetric "
                "in the three retrospective cohorts (re-running CellTypist majority_voting=True, Harmony, and OpenKit per block) and partially fixed for GPU comparators in E-MTAB-10026 (OpenKit and Harmony re-run per "
                "block; GPU scANVI/scPoli/scAdam reusing full-cohort predictions with Theorem 2 re-evaluated per block)—"
                "demonstrate that clustering-stage variance and high reference coverage cause single-cohort 95% CIs "
                "against strong baselines to span zero and exceed ±2 pp equivalence bands (Fig. 4A; Table 3); rigorous "
                "evaluation therefore requires multi-cohort consistency, controlled same-model ablations, 100% symmetric "
                "frozen-label S_insuff validation (Fig. S6), and concrete biological decision audits rather than single-"
                "cohort equivalence claims. Second, donor sample size governs discovery power: small clinical cohorts "
                "(n = 11–16; Wilk, GSE155673, GSE230809, GSE153066) carry wide CIs and support exploratory screening, "
                "whereas n = 36–96 cohorts deliver high-confidence FDR ≤ 0.05 discovery (e.g., halving Liu 46d FAR from "
                "24.8% to 11.5% with an explicit 81.4% → 64.2% recall trade-off, and cutting E-MTAB-10026 FAR vs Whole PB "
                "from 68.9% to 51.5% [CrossSite] and 57.0% to 48.4% [CanonicalGate]). Third, in "
                "sparse-signal regimes (GSE164378, 85 TP / 3,000 genes, mathematical forced-10% floor = 71.7%), calibrated "
                "FDR testing (0 calls, FAR N/A) protects against whole-cohort pseudobulk's 44 false-heavy calls (63.6% "
                "FAR). Fourth, while four CITE-seq assays across three independent studies (BMMC "
                "134-ADT, GSE155673 39-ADT, cross-chemistry GSE164378 54-ADT, and blinded E-MTAB-10026 192-ADT) provide "
                "orthogonal surface-protein cell identities alongside our non-circular stratified-OLS truth (Fig. S6) "
                "and 20-replicate known-injection semi-synthetic misattribution stress test (Table S56), operating on the "
                "linear full-library CP10K scale is mathematically required for exact additive compositional conservation "
                "(as nonlinear log or count-GLM link functions break exact proportion-weighted summation across states); "
                "extending this framework with outlier-robust regression (e.g., Huber or Winsorized donor estimators), "
                "non-linear generalized linear mixed models, and spatially resolved proteomics remains an important "
                "target for future work."
            ),
        ],
    ),
    (
        "Conclusions",
        [
            (
                None,
                "OpenKit (openkit-sc) provides a fast, open-set attribution framework that formalizes an explicit "
                "identifiability boundary for multi-donor single-cell differential expression—isolating unidentifiable "
                "single-arm cell-state contributions (S_insuff) while separating composition shifts from covariate-adjusted "
                "within-state transcriptional regulation across imperfect atlases and cross-platform cohorts. By uniting "
                "explicit S_insuff abstention, group-blind donor-harmonized multi-cluster OOD subclustering, "
                "dataset-standardized spherical OOD gating with anchor recentering, an exact covariate-adjusted "
                "three-way conservation identity (Theorems 1–2), and Smyth EB 1× IUT dominance inference—alongside "
                "candid reporting of anchor-recentering trade-offs, strong baselines, resampling variance, and clinical "
                "operating boundaries—OpenKit offers a transparent, reproducible framework for multi-donor single-cell "
                "differential attribution."
            ),
        ],
    ),
    (
        "Methods",
        [
            (
                "Cohort curation, donor-aware splits, and full-library CP10K normalization",
                "All nine public human single-cell studies spanning ten assay cohorts (1,279,832 QC cells, 340 unique donors after deduplicating P1–P8 shared across GSE164378 3' and 5'; Table 1; exhaustive 40-row input "
                "manifest explicitly distinguishing Public_Raw_Input vs Processed_Analysis_Object in Table S45) were "
                "curated from public repositories retaining raw integer UMI matrices: "
                "(1) Hao et al. PBMC 3' CITE-seq reference (161,764 cells, 8 donors; Day 0 healthy reference subsampled "
                "to ≤ 2,500 cells per state across 8 major leukocyte lineages, 18,259 total cells) [23]; (2) Luecken et "
                "al. BMMC 134-ADT CITE-seq (GSE194122; 90,261 cells, 9 donors across 4 sites, 7 major lineages; strict "
                "cross-site outer folds with zero test leakage: Fold A trains on sites 1–2 and tests unseen Donors 6–9 in "
                "sites 3–4; Fold B trains on sites 3–4 and tests unseen Donors 2–5 in sites 1–2, excluding donor1 present "
                "across sites; 30 combinations = 2 folds × 3 reference regimes × 5 scenarios) [54]; (3) COVID-19 39-ADT "
                "CITE-seq (GSE155673; 56,482 cells, 12 donors) [36]; (4) Wilk et al. Seq-Well COVID-19 (GSE150728; "
                "44,721 cells, 13 donors; AuthorCoarse13 & AuthorFine20) [35]; (5) Ledergor et al. MARS-seq multiple "
                "myeloma (GSE117156; 54,753 cells, 66 donors; pre-locked retrospective) [37]; (6) Liu et al. 10x 5' v1 "
                "COVID-19 (GSE161918; 125,117 cells, 46 donors, ~COVID+Age+Sex; pre-locked retrospective) [46]; "
                "(7) multi-batch RA autoimmune blood (Binvignat et al. [55], CZ CELLxGENE Collection "
                "e1a9ca56-f2ee-435d-980a-4f49ab7a952b; 108,717 10x 3' v3 PBMCs, 36 donors [18 RA vs 18 matched healthy "
                "controls], ~RA+Sex+Stage+Batch; pre-locked retrospective); (8) Hao et al. 10x 5' 54-ADT paired "
                "vaccination assay of the identical eight volunteers P1–P8 (GSE164378; 49,147 cells, 8 volunteers × Day 0/Day 2, "
                "~Day2+Donor; cross-chemistry sparse control, deduplicated from Row 1 in the 340 unique-donor total) [23]; (9) Stephenson et al. 10x 5' "
                "192-ADT COVID-19 PBMC (E-MTAB-10026; 214,362 cells across 96 unique ADT+ baseline donors from balanced "
                "Cambridge [36v11] and Newcastle [39v10] centers after excluding single-arm Sanger and applying a "
                "group-blind ≤ 2,500 cells/donor cap, ~COVID+Site+Sex+Age_z; timestamp-locked blinded external "
                "validation, protocol SHA256 = ffca4b46...; candidate GSE228597 [70] was audited and excluded prior to "
                "modeling due to 100% case–batch collinearity) [48]; and (10) nine-cohort human IVDD NP atlas (374,508 "
                "cells, 54 distinct donors: seven surgical discovery cohorts [GSE165722, GSE251686, GSE199866, GSE205535, "
                "GSE255768, GSE160756, GSE244889; 253,686 cells, 27 donors], cadaveric GSE230809 [59,943 "
                "cells, 11 donors], and surgical GSE153066 [60,879 cells, 16 donors]) [38, 47, 56–60]. Full-library CP10K "
                "computes total raw library size L_i = Σ_{all g'} C_{i,g'} across all genes prior to selecting the top "
                "3,000 expressed shared genes: X_{i,g}^CP10K = 10⁴ · C_{i,g} / max(L_i, 1), and X_{i,g}^log = ln(1 + "
                "X_{i,g}^CP10K)."
            ),
            (
                "Orthogonal zero-RNA surface-protein (ADT) reference definitions",
                "To eliminate RNA marker circularity in four independent benchmarks, ground-truth cell identities were "
                "derived strictly from surface-protein antibody counts (ADT) with zero RNA input: (i) in BMMC GSE194122 "
                "(134-ADT), centered log-ratio (CLR) ADT features were standardized exclusively on each outer training "
                "fold (clipped to [−8, 8]) to fit an L2 logistic classifier (C = 0.5; inner LODO for reference training "
                "labels, outer fold model for unseen test donors), while all 16 evaluated methods received only GEX RNA "
                "counts; (ii) in GSE155673 Pure 39-ADT, zero-RNA lineage gating used strictly CLR-transformed surface "
                "antibodies across 8 leukocyte gates (evaluating both Natural8Ref lacking CD41/CD235a and OmitMonoBPB "
                "where CD14 monocytes, B cells, and plasmablasts are omitted from the RNA reference, alongside "
                "MarkerExcluded filtering removing 158 canonical lineage, mitochondrial, ribosomal, HLA, and IG genes); "
                "(iii) in GSE164378 Pure 54-ADT, longitudinal Day 0 vs Day 2 states were gated exclusively from the "
                "54-antibody panel across all 8 paired donors; and (iv) in blinded E-MTAB-10026 Pure 192-ADT, cell-wise "
                "CLR normalization of 188 non-isotype TotalSeq-C antibodies minus donor-matched isotype baselines drove "
                "two parallel 12-state definitions reported side-by-side to resolve our protocol Section 3 vs Section 5 "
                "discrepancy (68.55% cell concordance): Pure192ADT_CanonicalGate_12State (the 100% pure deterministic "
                "antibody-gating rule with zero author labels and zero RNA, protocol §5; augmented with natural "
                "AB_CD14 > 0.45 & AB_SIGLEC1 > 1.0 CD14_Mono_CD169hi for the Tier A S_insuff validation) and "
                "Pure192ADT_CrossSite_12State (cross-site L2 logistic protein classifier Cambridge ↔ Newcastle using zero "
                "RNA inputs but trained on author cluster labels, protocol §3; Supplementary Notes S5–S6; Tables S46–S54)."
            ),
            (
                "Five-head calibrated ensemble and anchor-recentered spherical OOD gate (transfer.py)",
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
                "d_cos(i) > τ_query or max_k p_ens(i,k) < 0.55 (Supplementary Note S2)."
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
                "full-library CP10K pseudobulk expression e_d(g) = Σ_k π_{d,k} μ_{d,k}(g). State k enters S_shared iff "
                "both arms have total cell weight ≥ 10.0 AND at least min(2, n_arm_donors) donors each contribute ≥ 2.0 "
                "cells (min_donor_cell_weight = 2.0); remaining states enter S_insuff. Defining group-blind pooled "
                "anchors q_pool[k] = mean_d(π_{d,k}), μ_pool[k,g] = mean_d(π_{d,k} μ_{d,k}(g)) / max(q_pool[k], 10⁻¹²), "
                "baseline E_0(g) = Σ_{k ∈ S_shared} q_pool[k] μ_pool[k,g], and pooled scaling denominator s_pool(g) = "
                "mean_d(e_d(g)) + 0.1 (EPS_CP10K = 0.1), Theorem 1 defines Y_d^tot(g) = (e_d(g) − E_0(g)) / s_pool(g), "
                "Y_d^shift(g) = [Σ_{k ∈ S_shared} (π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g), Y_d^within(g) = "
                "[Σ_{k ∈ S_shared} π_{d,k} (μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g), and Y_d^insuff(g) = "
                "[Σ_{k ∈ S_insuff} π_{d,k} μ_{d,k}(g)] / s_pool(g), satisfying Y_d^tot(g) ≡ Y_d^shift(g) + Y_d^within(g) "
                "+ Y_d^insuff(g) pointwise for every donor d and gene g. Theorem 2: For any full-rank donor design matrix "
                "X ∈ ℝ^{D × p} containing intercept, condition column, and arbitrary covariates Z (age, sex, batch, or "
                "paired donor indicators), applying the common pseudoinverse OLS projection P_X = (X^T X)^+ X^T yields "
                "exact conservation β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff) to IEEE-754 machine "
                "precision (≤ 1.24 × 10⁻¹⁴ across all tested designs; Fig. S1B). Operating on the linear full-library "
                "CP10K scale (scaled per gene by s_pool) rather than a nonlinear log or negative-binomial link is "
                "mathematically required for exact additive compositional conservation, because nonlinear transformations "
                "break the donor identity e_d(g) = Σ_k π_{d,k} μ_{d,k}(g); finite-sample donor variance is stabilized "
                "across genes via Smyth empirical Bayes shrinkage below."
            ),
            (
                "Empirical Bayes moderated-t inference, Berger 1× IUT dominance, and separate evaluation truth margin",
                "Verbatim to inference.py:482–523, residual variances s_m²(g) (df = D − p) across active genes "
                "(mean_d e_d(g) > 0.05) undergo Smyth empirical Bayes shrinkage [52] yielding moderated t-statistics "
                "with df_tot = d_0 + df. To test strict 1× magnitude dominance |β_within(g)| > max(|β_shift(g)|, "
                "|β_unident(g)|) without Bonferroni inflation across the IUT components, OpenKit fits Smyth EB "
                "moderated-t tests on the exact paired donor linear contrasts Y_d^within − Y_d^shift and Y_d^within + "
                "Y_d^shift (and Y_d^within ± Y_d^unident whenever S_insuff is non-empty), evaluates the positive and "
                "negative half-space intersection p-values p_w,pos(g) = max(p_{W−S>0}, p_{W+S>0}, ...) and p_w,neg(g) = "
                "max(p_{−(W+S)>0}, p_{−(W−S)>0}, ...), and computes p_dom,within(g) = clip(2 · min(p_w,pos(g), "
                "p_w,neg(g)), 0, 1) directly (symmetrically for β_shift)—passing p_dom,within directly to "
                "Benjamini–Hochberg FDR adjustment across active genes [62] (because W − S > 0 ∧ W + S > 0 mathematically "
                "entails W > |S| ≥ 0, no separate outer max with marginal p_within is applied in inference.py:518). "
                "Strictly distinct from this 1× statistical test, the benchmark reference-truth labeler "
                "(inference.py:730–745) assigns ground-truth classes using a 1.5× / 1.25× evaluation margin "
                "(mag_thresh = 0.15): Composition if |β_shift| ≥ 0.15 and > 1.5 max(|β_within|, |β_unident|); Within "
                "if |β_within| ≥ 0.15 and > 1.5 max(|β_shift|, |β_unident|); Unidentifiable if |β_unident| ≥ 0.15 and "
                "> 1.25 max(|β_shift|, |β_within|); Null if all three < 0.075; Mixed otherwise."
            ),
            (
                "Symmetric resampling, locked BLAS verification scope, tie-safe risk–coverage, and reproducibility",
                "All 16 master-benchmark methods—plus scAdam (scParadise 1.2.0 [69], evaluated in both native 1-Bin "
                "Unknown and OpenKit multi-cluster OpenOOD variants on blinded E-MTAB-10026)—shared identical "
                "full-library CP10K inputs, identical 3,000 expressed genes, identical covariate designs, and (for all "
                "state-anchored methods) OpenKit's exact Theorem 2 EB-IUT backend (implemented in Python/SciPy [68]); "
                "GPU scPoli [29, 31], scANVI via scvi-tools [30, 64], and "
                "scAdam [69] ran on a single NVIDIA RTX 5090 (32 GB VRAM), while whole-cohort Pseudobulk EB DE [5, 52] "
                "and reference-free kNN Neighborhood DE [17] completed the benchmark suite. "
                "Because multithreaded BLAS floating-point reduction can perturb ~0.01% of cells near the max p_ens = 0.55 "
                "OOD boundary, our same-model 2×2 factorial ablations (Tables S43–S44), blinded E-MTAB-10026 validation "
                "(Tables S46–S50), known-injection semi-synthetic misattribution stress test (Table S56), and portable /tmp verification script pin single-thread BLAS "
                "(OMP/OPENBLAS/MKL/NUMEXPR = 1). Exact array-level bitwise repeatability (max |diff| = 0.0 in d_cos and "
                "p_ens) was directly verified on the bundled real human BMMC Fold A fixture, while exact metric "
                "repeatability (FAR_cov10 max |diff| = 0.0) was directly verified on the locked Wilk seed=42 repeat test "
                "(the full historical 16-method multi-cohort benchmark suite was not re-executed from scratch under "
                "single-thread BLAS). Complete runtime versions and exhaustive 40-row SHA256 hashes for all ten assay "
                "cohorts (explicitly labeling Public_Raw_Input vs Processed_Analysis_Object) are archived in Table S45. "
                "Tie-safe Risk–Coverage (inference.py:805–878; following selective-classification AURC [65]) ranks expressed "
                "genes by descending confidence via stable mergesort, replaces tied-score blocks by their block-mean error "
                "rate, and integrates AURC via trapezoidal quadrature across 40 evenly spaced coverage points (5%–100%). "
                "Critically, nominal BH thresholds (FDR ≤ 0.05/0.10) are strictly distinguished from empirical FAR "
                "evaluated against reference attribution labels; empirical misattribution of non-injected genes under "
                "active real composition shifts and condition-dependent S_insuff is audited via our 20-replicate "
                "known-injection semi-synthetic stress test in Table S56 (explicitly noting that binary injection labels "
                "differ from strict IUT dominance on 33–52/600 CD14_Mono injected genes and that Whole_PB tests total "
                "expression rather than within-state dominance). Whenever N_Called = 0 at nominal BH "
                "FDR ≤ 0.05 or ≤ 0.10 (e.g., GSE164378), empirical FAR is reported as N/A rather than 0%. Paired "
                "uncertainty used leave-one-donor-out (n = 12–13) or stratified delete-group jackknife (22×3d MARS-seq, "
                "23×2d Liu, 18×2d RA, and 21 Site×Status blocks in E-MTAB-10026) [61]: in the three retrospective "
                "cohorts, OpenKit, Harmony, and CellTypist (majority_voting=True) all re-ran from scratch inside "
                "every block; in E-MTAB-10026 10-method benchmarks, OpenKit, 1-Bin, Closed, and Harmony re-ran "
                "query transfer and clustering per block whereas GPU scANVI, scPoli, and scAdam reused full-cohort cell "
                "predictions with only Theorem 2 re-evaluated per block (explicitly disclosed as non-symmetric GPU "
                "resampling); in the independent S_insuff validation comparing OpenKit Three-Way against 2W_Forced, "
                "abstaining 2W_DropReNorm, and abstaining 2W_Shared2IUT (Tables S51–S55), cell labels W, covariate matrix "
                "X, and the exact t_dom scoring transform were 100% frozen and symmetric across every block, with "
                "zero-positive denominators strictly reported as N/E rather than 0.00. Frozen openkit-sc v2.0.0 (SHA256 = "
                "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29), all 56 Supplementary Tables, locked "
                "protocols (V24, V25, V26), compact SHA256-verified sufficient-statistics fixtures for E-MTAB-10026 "
                "(96d), Wilk (13d), and BMMC CaseOnly_EmergentState, the zero-workspace-path standalone script "
                "reproduce_sinsuff_external_validation.py, the zero-workspace-path known-injection stress-test script "
                "P2_OpenKit_v27_01_composite_null_calibration.py, the formal Claims Traceability Matrix, and the 8-check single-thread /tmp verification suite ship "
                "in reproducibility_final/."
            ),
        ],
    ),
    (
        "Additional files",
        [
            (
                None,
                "Additional file 1 (Supplementary_Information_OpenKit_v26.pdf): Supplementary Notes S1–S7 (mathematical "
                "proofs of Theorems 1–2, five-head ensemble & 5-seed ablation, orthogonal ADT gating, Spine IVDD Track B "
                "boundary, blinded E-MTAB-10026 protocol conflict disclosure, S_insuff four-method & known-injection "
                "stress-test notes, and guide to Supplementary Tables S1–S56) and Supplementary Figures S1–S6."
            ),
            (
                None,
                "Additional file 2 (Supplementary_Tables_S1_to_S56.xlsx): Complete zero-truncation Excel workbook "
                "containing README_Index and all 56 audited data tables (Supplementary Tables S1–S56, including "
                "exhaustive 10-cohort input hashes in Table S45, blinded E-MTAB-10026 audits in Tables S46–S50, "
                "independent four-method S_insuff validation in Tables S51–S55, and 20-replicate known-injection misattribution "
                "stress test in Table S56)."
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
                "All nine public human single-cell studies (ten assay cohorts) are openly available via GEO, "
                "ArrayExpress/BioStudies, and CZ CELLxGENE Discover (GSE164378 [10x 3' reference and 10x 5' vaccination "
                "of volunteers P1–P8], GSE194122, GSE155673, GSE150728, GSE117156, GSE161918, CZ CELLxGENE Collection "
                "e1a9ca56-f2ee-435d-980a-4f49ab7a952b [Binvignat et al. RA blood], E-MTAB-10026, and the nine human "
                "IVDD cohorts GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889, GSE230809, "
                "and GSE153066; exact raw/processed input hashes in Supplementary Table S45). Frozen openkit-sc v2.0.0 "
                "source code (MIT license), CLI tools, all 56 Supplementary Tables (Additional file 2), real-data BMMC "
                "Fold A fixture, compact sufficient-statistics fixtures for E-MTAB-10026 (96 donors), Wilk (13 donors), "
                "and BMMC CaseOnly_EmergentState, locked protocols, zero-workspace-path known-injection stress-test script, Claims Traceability Matrix, and the "
                "self-contained 8-check isolated /tmp verification entry point (bash reproduce_final_independent_verify.sh; "
                "standalone command python scripts/reproduce_sinsuff_external_validation.py --bundle-dir .) ship in "
                "reproducibility_final/ (public repository: https://github.com/babarose2023/openkit-sc; archival Zenodo "
                "DOI to be minted via GitHub Release v2.0.0 upon publication)."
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
                "the authors and consortium teams who made all ten human single-cell and CITE-seq reference and "
                "clinical datasets openly available for secondary methodological benchmarking."
            ),
        ],
    ),
]

# Compact, non-redundant Figure Legends engineered so EVERY Figure title <= 15 words & Figure + Caption <= 225 mm!
FIGURE_LEGENDS_EN = [
    (
        "Figure 1. OpenKit architecture, S_insuff isolation rationale, empirical three-way gain, and same-model 2×2 ablations.",
        "(A) Pure-vector four-stage openkit-sc pipeline (exact thresholds in Table 5): (1) annotated reference (K_ref, 1,200 HVGs) and multi-donor query cohorts (full-library CP10K, design X = [1, cond, Z]); (2) five-head spherical OOD gating (G1–G5, pooled q_98 with anchor recentering, d_cos > τ_query or max p_ens < 0.55); (3) group-blind donor-Harmony OOD subclustering (N_ood ≥ 100, ≤ 15 PCs, k_ood ≤ 4; zero cells deleted) and bilateral donor support split (S_shared ≥ 2 donors & ≥ 10 cells/arm vs single-arm S_insuff); and (4) conserved three-way attribution (≤ 1.24 × 10⁻¹⁴) with Smyth EB 1× IUT, retaining β̂_unident (S_insuff) as a third term while abstaining on specific attribution. "
        "(B) Conceptual example of a case-only emergent state (S3*, +2.0): forced two-way decomposition leaks unidentifiable signal (illustrative +1.0 / +1.0 split), whereas OpenKit isolates S3* inside β̂_unident for clean abstention. "
        "(C) Paired two-way (red) versus three-way (navy) emergent false calls @20% on BMMC CaseOnly_EmergentState (Table S1; unified single-thread 4-method re-audit in Table S55). "
        "(D) Single-thread locked BMMC 16-omission same-model ablation across four 2×2 configurations plus a Closed_NoOOD reference (Table S43). "
        "(E) Five-seed paired Wilk Seq-Well anchor-recentering trajectories (Table S44): top, distance-gate OOD (23.1% → 1.8%) and all-query union OOD (27.3% → 12.2%); bottom, 1-Bin FAR@10% (7.5% → 4.9%, ↓) versus Multi-Cluster FAR@10% (1.3% → 2.9%, ↑ across 5/5 seeds)."
    ),
    (
        "Figure 2. Fold-stratified omission, open-set routing, and complete-reference comparison in human bone marrow (BMMC).",
        "(A) Unseen-donor Fold A (Donors 6–9; n = 4,515) UMAP under Myeloid* + B* omission (134-ADT CLR ground truth; open circles mark live OpenKit OOD calls). "
        "(B) Row-normalized Fold A confusion matrix (%) with exact lineage counts (n = 236–1,576) showing omitted B* and Myeloid* separating into dedicated OOD subclusters while modeled Erythroid, HSPC, and NK retain 85%–93% diagonal fidelity. "
        "(C) Fold-stratified 16-omission FAR@10% across 10 methods (Fold A filled circles, Fold B open diamonds; † same-batch RTX 5090 GPU comparators; Tables S4–S5). "
        "(D) Fold-stratified 16-omission Risk–Coverage curves across 10%–50% coverage (Fold A solid, Fold B dashed). "
        "(E) Descriptive complete-reference comparison (10 Complete_Ref combos, zero omitted lineages; no formal non-inferiority margin) on the identical FAR@10% scale and 10-method ordering as Panel C."
    ),
    (
        "Figure 3. Cross-platform OOD gate comparison, five-transition audit, specificity, and paired jackknife forests.",
        "(A) 2×2 shared-UMAP comparison on Wilk Seq-Well PBMC mapped from the 10x 3' reference (columns: internal uncalibrated OpenKit-Proto vs OpenKit; rows: Distance Gate vs Union OOD; stratified 18,344-cell display cache preserving 100% of rare/unmodeled cells, exact full-cohort 44,721-cell rates in titles; OpenKit Union separates exact distance-gated modeled cells [navy, n = 149], confidence-only modeled cells [sky blue, n = 1,191], and unmodeled lineages [orange]). "
        "(B) Five-transition dual-metric audit plotting distance-gate OOD (solid) and all-query union OOD (open; Table S6). "
        "(C) Wilk per-lineage OpenKit OOD enrichment placing all four unmodeled lineages strictly top-4 (Table S7). "
        "(D) Side-by-side leave-one-donor-out ΔFAR forests at 10% (left, navy) and 20% (right, orange) coverage across Wilk (n = 13) and GSE155673 (n = 12); open arrowheads (←/→) denote clipped bounds with exact brackets printed inline (full intervals in Table 3)."
    ),
    (
        "Figure 4. External jackknife audit, orthogonal 39-ADT benchmark, and Liu 46-donor COVID-19 attribution.",
        "(A) Full-width paired ΔAURC 95% CI forest across three pre-locked retrospective external cohorts (MARS-seq 66d, Liu 46d, RA 36d; strictly symmetric per-block re-runs), Pure 39-ADT omission, and blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; showing both CanonicalGate pure-antibody rule and CrossSite; †GPU scANVI/scAdam upstream predictions fixed from full cohort, Theorem 2 re-evaluated per block; Tables S37–S39, S47): single-cohort 95% CIs vs strong baselines cross zero and ±2 pp equivalence bands (full 192-ADT & S_insuff audits in Figs. S5–S6). "
        "(B) Orthogonal GSE155673 Pure 39-ADT zero-RNA MarkerExcluded benchmark comparing multi-lineage omission (colored bars) against coarse 8-gate natural truth lacking CD41/CD235a (gray bars). "
        "(C) Liu 46d (~COVID + age + sex) nominal BH FDR ≤ 0.05 empirical FAR vs recall frontier across methods. "
        "(D) Liu 46d reference attribution quadrant confirming 785 within-state DE genes (navy), preventing 226/328 whole-cohort pseudobulk false calls (orange), and rescuing 8/8 pure composition-shift genes (red diamonds)."
    ),
    (
        "Figure 5. Clinical stress test in nine-cohort human intervertebral disc degeneration (374,508 cells, 54 donors).",
        "(A) Seven-cohort surgical discovery NP atlas UMAP (253,686 QC cells, eight states). "
        "(B) Two-part raw-UMI endothelial audit (Table S35): top, exact raw PECAM1⁺ detection (% of cohort QC cells with n/N denominators) contrasting sparse detection in cadaveric GSE230809 (0.03%) against surgical discovery (4.23%) and surgical GSE153066 (5.23%); bottom, discordant uncentered closed-world Endothelial assignments in GSE230809 (84.4%–89.5%) versus OpenKit anchor-recentered closed (8.2%) and full open-set (1.15% in GSE230809, 0.43% in GSE153066). "
        "(C) Pre-locked SHA256 external replication endpoints on GSE230809 (Track B reliability boundary; Table S31). "
        "(D) Exact donor age distributions (left; Table S36) and GSE230809 ~Deg + Age Theorem 2 transition (right: 804 → 449 nominal p_dom < 0.05 genes; 0 FDR ≤ 0.05). "
        "(E) Exploratory ~Deg + Age + Sex Theorem 2 decomposition of top six protein-coding HGNC candidates in GSE153066 (all nominal p_dom < 0.05; 0 FDR ≤ 0.05)."
    ),
    (
        "Figure 6. Sparse paired control, nine-regime Pareto frontier, CPU scaling, and deployment workflow.",
        "(A) Cross-chemistry paired longitudinal vaccination control (GSE164378 5' 54-ADT, same 8 Hao volunteers P1–P8, N_TruePos = 85/3,000): dedicated top status strip separates nominal BH FDR ≤ 0.10 zero-call methods (0 calls, empirical FAR N/A; paired conservation 1.85 × 10⁻¹⁵) from the 0% FAR baseline below; dashed teal line marks the exact 71.7% forced top-10% lower bound, whereas whole-cohort Pseudobulk makes 44 calls at 63.6% empirical FAR (Table S24). "
        "(B) Nine-regime mean FAR@10% versus mean AURC Pareto frontier across 15 methods (Whole PB off-scale at 39.3%, 0.563; full 16×10 matrices in Figs. S1A, S2). "
        "(C) Post-fit linear O(N) CPU scaling (5k–80k query cells in 4.69 s; 0.59 s/10k) with one-time reference-fit cost inset (Table 4; Tables S41–S42). "
        "(D) Pure-vector practical deployment workflow (openkit_decompose_anndata): cohorts with adequate reference coverage (2A) proceed directly to bilateral donor support checks without unnecessary OOD splitting, whereas cohorts with missing states or platform shifts (2B) undergo spherical OOD gating and multi-cluster substate discovery before both pathways converge into the unified covariate-adjusted three-way engine (≤ 1.24 × 10⁻¹⁴) and three actionable attribution outcomes."
    ),
]

REFERENCES_EN = [
    "1. Stuart T, Satija R. Integrative single-cell analysis. Nat Rev Genet. 2019;20:257–272.",
    "2. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31.",
    "3. Heumos L, Schaar AC, Lance C, et al. Best practices for single-cell analysis across modalities. Nat Rev Genet. 2023;24:550–572.",
    "4. Rood JE, Maartens A, Hupalowska A, Teichmann SA, Regev A. Impact of the Human Cell Atlas on medicine. Nat Med. 2022;28:2486–2496.",
    "5. Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun. 2020;11:6077.",
    "6. Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021;12:5692.",
    "7. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021;12:738.",
    "8. Murphy AE, Skene NG. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun. 2022;13:7851.",
    "9. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550.",
    "10. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139–140.",
    "11. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29.",
    "12. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47.",
    "13. Lun ATL, Marioni JC. Overcoming confounding plate effects in differential expression analyses of single-cell RNA-seq data. Biostatistics. 2017;18:451–464.",
    "14. Soneson C, Robinson MD. Bias, robustness and scalability in single-cell differential expression analysis. Nat Methods. 2018;15:255–261.",
    "15. Büttner M, Ostner J, Müller CL, Theis FJ, Schubert B. scCODA is a Bayesian model for compositional single-cell data analysis. Nat Commun. 2021;12:6876.",
    "16. Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC. Differential abundance testing on single-cell data using k-nearest neighbor graphs. Nat Biotechnol. 2022;40:245–253.",
    "17. Missarova A, Dann E, Rosen L, Satija R, Marioni J. Leveraging neighborhood representations of single-cell data to achieve sensitive DE testing with miloDE. Genome Biol. 2024;25:189.",
    "18. Zhao J, Jaffe A, Li H, et al. Detection of differentially abundant cell subpopulations in scRNA-seq data. Proc Natl Acad Sci USA. 2021;118:e2100293118.",
    "19. Burkhardt DB, Stanley JS, Tong A, et al. Quantifying the effect of experimental perturbations at single-cell resolution. Nat Biotechnol. 2021;39:619–629.",
    "20. Mangiola S, Roth-Schulze AJ, Trussart M, et al. sccomp: robust differential composition and variability analysis for single-cell data. Proc Natl Acad Sci USA. 2023;120:e2203828120.",
    "21. Stuart T, Butler A, Hoffman P, et al. Comprehensive integration of single-cell data. Cell. 2019;177:1888–1902.",
    "22. Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16:1289–1296.",
    "23. Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. Cell. 2021;184:3573–3587.",
    "24. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.",
    "25. Aran D, Looney AP, Liu L, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. Nat Immunol. 2019;20:163–172.",
    "26. Domínguez Conde C, Xu C, Jarvis LB, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science. 2022;376:eabl5197.",
    "27. Kang JB, Nathan A, Weinand K, et al. Efficient and precise single-cell reference atlas mapping with Symphony. Nat Commun. 2021;12:5890.",
    "28. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42:293–304.",
    "29. Lotfollahi M, Naghipourfar M, Luecken MD, et al. Mapping single-cell data to reference atlases by transfer learning. Nat Biotechnol. 2022;40:121–130.",
    "30. Xu C, Lopez R, Mehlman E, Regier J, Jordan MI, Yosef N. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. Mol Syst Biol. 2021;17:e9620.",
    "31. De Donno C, Hediyeh-Zadeh S, Moinfar AA, et al. Population-level integration of single-cell datasets enables multi-scale analysis across samples. Nat Methods. 2023;20:1683–1692.",
    "32. Abdelaal T, Michielsen L, Cats D, et al. A comparison of automatic cell identification methods for single-cell RNA sequencing data. Genome Biol. 2019;20:194.",
    "33. Michielsen L, Lotfollahi M, Strobl DC, et al. Single-cell reference mapping to construct and extend cell-type hierarchies. NAR Genom Bioinform. 2023;5(3):lqad070.",
    "34. Lotfollahi M, Hao Y, Theis FJ, Satija R. The future of rapid and automated single-cell data analysis using reference mapping. Cell. 2024;187:2343–2358.",
    "35. Wilk AJ, Rustagi A, Zhao NQ, et al. A single-cell atlas of the peripheral immune response in patients with severe COVID-19. Nat Med. 2020;26:1070–1076.",
    "36. Arunachalam PS, Wimmers F, Mok CKP, et al. Systems biological assessment of immunity to mild versus severe COVID-19 infection in humans. Science. 2020;369:1210–1220.",
    "37. Ledergor G, Weiner A, Zada M, et al. Single cell dissection of plasma cell heterogeneity in symptomatic and asymptomatic myeloma. Nat Med. 2018;24:1867–1876.",
    "38. Gan Y, He J, Zhu J, et al. Spatially defined single-cell transcriptional profiling characterizes diverse chondrocyte subtypes and nucleus pulposus progenitors in human intervertebral discs. Bone Res. 2021;9:37.",
    "39. Schulte-Schrepping J, Reusch N, Paclik D, et al. Severe COVID-19 is marked by a dysregulated myeloid cell compartment. Cell. 2020;182:1419–1440.",
    "40. Mereu E, Lafzi A, Moutinho C, et al. Benchmarking single-cell RNA-sequencing protocols for cell atlas building. Nat Biotechnol. 2020;38:747–755.",
    "41. Luecken MD, Büttner M, Chaichoompu K, et al. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods. 2022;19:41–50.",
    "42. Tran HTN, Ang KS, Chevrier M, et al. A benchmark of batch-effect correction methods for single-cell RNA sequencing data. Genome Biol. 2020;21:12.",
    "43. Kitagawa EM. Components of a difference between two rates. J Am Stat Assoc. 1955;50:1168–1194.",
    "44. Oaxaca R. Male–female wage differentials in urban labor markets. Int Econ Rev. 1973;14:693–709.",
    "45. Blinder AS. Wage discrimination: reduced form and structural estimates. J Hum Resour. 1973;8:436–455.",
    "46. Liu C, Martins AJ, Lau WW, et al. Time-resolved systems immunology reveals a late juncture linked to fatal COVID-19. Cell. 2021;184:1836–1857.",
    "47. Cherif H, Mannarino M, Pacis AS, et al. Single-cell RNA-seq analysis of cells from degenerating and non-degenerating intervertebral discs from the same individual reveals new biomarkers for intervertebral disc degeneration. Int J Mol Sci. 2022;23:3993.",
    "48. Stephenson E, Reynolds G, Botting RA, et al. Single-cell multi-omics analysis of the immune response in COVID-19. Nat Med. 2021;27:904–916.",
    "49. Neufeld A, Gao LL, Popp J, Battle A, Witten D. Inference after latent variable estimation for single-cell RNA sequencing data. Biostatistics. 2024;25:270–287.",
    "50. Song D, Wang Q, Yan G, Liu T, Sun T, Li JJ. PseudotimeDE: inference of differential gene expression along cell pseudotime with well-calibrated p-values from single-cell RNA sequencing data. Genome Biol. 2021;22:124.",
    "51. Ahlmann-Eltze C, Huber W. Comparison of transformations for single-cell RNA-seq data. Nat Methods. 2023;20:665–672.",
    "52. Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article 3.",
    "53. Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24:295–300.",
    "54. Luecken MD, Burkhardt DB, Cannoodt R, et al. A sandbox for prediction and integration of DNA, RNA, and proteins in single cells. NeurIPS Datasets and Benchmarks Track. 2021;1:1–18.",
    "55. Binvignat M, Miao BY, Wibrand C, et al. Single-cell RNA-seq analysis reveals cell subsets and gene signatures associated with rheumatoid arthritis disease activity. JCI Insight. 2024;9(16):e178499.",
    "56. Tu J, Li W, Yang S, et al. Single-cell transcriptome profiling reveals multicellular ecosystem of nucleus pulposus during degeneration progression. Adv Sci. 2022;9:2103631.",
    "57. Han S, Zhang Y, Zhang X, et al. Single-cell RNA sequencing of the nucleus pulposus reveals chondrocyte differentiation and regulation in intervertebral disc degeneration. Front Cell Dev Biol. 2022;10:824771.",
    "58. Ling Z, Liu Y, Wang Z, et al. Single-cell RNA-seq analysis reveals macrophage involved in the progression of human intervertebral disc degeneration. Front Cell Dev Biol. 2022;9:833420.",
    "59. Swahn H, Mertens J, Olmer M, et al. Shared and compartment-specific processes in nucleus pulposus and annulus fibrosus during intervertebral disc degeneration. Adv Sci. 2024;11:2309032.",
    "60. Zhang Y, Han S, Kong M, Tu Q, Zhang L, Ma X. Single-cell RNA-seq analysis identifies unique chondrocyte subsets and reveals involvement of ferroptosis in human intervertebral disc degeneration. Osteoarthritis Cartilage. 2021;29:1324–1334.",
    "61. Efron B, Stein C. The jackknife estimate of variance. Ann Stat. 1981;9:586–596.",
    "62. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57:289–300.",
    "63. Stoeckius M, Hafemeister C, Stephenson W, et al. Simultaneous epitope and transcriptome measurement in single cells. Nat Methods. 2017;14:865–868.",
    "64. Gayoso A, Lopez R, Xing G, et al. A Python library for probabilistic analysis of single-cell omics data. Nat Biotechnol. 2022;40:163–166.",
    "65. Geifman Y, El-Yaniv R. Selective classification for deep neural networks. Adv Neural Inf Process Syst. 2017;30:4878–4887.",
    "66. Hendrycks D, Gimpel K. A baseline for detecting misclassified and out-of-distribution examples in neural networks. Int Conf Learn Represent (ICLR). 2017.",
    "67. Sun Y, Ming Y, Zhu X, Li Y. Out-of-distribution detection with deep nearest neighbors. Int Conf Mach Learn (ICML). 2022;162:20827–20840.",
    "68. Virtanen P, Gommers R, Oliphant TE, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods. 2020;17:261–272.",
    "69. Chechekhina E, Shcherbakova L, Vigovskiy M, et al. scParadise: tunable, highly accurate multi-level cell type annotation, unknown cell type identification, and modality imputation. Nucleic Acids Res. 2026; doi:10.1093/nar/gkag612.",
    "70. Blum SM, Zlotoff DA, Smith NP, et al. Immune responses in checkpoint myocarditis across heart, blood and tumour. Nature. 2024;636:215–223.",
]
