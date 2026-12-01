#!/usr/bin/env python3
"""
P2_OpenKit_v26_03a_content_en.py
Complete, publication-ready *Genome Biology* Method English manuscript content
for OpenKit (openkit-sc v2.1.0; Table 1->5, Fig 1->6, Refs 1->70, Tables S1->S58).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_en() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified S_insuff validation + v2.1.0 min_group_prop rescue paragraphs."""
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

    def s57_val(sc, gset, arch, mgp, col):
        row = d57[(d57["Scenario"] == sc) & (d57["GeneSet"] == gset) & (d57["RNA_Architecture"] == arch) & (d57["min_group_prop"] == mgp)].iloc[0]
        return float(row[col])

    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())
    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    p1 = (
        "Because the 12-state E-MTAB-10026 panel contained zero single-arm S_insuff states, we validated OpenKit "
        "Three-Way against three matched two-way baselines—classical Forced Two-Way (2W_Forced), Drop-and-Renormalize "
        "(2W_DropReNorm, discarding S_insuff cells and renormalizing shared proportions), and Shared-Only Two-Term IUT "
        "(2W_Shared2IUT, masking S_insuff without including Y_d^unident inside Berger's IUT)—holding cell labels W, "
        "covariates X, and the Smyth EB-IUT backend identical (Methods; Supplementary Note S6; Fig. S6; Tables "
        "S51–S55). Pure within-state recall was computed strictly on true Within genes (PureWithin_WTop20) alongside "
        "an independent stratified per-state donor-OLS truth (Indep_WTop20), while zero-positive scenarios "
        "(N_Unident = 0) were marked not estimable (N/E). On BMMC CaseOnly_EmergentState (Table S55; Fig. S6A–B), "
        "OpenKit Three-Way halved end-to-end RNA unidentifiable calls at 20% coverage against all three baselines "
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
        "fixed 192-ADT consistency boundary), OpenKit Three-Way uniquely outperformed 2W_Shared2IUT by eliminating "
        "Unident_FC@20% from 23.3% (2W_Forced), 19.2% (2W_DropReNorm), and 14.3% (2W_Shared2IUT) to 0.0% "
        f"(Δ vs 2W_Shared2IUT = {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}, "
        "21/21 wins) while restoring exact total conservation (vs 0.84 error in 2W_Shared2IUT; Indep_WTop20 40.3% vs "
        "30.7% 2W_DropReNorm and 44.9% 2W_Shared2IUT [−4.5 pp NS]). As expected from simplex dilution plus Y_d^unident "
        "entering Berger's IUT, high-variance single-arm compartments trade nominal BH FDR ≤ 0.05 sensitivity for "
        "zero unidentifiable calls (Plasmablast 71.0%/74.5% → 56.7%; RBC 77.0%/72.4% → 11.9%; CD14_Mono 37.2%/81.4% "
        "→ 0.0%; clinical 51-state 53.7%/51.9% → 35.6%; Fig. S6C)."
    )

    p3 = (
        "Critically, our initial frozen-RNA transfer check on pure-ADT CD14_Mono removal (Table S53) exposed a "
        "key practical boundary: under the O(1) absolute support rule (≥ 10 cells and ≥ 2 donors/arm; "
        "min_group_prop = 0.0), N_Sinsuff_Triggered remained 0 across all five RNA architectures (OpenKit "
        "Unident_FC@20% = 18.5%, 9 FDR ≤ 0.05 false calls). Diagnostic cross-tabulation revealed two distinct "
        "mechanisms (Table S57): first, 93.3% (1,138/1,220) of healthy cells still classified as CD14_Mono by RNA "
        "were genuine multimodal CD14 monocytes falling below the strict surface-antibody threshold (q_ctrl = 3.00%); "
        "second, even after removing all multimodal CD14 monocytes from Healthy so only genuine RNA misclassification "
        "remained (82/40,378 cells, 0.203%), those 82 cells still exceeded the O(1) 10-cell floor across all six RNA "
        f"architectures (OpenKit Unident_FC@20% = {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'Unident_FC_Cov20')*100:.1f}%, "
        f"FAR@10% = {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'FAR10')*100:.1f}%, "
        "3 FDR ≤ 0.05 false calls; scAdam 1-Bin: 28 false calls). Forwarding OpenKit's proportion-adaptive support "
        "parameter min_group_prop = 0.005 (0.5% mean arm proportion in openkit-sc v2.1.0; backward-compatible default "
        "0.0) resolved this large-cohort paradox cleanly across all 6/6 RNA architectures: CD14_Mono triggered "
        "S_insuff in every model, driving Unident_FC@20% to 0.0% in 6/6 (OpenKit 30.2% → 0.0%), eliminating "
        "N_Unident_FDR05 to 0 in 6/6 (cutting scAdam 1-Bin from 28 → 0), slashing OpenKit FAR@10% from 82.7% to "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% "
        f"(AURC {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'AURC'):.4f} → "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'AURC'):.4f}), and "
        f"lifting PureWithin_WTop20 from {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'PureWithin_WTop20')*100:.1f}% "
        f"to {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'PureWithin_WTop20')*100:.1f}% "
        "(conservation 9.58 × 10⁻¹⁶). Moreover, as a post-hoc sensitivity on untouched natural 96-donor E-MTAB-10026 "
        "(Table S57), healthy donors naturally harbored only 0.14% Plasmablasts (59 vs 3,376 COVID cells, 14.9× "
        "expansion) and 0.18% OOD_4; isolating those sparse compartments at min_group_prop = 0.005 improved all 6/6 "
        "architectures across both 192-ADT truths—cutting OpenKit FAR@10% from 40.0% to "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% (CanonicalGate; "
        f"FDR ≤ 0.05 FAR 48.4% → {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%; "
        f"MarkerExcluded FAR@10% 46.5% → {s57_val('Natural_96d_CanGate','MarkerExcluded','OpenKit_Open',0.005,'FAR10')*100:.1f}%) "
        f"and from 43.0% to {s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}% "
        f"(CrossSite; FDR FAR 51.5% → {s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%), "
        f"while closed mode reached {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% / "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% by removing 51 "
        "non-immunoglobulin secretory, mitochondrial, and proteasome false positives (raising PureWithin_WTop20 by "
        "+7.2 to +8.3 pp). Cross-cohort specificity checks (Table S57) confirmed BMMC remained invariant at "
        "min_group_prop = 0.005 (0.31% Omit16, 7.04% emergent), whereas small 13-donor Wilk (n_ctrl = 6) over-excluded "
        "shared Plasmablasts at 0.005 (FAR@10% 3.3% → 18.7%; invariant at 0.002)—supporting min_group_prop = 0.0 "
        "for small cohorts (n_arm < 20) and 0.005 for large cohorts (n_arm ≥ 20)."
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

# Strictly <= 100 words unstructured Abstract per Genome Biology Method Guidelines!
ABSTRACT_EN = (
    "Separating cell-composition shifts from within-state transcriptional regulation breaks down when diseased "
    "tissues harbor unmodeled states, platform shifts, or single-arm compartments. OpenKit (openkit-sc) is a "
    "defensive open-set three-way accounting framework uniting full-library CP10K normalization, spherical "
    "out-of-distribution (OOD) gating, donor-harmonized OOD subclustering, single-arm isolation (S_insuff) with "
    "proportion-adaptive support (min_group_prop), and an exact covariate-adjusted identity (≤1.24×10⁻¹⁴). "
    "Across 1,279,832 cells (340 donors, nine human systems), OpenKit leads reference-anchored nine-regime error "
    "(12.48%), cuts marrow omission error from 24.6% to 0.31%, eliminates large-cohort RNA CD14-monocyte leakage "
    "at min_group_prop = 0.005 (30.2%→0.0%), and defines high-coverage operating boundaries in 33s CPU."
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
            ["E-MTAB CanGate‡ (pure Ab)", "OpenKit (1-bin mode)", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Harmony 3-Way", "+5.33 [−8.30, +18.96]", "+5.67 [−7.68, +19.02]", "+0.0306 [−0.0314, +0.0926]", "0/21"],
            ["E-MTAB CanGate‡ (pure Ab)", "Whole-cohort PB", "+11.33 [−7.06, +29.72]", "+8.34 [−4.00, +20.68]", "+0.0526 [−0.0162, +0.1214]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scANVI OpenOOD§", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam OpenOOD§", "+2.00 [−7.15, +11.15]", "+1.50 [−2.88, +5.88]", "+0.0016 [−0.0062, +0.0094]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "scAdam 1-Bin§", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "OpenKit (1-bin mode)", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡ (192-ADT)", "Whole-cohort PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "Unbounded normal-approximation jackknife 95% CIs (point ± 1.96 × SE_jack) are reported; on small n = 12–13 cohorts (Wilk, GSE155673), non-smooth top-k rank fluctuations can produce wide intervals past ±100 pp. *Pre-locked retrospective external cohorts evaluated via stratified delete-group jackknife (22×3d MARS-seq 66d, 23×2d Liu 46d, 18×2d RA 36d). †In all three retrospective external cohorts, OpenKit, Harmony, and CellTypist (majority_voting=True) were re-run from scratch inside every block (Tables S37–S39). ‡Blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; evaluated at default min_group_prop = 0.0 in Tables S46–S47; post-hoc min_group_prop = 0.005 sensitivity in Table S57): 'OpenKit (1-bin mode)' denotes built-in n_ood_clusters = 1 ablation inside the same openkit-sc package. §Fixed-upstream comparators (GPU scANVI, scPoli, scAdam across all cohorts, plus cell-wise Scanpy in LOO-13) sliced full-cohort cell predictions with Theorem 2 recomputed per block, whereas OpenKit modes, Harmony, and CellTypist (where shown) re-ran query transfer and clustering per block."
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
        "footnote": "All 16 methods share identical full-library CP10K inputs, identical donor matrices, and (for all 14 state-anchored methods) the exact Theorem 2 three-way EB-IUT backend. 'Whole-cohort PB' denotes unstratified whole-cohort pseudobulk DE as a bulk-level reference bound; 'RefPCA-Uncal' denotes the uncalibrated reference-PCA ablation baseline (Methods). Means average across all nine high-signal regimes: (1) BMMC_Omit16, (2) BMMC_Comp10, (3) BMMC_Emerg4, (4) GSE155673_12d, (5) Wilk_SeqWell_13d, (6) MARSseq_66d, (7) Liu_5P_46d, (8) RA_Natural_36d, and (9) RA_Omit_36d (complete 16×10 matrices in Supplementary Tables S32–S34 and Figs. S1A, S2); sparse-signal GSE164378 (N_TruePos = 85/3,000) is reported separately in Fig. 6A and Table S24."
    },
    "Table_4": {
        "title": "Table 4. CPU runtime breakdown (one-time reference fitting vs post-fit query scaling), Theorem 2 conservation, and practical deployment guide.",
        "headers": ["Benchmark / Operational Stage", "Scale / Design", "Wall Time / Conservation Error", "Operational Recommendation & Boundary"],
        "rows": [
            ["One-Time Reference Model Fit", "10,000 Liu / 15,916 Hao PBMC", "9.36 s / 14.95 s (once per ref)", "Reusable across unlimited query cohorts (Table S42)"],
            ["Post-Fit Query Scaling (5k → 80k)", "3k genes, 46d (~COVID+Age+Sex)", "0.352 s → 4.693 s (β err ≤ 1.55×10⁻¹⁵)", "Linear O(N) CPU scaling (0.59 s / 10k cells; Table S41)"],
            ["Blinded 96-Donor End-to-End", "214,362 PBMCs (~COVID+Site+Sex+Age)", "32.6 s single-thread CPU (7.5 s fit)", "4.4× faster than GPU scANVI; 52.6× faster than scPoli"],
            ["Paired Longitudinal Conservation", "49.1k cells, 8×2 (~Day2+Donor)", "β err = 1.85×10⁻¹⁵; 0 FDR≤0.10 calls", "Sparse signal (85 TP): use FDR abstention, not forced top-10%"],
            ["Spine IVDD Covariate Conservation", "GSE230809 (~Deg+Age) / GSE153066 (+Sex)", "β err = 6.99×10⁻¹⁵ / 1.24×10⁻¹⁴", "Audit covariate positivity; abstain on FDR when n ≤ 16"],
            ["Omitted Lineages / Cross-Platform", "BMMC, Seq-Well, MARS-seq, RA", "enable_ood=True (default); Dist OOD ≤1.65%", "Primary defensive niche; cuts omission FAR 20× vs SingleR"],
            ["Large Cohort Asymmetric Support", "n_arm ≥ 20 donors (E-MTAB-10026)", "min_group_prop=0.005 (β err ≤ 1.33×10⁻¹⁵)", "Eliminates RNA CD14 bleed-through (30.2%→0.0%; Table S57)"],
            ["High-Coverage Ref (>92%) / No Atlas", "BMMC Comp10, E-MTAB / De Novo Leiden", "enable_ood=False (35.0%→24.7% w/ mgp) / 0.50% BMMC", "Toggle enable_ood=False on >92% ref; plug Leiden into Theorem 2 (Table S58)"],
        ],
        "footnote": "All CPU timings were measured single-node without GPU acceleration (Tables S41–S42, S45–S46). Core attribution numbers used frozen openkit-sc v2.0.0 (SHA256 = d385d5b1...; Zenodo 10.5281/zenodo.24688734); openkit-sc v2.1.0 (SHA256 = f0602058...) adds bitwise backward-compatible enable_ood, min_group_prop, and donor_weights forwarding (Tables S57–S58)."
    },
    "Table_5": {
        "title": "Table 5. Frozen openkit-sc implementation specification (v2.0.0 core and backward-compatible v2.1.0 extensions) and evaluation rules.",
        "headers": ["Module / Protocol Layer", "Code Location", "Exact Parameter / Implementation Specification", "Verification / Boundary Note"],
        "rows": [
            ["Five-Head Ensemble (G1–G5)", "transfer.py:87–245", "G1 uncentered row-L2 cosine; G2 col-wise z-scored ([−8,8]) row-L2 cosine; G3 col-z spherical PCA L2 LogReg (C=2.0, ≤40 PCs); G4 col-z spherical PCA MLP (64,32, α=0.01, ≤80 ep); G5 ref-standardized PCA LogReg (C=0.5); G3–G5 trained on ≤15k balanced ref cells", "NLL temperature T_g via min(n_ref_d, 4) donor folds; w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["Spherical OOD Gate", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2); pooled OOD q_ref = quantile(oof_d_cos, 0.98); z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "Anchors A={max p_ens ≥ 0.70}; if |A|≥200 & recenter: τ_query = max(q_ref, m_anc + z_ref·MAD_anc); union OOD: d_cos>τ_query or max p_ens<0.55"],
            ["OOD Subclustering & Operating Modes", "pipeline.py:28–245", "enable_ood=True (default): triggers at N_ood ≥ 100 (≤800 dispersed genes, ≤15 PCs, donor Harmony 8 iter, nc = min(4, max(1, N_ood//200)) via MiniBatchKMeans); enable_ood=False routes closed-world (K_open = K_ref)", "Zero cells deleted; toggle enable_ood=False on >92%-covered same-platform references (Fig. 6D)"],
            ["Bilateral Support & Donor Weights", "inference.py:320–515", "S_shared iff both arms have total cell weight ≥ 10.0, group proportion ≥ min_group_prop (default 0.0; 0.005 for n_arm ≥ 20), AND ≥ min(2, n_arm) donors ≥ 2.0 cells; optional positive donor_weights (WLS via shared W^{1/2})", "Exact conservation Y_d^tot ≡ Y_d^shift + Y_d^within + Y_d^unident and β̂_tot ≡ β̂_shift + β̂_within + β̂_unident (≤ 1.24×10⁻¹⁴ OLS; ≤ 3.84×10⁻¹⁵ WLS; Table S58)"],
            ["Statistical Dominance IUT", "inference.py:515–555", "1× strict magnitude dominance |β_within| > max(|β_shift|, |β_unident|) on paired contrasts Y_wi ± Y_sh (and Y_wi ± Y_unid)", "Smyth EB moderated-t on active genes (mean e_d > 0.05); p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) passed directly to BH-FDR"],
            ["Benchmark Truth Labeler", "inference.py:755–770", "Evaluation margin (mag_thresh = 0.15): Comp/Within if ≥ 0.15 & > 1.5× others; Unident if ≥ 0.15 & > 1.25× others; Null if all < 0.075", "Audits upstream routing fidelity; corroborated by independent stratified-OLS Indep_WTop20 (Fig. S6) and De Novo Leiden + voom EB (Table S58)"],
            ["Tie-Safe Risk–Coverage & Zero-Call", "inference.py:830–903", "Stable mergesort descending confidence; tied blocks replaced by exact block mean; 40-grid trapezoid AURC (5%–100% cov)", "When N_Called = 0 at nominal BH FDR ≤ 0.05/0.10, empirical FAR is reported as N/A (never plotted at 0%)"],
            ["Versioning & Reproducibility Scope", "Table S45; GitHub/Zenodo", "Single-thread BLAS (1/1/1/1): bitwise repeatability (max |diff|=0.0) on bundled BMMC Fold A; v2.0.0 core SHA256 = d385d5b1... (Zenodo 24688734); v2.1.0 SHA256 = f0602058... (bitwise identical at defaults)", "All 8/8 unit tests + portable isolated /tmp verification suite pass (Tables S1–S58)"],
        ],
        "footnote": "Core v2.0.0 frozen SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29 (permanently archived at https://doi.org/10.5281/zenodo.24688734); backward-compatible v2.1.0 SHA256 = f060205885a884458e2e5fa6f16e140d729037f7736130b514e41a6a4613236b archived at https://github.com/babarose2023/openkit-sc."
    },
}

SECTIONS_EN = [
    (
        "Background",
        [
            (
                None,
                "Multi-donor single-cell RNA sequencing (scRNA-seq) enables case–control transcriptional profiling across "
                "human cohorts [1–4], yet almost every cohort study confronts a foundational attribution ambiguity: when a "
                "gene shifts in whole-tissue abundance between cases and controls, does that signal reflect intrinsic "
                "within-cell-state transcriptional regulation, a compositional artifact driven by shifting cell-type "
                "proportions, or an unidentifiable contribution from states lacking donor support in one experimental "
                "arm? [5–8]. Donor-level pseudobulk differential expression (DE) methods (DESeq2, edgeR, limma-voom, "
                "muscat) suppress cell-level pseudoreplication [5, 9–13], but an unstratified whole-cohort pseudobulk "
                "(Whole-cohort PB) contrast conflates composition and regulation [6, 14]. Conversely, compositional "
                "differential abundance tools (scCODA, Milo, DAseq, MELD, sccomp) test proportion shifts [15–19] and "
                "neighborhood DE methods (miloDE) test local k-nearest-neighbor (kNN) expression [20], yet none yields "
                "an algebraically conserved donor-level accounting identity partitioning each gene's total tissue contrast "
                "across named biological states under clinical covariates."
            ),
            (
                None,
                "In routine reference-anchored workflows, investigators transfer labels from a healthy atlas—via Seurat, "
                "Harmony, Scanpy ingest, SingleR, CellTypist, Symphony, Azimuth, scArches, scANVI, scPoli, or open-set "
                "unknown-cell neural classifiers such as scAdam (scParadise) [21–32]—before stratified pseudobulk DE. "
                "Clinical tissues routinely break the closed-world assumption [33–35]: diseased cohorts harbor "
                "infiltrating granulocytes, platelets, erythrocytes, malignant clones, or pathology-emergent niches absent "
                "from healthy atlases [36–40]. Forced closed-world mapping absorbs such cells into the nearest modeled "
                "state, injecting lineage-marker contamination that masquerades as within-state DE, whereas unknown-cell "
                "classifiers like scAdam [32] stop at cell annotation without resolving donor-level attribution under "
                "asymmetric support. Three structural barriers have hindered open-set attribution: (i) classical two-way "
                "Kitagawa–Oaxaca–Blinder decompositions [41–43] leak unidentifiable single-arm contrasts into within-state "
                "or shift terms; (ii) pooling rejected cells into one monolithic 'Unknown' bin recreates compositional "
                "confounding inside that bin; and (iii) cross-platform shifts (10x 3' to Seq-Well, MARS-seq, 10x 5', or "
                "multi-batch clinical blood) distort Euclidean distances in reference PCA space and saturate "
                "distance-based out-of-distribution (OOD) gates [44–46]. Simultaneously, age, sex, batch, or paired "
                "repeated-measures confounding breaks conservation under post hoc adjustment [39, 47–49], while "
                "evaluating attribution solely on RNA-derived labels risks circularity [50, 51]."
            ),
            (
                None,
                "We present OpenKit (package openkit-sc), a defensive open-set three-way linear counts-per-10,000 "
                "(CP10K) accounting framework engineered specifically for incomplete, cross-platform, and asymmetrically "
                "supported multi-donor clinical cohorts—preventing catastrophic false attribution and unidentifiable "
                "leakage while complementing stratified count-based pseudobulk DE pipelines rather than replacing "
                "closed-world mappers on complete same-platform atlases. OpenKit unites full-library CP10K "
                "normalization, explicit isolation of single-arm states (S_insuff) with proportion-adaptive support "
                "(min_group_prop), a five-head calibrated transfer ensemble with dataset-standardized spherical cosine OOD "
                "gating [52, 53], group-blind donor-harmonized OOD subclustering (zero cells deleted), and an exact "
                "covariate-adjusted three-way conservation identity (Theorems 1–2) paired with Smyth empirical Bayes (EB) "
                "moderated-t [54] and Berger two-sided 1× intersection-union dominance testing (IUT) [55]. Because exact "
                "conservation is an internal estimator property rather than proof of biological accuracy, we benchmark "
                "OpenKit against 15 harmonized CPU and GPU methods—plus scAdam [32], de novo Harmony + Leiden stratified "
                "pseudobulk DE, donor-weighted least squares (WLS), and matched abstaining two-way baselines—across "
                "1,279,832 quality-controlled (QC) cells from 340 unique human donors spanning 17 public datasets and "
                "four orthogonal CITE-seq [56] surface-protein cohorts "
                "(nine human benchmark systems / ten assay cohorts, deduplicating volunteers P1–P8 shared across "
                "GSE164378 3' and 5'; Table 1; Additional file 1: Supplementary Notes S1–S7, Figs. S1–S6; Additional "
                "file 2: Supplementary Tables S1–S58)."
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
                "(Fig. 1A; complete frozen specifications in Methods). Stage 1 applies full-library CP10K "
                "normalization from total transcriptome UMI counts prior to selecting 1,200 shared highly variable genes "
                "(HVGs). Stage 2 scores query cells with a five-head donor-cross-validated calibrated ensemble (G1–G5) "
                "combining uncentered cosine, dataset-standardized cosine, spherical PCA logistic/MLP heads, and an "
                "agreement-weighted reference-PCA head. Spherical cosine distance d_cos is evaluated against a pooled "
                "out-of-donor 98th-percentile threshold q_ref, optionally recentered on high-confidence query anchors "
                "(τ_query), with all-query union OOD flagging d_cos > τ_query or max p_ens < 0.55. Stage 3 runs "
                "group-blind donor-Harmony subclustering on OOD cells (N_ood ≥ 100, k_ood ≤ 4; zero cells deleted; "
                "toggleable via enable_ood=False for high-coverage references) and partitions all K_open states into "
                "bilaterally supported S_shared (both arms meeting cell-weight, donor-count, and optional min_group_prop "
                "thresholds) versus insufficiently supported S_insuff. Stage 4 applies Theorems 1–2 via a shared linear "
                "projection to guarantee exact donor- and coefficient-level conservation, β̂_total(g) ≡ β̂_shift(g) + "
                "β̂_within(g) + β̂_unident(g; S_insuff) (error ≤ 1.24 × 10⁻¹⁴; Fig. S1B), paired with Smyth EB "
                "moderated-t [54] and Berger 1× IUT dominance testing [55]."
            ),
            (
                None,
                "Figure 1B illustrates why isolating S_insuff is structurally essential when a pathology-emergent state "
                "S3* appears solely in cases: because no control mean exists for S3*, classical two-way decompositions "
                "leak an S3*-exclusive marker (+2.0) into anchor-dependent shift and within-state terms, whereas OpenKit "
                "isolates it inside β̂_unident (S_insuff) and abstains cleanly (for genes shared across S_shared, simplex "
                "closure induces proportion dilution in β̂_shift, quantified below). On human bone marrow mononuclear cell "
                "(BMMC) CITE-seq (GSE194122; 90,261 cells, 9 donors, orthogonal 134-ADT ground truth) [58], replacing "
                "two-way with matched three-way decomposition on CaseOnly_EmergentState lowered unidentifiable false "
                "calls at 20% coverage across 5 of 7 transfer architectures—halving OpenKit from 14.3% to 7.0% (13.6% → "
                "6.8% in the unified single-thread audit; Tables S1, S55)—while closed-set SingleR (15.8%) and Hard "
                "LogReg (16.4%) remained unchanged because control-arm misclassification prevented S_insuff triggering "
                "(Fig. 1C)."
            ),
            (
                None,
                "To dissect each component without cross-model confounding, we ran a locked single-thread 2×2 factorial "
                "ablation (enable_anchor_recenter ∈ {False, True} × OOD routing ∈ {1-Bin, MultiCluster}, plus closed "
                "mode Closed_NoOOD) inside one fitted OpenKitTransferModel across all 30 BMMC combinations (Fig. 1D; "
                "Table S43) and five seeds on cross-platform Wilk Seq-Well and GSE155673 (Fig. 1E; Table S44). On BMMC "
                "16-omission (Fig. 1D), Closed_NoOOD suffered 15.1% mean FAR@10% (30.1% Fold A / 0.2% Fold B) and "
                "pooling rejected cells into 1-Bin Unknown worsened error to 24.6% (44.2% / 5.0%, AURC = 0.5028) by "
                "conflating omitted Myeloid and B lineages; donor-harmonized multi-cluster OOD slashed error to 0.31% "
                "(0.5% / 0.2%, AURC = 0.3164; 0.9% two-fold mean under multithreaded BLAS in Table S4). Five-seed Wilk "
                "Seq-Well trajectories (Fig. 1E; Table S44) clarify both the strength and boundary of anchor recentering: "
                "toggling Anchor Off → On cut distance-gate triggering 13.0-fold across 5/5 seeds (23.1% → 1.8%), halved "
                "union OOD (27.3% → 12.2%), and improved 1-Bin FAR@10% (7.5% → 4.9%); in the multi-cluster branch, "
                "however, Anchor On modestly increased Seq-Well FAR@10% from 1.3% to 2.9% (just above Closed_NoOOD 2.5%), "
                "while slightly improving or tying GSE155673 (14.1% → 12.9% Natural; 12.9% vs 12.8% Multi-Omit)."
            ),
            (
                None,
                "Across 20 balanced 4-vs-4 BMMC global-null permutations (60,000 tests; Fig. S1C; Table S3), marginal "
                "p_within < 0.05 matched nominal 5% (4.91% ± 0.70% SEM), Berger 1× IUT remained conservative (0.65% ± "
                "0.22%), and nominal BH FDR ≤ 0.05 yielded 0.00% false discoveries (vs 1.52% Heuristic Score > 2.0 "
                "exceedances in RefPCA-Uncal). To probe calibration under active composition and single-arm shifts, we "
                "ran a 20-replicate known-injection semi-synthetic stress test on real 96-donor E-MTAB-10026 proportions "
                "and covariates (~COVID + Site + Sex + Age_z; 80% non-injected δ_within ≡ 0 genes, 20% 1.45× injected "
                "genes; Methods; Table S56). Under case-only Plasmablast, OpenKit held empirical non-injected false "
                "discovery proportion (FDP) at 0.37% among nominal BH FDR ≤ 0.05 calls (83.7% injected detection) versus "
                "6.46% for Whole-cohort PB; under major case-only CD14_Mono, both OpenKit and abstaining 2W_Shared2IUT "
                "called 0.0 non-injected genes across all 20 replicates (0.00% FDP vs 34.12% for Whole-cohort PB), trading "
                "injected detection (32.1% vs 47.7%) for strict zero-leakage control. Throughout all real-cohort "
                "benchmarks below, nominal BH thresholds are distinguished from empirical FAR against reference labels."
            ),
            (
                "Defensive omission protection versus complete-reference trade-off in human bone marrow",
                "On BMMC GSE194122, ground-truth states were derived strictly from 134 surface antibodies (CLR), while "
                "all 16 methods received only RNA across unseen cross-site donors (Fold A: Donors 6–9; Fold B: Donors "
                "2–5) [58]. Under simultaneous Myeloid and B omission on Fold A (n = 4,515 cells; Fig. 2A–B), OpenKit "
                "routed 78.5% of omitted B* cells to OOD_3 and 66.7% of omitted Myeloid* cells to OOD_1/OOD_4 (with "
                "28.0% spillover into adjacent HSPC), while maintaining 85.0%–92.7% diagonal fidelity on modeled "
                "Erythroid, HSPC, and NK cells. Sparse CD4 mRNA capture routed 42.2%–43.2% of transcriptionally "
                "ambiguous naive CD4/CD8 T cells into OOD_2—a benign split that preserved within-state attribution."
            ),
            (
                None,
                "Placing omitted-reference (Fig. 2C; 16 combos) directly above complete-reference (Fig. 2E; 10 combos) on "
                "the same FAR@10% scale sharpens OpenKit's defensive value proposition (Tables S4–S5). Under cross-site "
                "omission on Fold A (Fig. 2C–D), OpenKit achieved 1.5% FAR@10% (0.9% two-fold mean, AURC = 0.3636)—"
                "nearly 20-fold lower than SingleR (29.6% Fold A, 15.0% mean) and far below CellTypist (27.8%), GPU "
                "scANVI Closed (28.3%), Simple 1-Bin (43.2%), Whole-cohort PB (68.3%), Harmony (8.7%), GPU scPoli "
                "OpenOOD (7.2%), and GPU scANVI OpenOOD (5.7%), trailing only reference-free kNN Nbhd DE (0.4% mean). "
                "Conversely, when zero lineages are omitted on a complete same-platform reference (Fig. 2E), SingleR "
                "(4.4% mean) and GPU scANVI OpenOOD (5.4%) achieve lower descriptive FAR@10% than OpenKit (7.5%, matching "
                "Harmony and scPoli)—highlighting why SingleR's 3.1 pp complete-reference edge collapses 20-fold as soon "
                "as an atlas omits clinical lineages."
            ),
            (
                "Spherical OOD gating curbs cross-platform distance saturation across five assay transitions",
                "Transferring the 10x 3' PBMC reference (Hao et al., 8 states) [23] onto the Wilk et al. Seq-Well "
                "microwell COVID-19 cohort (GSE150728; 44,721 cells, 13 donors) [36] cleanly separates distance-gate "
                "saturation from confidence-based OOD detection (Fig. 3A). Whereas the uncalibrated reference-PCA "
                "ablation (RefPCA-Uncal) flooded 73.5% of cells via its Euclidean distance gate (76.1% union OOD), "
                "OpenKit's anchor-recentered spherical cosine gate reduced distance-gate triggering 44-fold to 1.65% "
                "(12.1% union OOD; 13-fold from same-model anchor recentering in Fig. 1E). Across all five tested assay "
                "transitions (Fig. 3B; Table S6), distance-gate triggering dropped sharply—Seq-Well (73.5% → 1.65%), "
                "multi-batch RA blood (52.0% → 1.49%), 10x 5' Liu COVID (39.3% → 0.21%), plate MARS-seq (20.5% → 0.00%), "
                "and 5' vaccination (3.3% → 0.61%). Union OOD fell accordingly in Seq-Well, RA, and Liu 5', while in "
                "sparse plate MARS-seq myeloma confidence gating routed malignant plasma cells into OOD subclusters "
                "(71.6% union OOD) and improved AURC (0.0581 → 0.0395). On Wilk Seq-Well, all four unmodeled lineages—"
                "RBC* (62.4%), Platelets* (38.3%), Granulocytes* (35.7%), and γδ T* (21.2%)—ranked top-4 in OpenKit "
                "OOD enrichment (Fig. 3C; Table S7)."
            ),
            (
                None,
                "Paired leave-one-donor-out jackknives at 10% and 20% coverage (Fig. 3D; full bounds in Table 2; Tables "
                "S8–S13) confirm directional cross-platform gains. On Wilk Seq-Well (n = 13), OpenKit achieved 2.3% "
                "FAR@10% (AURC = 0.371), outperforming Harmony (9.3%, 12/13 wins), CellTypist (6.0%, 13/13), GPU scPoli "
                "OpenOOD (5.3%, 11/13), Scanpy (11.0%, 12/13), and Whole-cohort PB (52.0%, 13/13), and ranked #3/13 "
                "(3.0%) under fine 20-state annotations (Fig. S4B). On same-platform 10x 3' GSE155673 (n = 12) [37], "
                "OpenKit (15.0% FAR@10%, AURC = 0.376) outperformed Harmony (30.3%), CellTypist (28.7%), GPU scPoli "
                "OpenOOD (31.3%), and Whole-cohort PB (49.3%), while GPU scANVI OpenOOD (8.3%) and simpler 1-bin "
                "baselines led point estimates on this same-platform cohort."
            ),
            (
                "Pre-locked retrospective validation across three clinical cohorts (148 donors)",
                "Across three untouched retrospective clinical cohorts (288,587 cells, 148 donors; Fig. 4A, C–D; Table "
                "2; Tables S14–S23, S37–S39), OpenKit maintained strong multi-platform protection. On plate MARS-seq "
                "multiple myeloma (66 donors, mapped from 10x 3' BMMC) [38], OpenKit achieved 0.00% empirical FAR across "
                "613 nominal BH FDR ≤ 0.05 calls (834 calls under B-lineage omission; Fig. S4A), with AURC = 0.0395 "
                "outperforming GPU scPoli (0.0873), CellTypist (0.0662, 0 calls), and GPU scANVI OpenOOD (0.0549, 1 "
                "call), while simpler closed baselines recorded marginally lower AURC (0.0327–0.0394) on this heavily "
                "within-state contrast."
            ),
            (
                None,
                "On 10x 5' Liu COVID-19 blood (46 donors, ~COVID + age + sex) [47], OpenKit more than halved nominal BH "
                "FDR ≤ 0.05 empirical FAR relative to Whole-cohort PB (24.8% → 11.5%; Fig. 4C–D), preventing 68.9% "
                "(226/328) of PB false calls—including excluding 8/8 pure composition-shift genes (NRGN, TPM4, LST1, "
                "CUX1, LYN, UNC119, MPP1, FAM110A)—while confirming 785 within-state DE genes (64.2% recall vs 81.4% PB; "
                "unmodeled granulocytes [36.2%] and platelets [36.0%] ranked top-2 in OOD enrichment; GPU scANVI OpenOOD "
                "slightly Pareto-dominated at 11.0% FAR / 64.3% recall). On multi-batch RA autoimmune blood (36 donors, "
                "~RA + sex + stage + batch) [57], OpenKit ranked #1 of all 16 methods in AURC under both natural "
                "(0.5639) and Mono+B omission (0.5635) regimes. Re-running OpenKit, Harmony, and CellTypist from scratch "
                "inside every delete-group block (Fig. 4A; Fig. S3A; Table 2) showed majority block wins against Harmony "
                "and CellTypist (15–19/18–23 blocks) alongside single-cohort 95% CIs spanning zero."
            ),
            (
                "Orthogonal surface-protein audits and blinded 96-donor 192-ADT operating boundary",
                "Beyond BMMC 134-ADT, we evaluated two additional zero-RNA surface-protein benchmarks (Fig. 4A–B, "
                "Fig. S5; Table 2; Tables S26–S27, S46–S50). On GSE155673 Pure 39-ADT MarkerExcluded genes under "
                "multi-lineage omission (Omit Mono+B+Plasmablast; Fig. 4B), OpenKit ranked #2/11 (16.6% FAR@10%), "
                "outperforming Harmony (23.9%), CellTypist (24.7%), GPU scPoli OpenOOD (21.8%), and Whole-cohort PB "
                "(28.2%), trailing only same-platform GPU scANVI OpenOOD (13.0%). Conversely, under coarse 8-gate "
                "natural truth lacking CD41/CD235a antibodies, every open-set or kNN method showed elevated apparent FAR "
                "(22.2%–44.7%) relative to closed 8-state mappers (9.5%–13.0%) due to state-granularity mismatch."
            ),
            (
                None,
                "Second, we executed a timestamp-locked blinded external validation on Stephenson et al. E-MTAB-10026 "
                "(Cambridge + Newcastle, 96 ADT+ baseline donors, 214,362 PBMCs, ~COVID + Site + Sex + Age_z; 92.7% of "
                "cells covered by Hao 8-state and 0 S_insuff states at 12-state resolution; candidate GSE228597 [59] was "
                "excluded prior to modeling for 100% case–batch collinearity; Supplementary Note S5) [49]. Because our "
                "locked protocol named CrossSite (192-ADT classifier trained on author clusters) in §3 and CanonicalGate "
                "(pure antibody rule, zero author labels; 68.55% cell concordance) in §5, both truths are reported "
                "side-by-side (Fig. S5; Table 2; Tables S46–S50). OpenKit finished end-to-end in 32.6 s on single-thread "
                "CPU versus RTX 5090 GPU scAdam (52.3 s [32]), scANVI (142.4 s), and scPoli (1,715.4 s; Fig. S5D). Pure "
                "192-ADT OOD enrichment placed unmodeled Platelet_CD41* (42.4%), MAIT_Va72* (23.8%), and HSPC_CD34* "
                "(23.2%) top-3 (RBC_CD235ab* 13.4%; modeled lineages 1.1%–5.7% except CD8_T 13.7%; Fig. S5A). In the "
                "biological decision audit (Tables S49–S50), all three-way methods made 0/92 false calls on "
                "pure-composition genes (vs 26/92 for Whole-cohort PB), all open-set methods abstained cleanly on the "
                "1.92×-expanded platelet marker TPM4 (falsely called Within by Harmony and PB), and OpenKit recovered "
                "protein-verified within-monocyte interferon genes (IFI44L, EPSTI1; missed by scPoli)."
            ),
            (
                None,
                "Crucially, at default min_group_prop = 0.0 on this >92%-covered natural cohort, OpenKit's open-set "
                "multi-cluster mode ranked #9/10 at forced top-10% coverage under both CanonicalGate (40.0% FAR@10%, "
                "48.4% FDR ≤ 0.05 FAR) and CrossSite (43.0% / 51.5%, lowest FDR FAR under CrossSite), establishing "
                "neither superiority nor ±2.0 pp equivalence against strong baselines including scAdam 1-Bin (32.7% / "
                "37.7%; CanonicalGate ΔAURC = +0.0423 [+0.0045, +0.0801] under fixed-upstream GPU resampling), Harmony "
                "(34.7% / 39.3%), and scANVI OpenOOD (38.7% / 42.0%; Fig. S5B–C; Tables S46–S47). Importantly, switching "
                "to OpenKit's built-in closed (enable_ood=False: 35.0% / 39.3%, FDR FAR 46.5%) or 1-bin "
                "(n_ood_clusters=1: 34.3% / 38.7%) operating modes inside the same openkit-sc package immediately "
                "recovered 5.0–5.7 pp on CPU, directly demonstrating the >92%-coverage operating boundary formalized in "
                "the deployment workflow below (where multi-cluster OOD over-splits well-covered modeled states)."
            ),
            *_v25_sinsuff_paragraphs_en(),
            (
                "Donor-weighting sensitivity and de novo Harmony + Leiden stratified pseudobulk comparison",
                "To address statistical weighting and de novo clustering workflows directly, we conducted two targeted "
                "empirical audits across E-MTAB-10026 (96 donors; 3.9× cell-count spread 634–2,500), Wilk Seq-Well "
                "(13 donors; uncapped cell-count spread), and all 30 BMMC combinations (Table S58). First, replacing "
                "default equal-donor OLS with shared WLS projections weighted by √N_d or N_d (via optional donor_weights "
                "in openkit-sc v2.1.0) preserved exact Theorem 2 conservation across all cohorts (max error ≤ 3.84 × "
                "10⁻¹⁵) and produced near-identical within-state estimates (Pearson r = 0.995–1.000 on E-MTAB-10026 and "
                "BMMC, 0.979–0.995 on Wilk; Spearman ρ = 0.986–1.000), while default equal-donor OLS matched or "
                "outperformed cell-count WLS on every cohort (E-MTAB CanGate 40.0% vs 44.3% WLS_N; Wilk 3.3% vs 7.7%; "
                "BMMC Omit16 0.31% vs 0.29%)—empirically supporting equal donor biological-replicate weighting [5, 6]. "
                "Second, we benchmarked strictly group-blind unsupervised de novo PCA + donor-Harmony + Leiden clustering "
                "(resolutions 0.5 and 0.8; zero reference atlas) paired with either classical precision-weighted "
                "stratified per-cluster log2-pseudobulk EB (limma-voom/muscat paradigm, aggregated by proportion-weighted "
                "meta-t or Cauchy omnibus) or OpenKit's Theorem 2 engine (DeNovo_HarmonyLeiden_OpenKit3Way; Table S58). "
                "Classical stratified pseudobulk excelled at within-cluster ranking on within-state-dominated E-MTAB-10026 "
                "(17.7% CanGate / 28.7% CrossSite FAR@10% via meta-t), yet without exact three-way conservation or "
                "dominance testing against composition shifts it fired 2,168–2,350 nominal FDR ≤ 0.05 calls at "
                "75.9%–83.7% empirical FAR (vs OpenKit 48.4%–51.5%, or 30.4%–36.7% at min_group_prop = 0.005) and "
                "incurred severe error under omission and compositional regimes (45.4%–54.3% BMMC Omit16, 69.3%–69.5% "
                "BMMC emergent, 27.7%–34.7% Wilk). Plugging the exact same de novo Leiden clusters into OpenKit's "
                "Theorem 2 engine immediately restored exact conservation (≤ 3.58 × 10⁻¹⁵), 0.50% BMMC Omit16 error, "
                "29.0% BMMC emergent error, 6.7% Wilk error, and 48.5%–49.2% E-MTAB FDR FAR—confirming that OpenKit "
                "complements de novo clustering when atlases are absent while reference-anchored OpenKit adds faster "
                "execution (19 s vs 30–56 s) and named cross-cohort state alignment."
            ),
            (
                "Clinical stress test in human intervertebral disc degeneration: endothelial audit and age confounding",
                "We next stress-tested OpenKit on a nine-cohort human intervertebral disc degeneration (IVDD) nucleus "
                "pulposus (NP) atlas totaling 374,508 QC cells across 54 donors: seven surgical discovery cohorts "
                "(253,686 cells, 27 donors), external cadaveric GSE230809 (59,943 cells, 11 donors), and external "
                "surgical GSE153066 (60,879 cells, 16 donors; Fig. 5A–E; Tables S28–S31, S35–S36) [39, 48, 60–64]. "
                "Healthy adult NP is physiologically avascular whereas surgical herniated specimens can incorporate "
                "vascularized margins; auditing raw PECAM1⁺ UMI counts directly confirmed sparse endothelial detection "
                "in cadaveric GSE230809 (18/59,943 = 0.030%) versus surgical discovery (4.23%) and GSE153066 (5.23%; "
                "Fig. 5B, top). Uncentered closed-world transfer severely contradicted this biology in GSE230809, "
                "assigning 88.1% of cells (84.4% Healthy / 89.5% Degenerated) to Endothelial_Vascular; OpenKit's "
                "dataset-standardized closed mode cut this to 8.23% and open-set gating to 1.15% (80.68% union OOD "
                "routed to ≤ 4 subclusters requiring independent annotation). Conversely, in surgical GSE153066 "
                "(5.23% raw PECAM1⁺), OpenKit assigned only 0.43% (23.29% union OOD), illustrating potential OOD "
                "over-rejection under extreme tissue-composition divergence."
            ),
            (
                None,
                "Under our pre-locked external replication protocol on GSE230809 (Methods; Fig. 5C; Table S31), both "
                "primary consensus correlation-gain endpoints fell negative below the +0.10 pass threshold (ΔR vs "
                "All-Cell = −0.0885 [−0.2058, +0.0953]; vs Conv. Log2 = −0.1367 [−0.2296, +0.0757]), triggering "
                "negative replication reporting. Exact donor ages (Fig. 5D, left; Table S36) exposed a 10-year "
                "zero-overlap positivity violation between healthy cadaveric controls (21–27 y) and degenerated donors "
                "(37–68 y): fitting ~Deg + Age via Theorem 2 (conservation 6.99 × 10⁻¹⁵; Fig. 5D, right) shifted nominal "
                "p_dom < 0.05 within-state genes from 804 to 449 (−44.2%, 0 FDR ≤ 0.05), confirming inseparable age "
                "confounding. In surgical GSE153066 (overlapping ages 32–40 y vs 38–47 y), ~Deg + Age + Sex adjustment "
                "(conservation 1.24 × 10⁻¹⁴) yielded 50 nominal candidates; the top six clean protein-coding HGNC genes "
                "(NAB1, AKIRIN1, DNAJB6, GSDMD, RRM2B, AFF4; p_dom = 0.015–0.020; Fig. 5E) remain strictly exploratory "
                "(BH FDR = 1.00 at n = 16)."
            ),
            (
                "Sparse paired control, nine-regime synthesis, CPU scaling, and deployment workflow",
                "On the cross-chemistry paired longitudinal vaccination control (GSE164378 10x 5' + 54-ADT across the "
                "same eight Hao volunteers P1–P8, Day 0 vs Day 2, 49,147 cells, ~Day2 + Donor; Fig. 6A, Fig. S3B; "
                "Tables S24–S25, S40) [23], pure 54-ADT gating confirmed modest CD14 monocyte contraction (27.5% → 20.4% "
                "per-donor mean) with only 85/3,000 (2.8%) true within-state genes. Forcing top-10% (300) calls therefore "
                "imposes a 71.7% mathematical FAR floor (observed 86%–87% across all 16 methods). Under nominal BH "
                "FDR ≤ 0.10 control, OpenKit, Harmony, scANVI OpenOOD, and scPoli OpenOOD cleanly abstained (0 calls, "
                "empirical FAR N/A; conservation 1.85 × 10⁻¹⁵), whereas Whole-cohort PB fired 44 calls at 63.6% FAR."
            ),
            (
                None,
                "Synthesizing all nine high-signal benchmarks across all 16 harmonized methods (Table 3; Fig. 6B; Figs. "
                "S1A, S2; Tables S32–S34) shows why OpenKit functions as a robust defensive accounting layer: OpenKit "
                "achieves the lowest nine-regime mean FAR@10% overall (12.48% vs kNN Nbhd DE 12.66%, GPU scANVI OpenOOD "
                "13.06%, scPoli Closed 14.59%, Simple 1-Bin 15.87%, Harmony 16.26%, CellTypist 16.68%, SingleR 18.61%, "
                "and Whole-cohort PB 39.28%) and ranks #1 among all 14 reference-anchored methods across mean FAR@10% "
                "(12.48%), FAR@20% (21.18%), and AURC (0.3952). Reference-free kNN Nbhd DE slightly edges mean FAR@20% "
                "(20.80%) and AURC (0.3920) via synthetic BMMC yet degrades in multi-batch blood (RA 0.5920 vs 0.5639) "
                "and lacks named three-way conservation. OpenKit's aggregate lead stems from avoiding catastrophic omission "
                "or cross-platform failures rather than sweeping individual columns (worst-case reference-anchored "
                "FAR@10% regret = 6.67 pp). One-time reference calibration takes 9.36 s (10k Liu) or 14.95 s (15.9k Hao "
                "PBMC) on CPU, and post-fit query attribution scales linearly O(N) to 80,000 cells in 4.69 s (0.59 s / "
                "10k cells; Fig. 6C; Table 4; Tables S41–S42). Figure 6D distills the openkit_decompose_anndata() "
                "workflow: select closed mode (enable_ood=False) when reference coverage exceeds >92% with low OOD "
                "triggering, default open-set subclustering (enable_ood=True) under lineage omission or platform shift, "
                "and min_group_prop = 0.005 when large cohorts (n_arm ≥ 20) risk trace RNA bleed-through."
            ),
        ],
    ),
    (
        "Discussion",
        [
            (
                "Defensive open-set accounting, proportion-adaptive S_insuff rescue, and component mechanisms",
                "Our same-model factorial ablations (Fig. 1D–E; Tables S43–S44), four-method S_insuff audits (Fig. S6; "
                "Tables S51–S56), and proportion-adaptive RNA sweep (Table S57) clarify three concrete mechanisms "
                "governing multi-donor open-set attribution. First, under multi-lineage omission, donor-harmonized "
                "multi-cluster OOD subclustering—not monolithic 1-bin Unknown pooling—drives accuracy, slashing BMMC "
                "FAR@10% from 24.6% (1-Bin) and 15.1% (closed mode) down to 0.31% inside the identical five-head model. "
                "Second, query anchor recentering curbs cross-platform distance-gate saturation 13-fold within the same "
                "model (44-fold vs RefPCA-Uncal), though its downstream routing effect is cohort-dependent (improving "
                "1-Bin on Seq-Well and multi-cluster on GSE155673 while slightly elevating Seq-Well multi-cluster FAR "
                "from 1.3% to 2.9%). Third, explicitly isolating S_insuff eliminates unidentifiable single-arm leakage "
                "without discarding cells or breaking total conservation—halving BMMC RNA emergent false calls and "
                "eliminating fixed-ADT CD14_Mono leakage (23.3%/19.2%/14.3% → 0.0%)—and forwarding min_group_prop = "
                "0.005 in openkit-sc v2.1.0 overcomes large-cohort RNA bleed-through (Table S57), driving true-absent "
                "CD14_Mono unidentifiable calls to 0.0% across all 6/6 RNA architectures while also slashing natural "
                "E-MTAB-10026 FAR@10% from 40.0% to 26.0% (and closed mode from 35.0% to 24.7%) by isolating naturally "
                "sparse healthy plasmablasts (0.14%). Because small cohorts (n_arm < 20, e.g., Wilk 13d) can over-exclude "
                "genuine rare shared states at 0.005, retaining min_group_prop = 0.0 as default and enabling 0.005 for "
                "large cohorts (n_arm ≥ 20) provides a principled, data-grounded rule."
            ),
            (
                "Positioning against closed mappers, deep variational transfer, and de novo stratified pseudobulk",
                "Rather than claiming universal dominance, our 10-cohort benchmarks define sharp operational niches. "
                "When a complete same-platform reference already covers >92% of query cells without single-arm states, "
                "closed mappers or 1-bin neural classifiers match or outperform open-set subclustering (BMMC Complete_Ref: "
                "SingleR 4.4% vs OpenKit 7.5%, though SingleR suffers a 20-fold collapse to 29.6% under omission; "
                "blinded E-MTAB-10026 at min_group_prop = 0.0: scAdam 1-Bin 32.7%, Harmony 34.7%, and OpenKit's built-in "
                "closed/1-bin modes 35.0%/34.3% vs OpenKit open-set 40.0%). Similarly, GPU scANVI OpenOOD—powered by "
                "OpenKit's own OOD subclustering and Theorem 2 engine—leads same-platform 10x 3' GSE155673 (8.3% vs "
                "15.0%) and slightly Pareto-dominates Liu 46d, yet collapses in power on cross-platform MARS-seq (1 call "
                "vs 613) and runs 4.4× slower on RTX 5090 GPU than single-thread CPU OpenKit. Our Table S58 comparison "
                "against de novo Harmony + Leiden stratified pseudobulk (limma-voom/muscat paradigm) clarifies direct "
                "complementarity: classical per-cluster stratified DE excels at ranking genes when within-state signals "
                "dominate (17.7% E-MTAB CanGate top-10%), but because it lacks a conserved composition contrast it calls "
                "72%–78% of expressed genes at 75.9%–83.7% empirical FDR FAR and fails under omission/composition shifts "
                "(45.4% BMMC Omit16, 27.7% Wilk). Plugging those identical de novo Leiden clusters into OpenKit's Theorem "
                "2 engine immediately restores exact conservation and 0.50% BMMC Omit16 / 6.7% Wilk error. OpenKit thus "
                "serves as a fast, CPU-native defensive accounting layer—ranking #1 across all 14 reference-anchored "
                "methods on nine-regime mean FAR@10%, FAR@20%, and AURC—for incomplete, cross-platform, or single-arm "
                "clinical cohorts, while seamlessly toggling enable_ood=False on complete references or accepting de novo "
                "clusters when no atlas exists."
            ),
            (
                "Statistical assumptions, remaining boundaries, and future directions",
                "Five boundaries merit explicit attention. First, exact additive conservation on the cell-averaged linear "
                "CP10K scale (e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)) complements rather than replaces count-based negative-"
                "binomial per-cluster DE (DESeq2/edgeR/muscat): linear CP10K gives cells of differing library sizes equal "
                "unit weight, remains subject to intracellular compositional closure under extreme immunoglobulin or "
                "hemoglobin expression, can cancel opposing lineage-specific shifts in Σ_{S_shared}, and absorbs (Δπ)(Δμ) "
                "interaction mass into β̂_shift. While Theorem 2 generalizes identically to arbitrary donor weights "
                "(Table S58; WLS conservation ≤ 3.84 × 10⁻¹⁵, r = 0.979–1.000), equal-donor OLS consistently matched or "
                "outperformed cell-count WLS by preventing large-count donors from dominating replicate variance [5, 6]. "
                "Second, isolating high-variance single-arm compartments trades nominal BH FDR ≤ 0.05 sensitivity for "
                "zero unidentifiable calls (e.g., Plasmablast 56.7%, RBC 11.9%, CD14_Mono 0.0% in Fig. S6C; 32.1% vs "
                "47.7% injected detection in Table S56). Third, dataset-wise gene z-scoring and capped k_ood ≤ 4 "
                "subclustering can over-reject or over-compress under extreme tissue divergence, as seen in cadaveric "
                "spine GSE230809 (80.7% union OOD, negative replication ΔR = −0.0885/−0.1367, and a 10-year age "
                "positivity violation) and surgical GSE153066 (0.43% endothelial assignment vs 5.23% raw PECAM1⁺). "
                "Fourth, single-cohort jackknife 95% CIs against strong baselines typically span zero (Table 2; Fig. 4A), "
                "underscoring that method assessment requires multi-cohort consistency, controlled ablations, and "
                "biological decision audits. Finally, cohorts with n = 11–16 donors support exploratory screening "
                "(0 FDR ≤ 0.05 calls in IVDD), whereas n = 36–96 cohorts support FDR-controlled discovery and sparse-"
                "signal designs (GSE164378) rely on clean FDR abstention. Extending OpenKit with Huber/sandwich robust "
                "donor covariance, per-batch support checks, adaptive k_ood selection, and direct downstream interfaces "
                "to count-GLM per-state DE tools remains valuable future work."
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
                "gating, exact Theorem 1–2 three-way conservation (including donor-WLS and de novo cluster compatibility), "
                "and Smyth EB 1× IUT dominance inference—alongside transparent operating boundaries and toggleable closed "
                "routing—OpenKit delivers a reproducible accounting layer complementing stratified pseudobulk DE in "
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
                "GSE164378 3' and 5'; Table 1; 40-row input SHA256 manifest in Table S45) retained raw integer UMI "
                "matrices: (1) Hao et al. PBMC 3' CITE-seq reference (161,764 cells, 8 donors; Day 0 healthy reference "
                "subsampled to ≤ 2,500 cells/state across 8 leukocyte lineages, 15,916 fitted cells) [23]; (2) Luecken "
                "et al. BMMC 134-ADT CITE-seq (GSE194122; 90,261 cells, 9 donors, 4 sites, 7 lineages; strict cross-site "
                "outer folds excluding cross-site donor1: Fold A trains sites 1–2 / tests Donors 6–9; Fold B trains sites "
                "3–4 / tests Donors 2–5; 30 combos = 2 folds × 3 ref regimes × 5 scenarios) [58]; (3) COVID-19 39-ADT "
                "CITE-seq (GSE155673; 56,482 cells, 12 donors) [37]; (4) Wilk et al. Seq-Well COVID-19 (GSE150728; "
                "44,721 cells, 13 donors; AuthorCoarse13 & AuthorFine20) [36]; (5) Ledergor et al. MARS-seq myeloma "
                "(GSE117156; 54,753 cells, 66 donors; pre-locked retrospective) [38]; (6) Liu et al. 10x 5' COVID-19 "
                "(GSE161918; 125,117 cells, 46 donors, ~COVID+Age+Sex; pre-locked retrospective) [47]; (7) multi-batch "
                "RA blood (Binvignat et al. [57], CZ CELLxGENE e1a9ca56-f2ee-435d-980a-4f49ab7a952b; 108,717 cells, 36 "
                "donors, ~RA+Sex+Stage+Batch; pre-locked retrospective); (8) Hao et al. 10x 5' 54-ADT paired vaccination "
                "(GSE164378; 49,147 cells, 8 volunteers × Day 0/Day 2, ~Day2+Donor) [23]; (9) Stephenson et al. 10x 5' "
                "192-ADT COVID-19 PBMC (E-MTAB-10026; 214,362 cells, 96 ADT+ baseline donors from Cambridge [36v11] and "
                "Newcastle [39v10], ≤ 2,500 cells/donor, ~COVID+Site+Sex+Age_z; blinded protocol SHA256 = ffca4b46...; "
                "GSE228597 [59] excluded pre-modeling for 100% case–batch collinearity) [49]; and (10) nine-cohort human "
                "IVDD NP atlas (374,508 cells, 54 distinct donors across 8 disc states: 7 surgical discovery cohorts "
                "[GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889], cadaveric GSE230809, "
                "and surgical GSE153066) [39, 48, 60–64]. Full-library CP10K computes total raw library size L_i = "
                "Σ_{all g'} C_{i,g'} prior to selecting the top 3,000 shared expressed genes: X_{i,g}^CP10K = 10⁴ · "
                "C_{i,g} / max(L_i, 1), and X_{i,g}^log = ln(1 + X_{i,g}^CP10K) [65]."
            ),
            (
                "Orthogonal zero-RNA surface-protein (ADT) reference definitions",
                "To minimize RNA marker circularity across four CITE-seq benchmarks, cell identities were predicted or "
                "gated from surface-protein antibodies with zero RNA at inference, explicitly distinguishing pure-"
                "antibody rules from ADT classifiers trained on multimodal author labels: (i) BMMC 134-ADT fit an "
                "outer-fold L2 logistic classifier (C = 0.5) on training-standardized CLR antibodies against 7-lineage "
                "annotations; (ii) GSE155673 Pure 39-ADT used deterministic CLR antibody gating across 8 leukocyte gates "
                "(evaluating Natural8Ref and Omit Mono+B+Plasmablast on MarkerExcluded genes excluding 158 canonical "
                "lineage, mitochondrial, ribosomal, HLA, and IG genes); (iii) GSE164378 Pure 54-ADT gated paired Day 0 / "
                "Day 2 states strictly from 54 antibodies; and (iv) blinded E-MTAB-10026 Pure 192-ADT normalized 188 "
                "non-isotype TotalSeq-C antibodies minus donor-matched isotype baselines to build both "
                "Pure192ADT_CanonicalGate_12State (deterministic antibody rule, zero author labels, protocol §5; "
                "augmented with AB_CD14 > 0.45 & AB_SIGLEC1 > 1.0 CD14_Mono_CD169hi) and Pure192ADT_CrossSite_12State "
                "(cross-site Cambridge ↔ Newcastle 192-ADT L2 classifier trained on author labels, §3; 68.55% cell "
                "concordance; Supplementary Notes S5–S6)."
            ),
            (
                "Five-head calibrated ensemble, anchor-recentered spherical OOD gate, and RefPCA-Uncal ablation (transfer.py)",
                "Verbatim to openkit_sc/transfer.py:87–364 (Table 5), OpenKitTransferModel selects H = 1,200 shared HVGs "
                "on reference X^log and fits five group-blind heads using dataset-wise gene column standardization "
                "_zscore_cols (axis = 0, clipped [−8, 8]) and cell row L2-normalization (axis = 1): (G1) uncentered "
                "row-L2 cosine centroids; (G2) col-z row-L2 cosine centroids; (G3) col-z spherical PCA (≤ 40 PCs) L2 "
                "logistic regression (C = 2.0); (G4) col-z spherical PCA MLP ((64, 32), α = 10⁻², ≤ 80 epochs); and (G5) "
                "reference-standardized PCA L2 logistic regression (C = 0.5; G3–G5 trained on ≤ 15,000 class-balanced "
                "reference cells). Reference donor folds (min(n_ref_donors, 4)) calibrate per-head NLL temperatures T_g "
                "and collect out-of-donor spherical cosine distances d_cos(i) = 0.5(1 − max_k cos_PCA) + 0.5(1 − max_k "
                "cos_G2) to set m_ref, MAD_ref, pooled 98th percentile q_ref, and z_ref = max((q_ref − m_ref)/MAD_ref, "
                "2.0). At query time, G1–G4 average into p_inv, agreement a with G5 sets w_ref = clip((a − 0.55)/0.30, "
                "0, 1) × 0.20, and p_ens = (1 − w_ref) p_inv + w_ref p_ref. High-confidence anchors A = {max p_ens ≥ "
                "0.70} (when enable_anchor_recenter = True and |A| ≥ 200) yield τ_query = max(q_ref, m_anc + z_ref · "
                "MAD_anc); union OOD flags d_cos > τ_query or max p_ens < 0.55 (Note S2). For direct ablation, "
                "RefPCA-Uncal applies fixed reference gene standardization, un-recentered reference-PCA Euclidean "
                "gating, and an uncalibrated bootstrap z-score heuristic (Score > 2.0 in Fig. S1C)."
            ),
            (
                "Group-blind donor-harmonized OOD subclustering and operating modes (pipeline.py)",
                "In openkit_sc/pipeline.py (Table 5), OpenKit discards zero cells and never accesses condition labels "
                "during transfer, gating, or subclustering. In default open-set mode (enable_ood = True), whenever "
                "N_ood ≥ 100, OOD cells select ≤ 800 dispersed genes, compute ≤ 15 PCs via TruncatedSVD, apply "
                "donor-only Harmony (8 iterations) [22], and cluster into nc = min(4, max(1, N_ood // 200)) subclusters "
                "via MiniBatchKMeans (K_open = K_ref + nc; K_open = K_ref if N_ood < 100). Setting enable_ood = False "
                "(openkit-sc v2.1.0) bypasses OOD subclustering (K_open = K_ref) for >92%-covered references, while "
                "n_ood_clusters = 1 selects the 1-bin ablation."
            ),
            (
                "Theorems 1–2: Exact donor-level three-way conservation, proportion-adaptive support, and donor WLS (inference.py)",
                "In openkit_sc/inference.py (Table 5), let d ∈ {1, ..., D} index donors with condition c_d ∈ {0, 1}, "
                "state weights W_{i,k} (Σ_k W_{i,k} = 1), donor proportions π_{d,k}, and cell-averaged CP10K pseudobulk "
                "e_d(g) = Σ_k π_{d,k} μ_{d,k}(g). State k enters S_shared iff both arms have total cell weight ≥ 10.0, "
                "mean arm proportion ≥ min_group_prop (default 0.0; recommended 0.005 for cohorts with n_arm ≥ 20 in "
                "v2.1.0), AND ≥ min(2, n_arm) donors contributing ≥ 2.0 cells; remaining states enter S_insuff. Using "
                "group-blind pooled anchors q_pool[k], μ_pool[k,g], E_0(g) = Σ_{k ∈ S_shared} q_pool[k] μ_pool[k,g], and "
                "s_pool(g) = mean_d(e_d(g)) + 0.1, Theorem 1 defines Y_d^tot(g) = (e_d(g) − E_0(g)) / s_pool(g), "
                "Y_d^shift(g) = [Σ_{S_shared} (π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g), Y_d^within(g) = "
                "[Σ_{S_shared} π_{d,k} (μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g), and Y_d^unident(g) = [Σ_{S_insuff} "
                "π_{d,k} μ_{d,k}(g)] / s_pool(g), conserving Y_d^tot ≡ Y_d^shift + Y_d^within + Y_d^unident pointwise. "
                "Theorem 2: For any full-rank donor design X ∈ ℝ^{D × p} and any positive diagonal donor weight matrix "
                "W_don (default W_don = I for equal-donor OLS; optional donor_weights in v2.1.0), applying the shared "
                "projection P_{X,W} = (X^T W_don X)^+ X^T W_don preserves β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + "
                "β̂_unident(g; S_insuff) to IEEE-754 precision (≤ 1.24 × 10⁻¹⁴ OLS; ≤ 3.84 × 10⁻¹⁵ WLS; Fig. S1B; "
                "Table S58)."
            ),
            (
                "Empirical Bayes moderated-t, Berger 1× IUT dominance, abstaining baselines, and evaluation metrics",
                "Residual variances across active genes (mean_d e_d(g) > 0.05) undergo Smyth empirical Bayes shrinkage "
                "[54]. Testing 1× dominance |β_within(g)| > max(|β_shift(g)|, |β_unident(g)|) fits Smyth EB moderated-t "
                "on paired donor contrasts Y_within ± Y_shift (and Y_within ± Y_unident when S_insuff ≠ ∅), taking "
                "p_dom,within(g) = clip(2 · min(p_w,pos, p_w,neg), 0, 1) directly into Benjamini–Hochberg FDR [66] "
                "(symmetrically for β_shift). For S_insuff validation (Tables S51–S55), matched baselines held W, X, and "
                "the EB-IUT backend identical: 2W_Forced forces S_insuff = ∅; 2W_DropReNorm drops S_insuff cells and "
                "renormalizes π_{d,k} over S_shared; 2W_Shared2IUT masks S_insuff without Y_d^unident in Berger's IUT. "
                "Separate from the 1× IUT, the benchmark truth labeler (inference.py:755–770) uses a 1.5×/1.25× margin "
                "(mag_thresh = 0.15) to classify Comp, Within, Unident, Null (< 0.075), or Mixed genes. Tie-safe "
                "Risk–Coverage [67] sorts active genes by descending dominance confidence (stable mergesort, tied blocks "
                "averaged), reporting FAR@10%, FAR@20%, and 40-grid trapezoidal AURC (5%–100%). PureWithin_WTop20 "
                "evaluates recall strictly among true Within genes, corroborated by non-circular per-state donor-OLS "
                "Indep_WTop20. Zero-call nominal FDR thresholds (N_Called = 0) report empirical FAR as N/A."
            ),
            (
                "Known-injection stress test, min_group_prop RNA rescue, de novo Leiden + WLS audit, and IVDD protocol",
                "For the 20-replicate known-injection stress test (Table S56), each replicate retained real 96-donor "
                "E-MTAB-10026 covariates and 12-state proportions (active composition shifts plus case-only Plasmablast "
                "or CD14_Mono), kept 80% (2,400) genes strictly non-injected (δ_within ≡ 0), and injected a 1.45× "
                "within-state fold change in 20% (600 genes). For the Table S57 min_group_prop sweep ({0.0, 0.002, "
                "0.005, 0.01, 0.02}), all six frozen RNA architectures were evaluated on natural E-MTAB-10026 (CanGate "
                "and CrossSite; AllExpressed and MarkerExcluded), controlled true-absent CD14_Mono (removing both "
                "ADT-gated and author CD14/Mono_prolif from Healthy), ADT-only CD14_Mono, Plasmablast, RBC, Wilk 13d, "
                "and BMMC. For Table S58, donor-WLS evaluated w_d ∈ {1, √N_d, N_d} via shared W^{1/2} pre-multiplication; "
                "de novo clustering ran strictly group-blind 1,200-HVG TruncatedSVD (30 PCs), donor-Harmony (10 "
                "iterations), kNN (k = 15), and igraph Leiden (resolutions 0.5 and 0.8), evaluated via both OpenKit "
                "Theorem 2 (DeNovo_HarmonyLeiden_OpenKit3Way) and precision-weighted per-cluster log2(CP10K+1) Smyth "
                "EB moderated-t aggregated across bilaterally supported clusters via proportion-weighted Stouffer meta-t "
                "(StratVoomEB_Meta) or Cauchy ACAT omnibus (StratVoomEB_Omnibus). For Spine IVDD (Fig. 5; Table S31), "
                "a pre-locked three-cohort surgical discovery consensus (SHA256 = 28273433...) was tested on unseen "
                "GSE230809 via ΔR with pass criteria ΔR ≥ +0.10 and bootstrap 95% CI > 0."
            ),
            (
                "Comparator suite, resampling symmetry, BLAS pinning, and open-source archiving",
                "All 16 master-benchmark methods—plus scAdam (scParadise 1.2.0 [32]) on E-MTAB-10026—shared identical "
                "full-library CP10K inputs, 3,000 genes, covariate designs, and (for state-anchored methods) Theorem 2 "
                "EB-IUT (Python/SciPy [68]). GPU scPoli [29, 31], scANVI [30, 69], and scAdam [32] ran on one RTX 5090, "
                "alongside Whole-cohort PB [5, 54] and reference-free kNN Neighborhood DE [20]. Single-thread BLAS "
                "(OMP/OPENBLAS/MKL/NUMEXPR = 1) was pinned for same-model ablations (Tables S43–S44), blinded "
                "E-MTAB-10026 (Tables S46–S50), S_insuff and stress tests (Tables S51–S58), and portable /tmp "
                "verification (bitwise repeatability max |diff| = 0.0 on BMMC Fold A; Table S45). Paired uncertainty used "
                "leave-one-donor-out (n = 12–13) or stratified delete-group jackknife (22×3d MARS-seq, 23×2d Liu, 18×2d "
                "RA, 21 blocks E-MTAB-10026) [70], with fixed-upstream GPU rows explicitly flagged in Table 2. Source "
                "code, all 58 Supplementary Tables, pre-locked protocols, compact sufficient-statistics fixtures, "
                "claims-to-table traceability matrix, and the isolated /tmp verification suite ship in openkit-sc "
                "(https://github.com/babarose2023/openkit-sc; permanent Zenodo archive: "
                "https://doi.org/10.5281/zenodo.24688734)."
            ),
        ],
    ),
    (
        "Additional files",
        [
            (
                None,
                "Additional file 1 (Additional_file_1_Supplementary_Information.pdf): Supplementary Notes S1–S7 "
                "(mathematical proofs of Theorems 1–2 including WLS conservation, five-head ensemble & 5-seed ablation, "
                "orthogonal ADT gating, Spine IVDD pre-locked boundary, blinded E-MTAB-10026 protocol disclosure, "
                "S_insuff four-method validation, min_group_prop RNA rescue, and de novo Leiden/WLS audits, plus guide "
                "to Tables S1–S58) and Supplementary Figures S1–S6."
            ),
            (
                None,
                "Additional file 2 (Additional_file_2_Supplementary_Tables_S1_to_S58.xlsx): Complete zero-truncation "
                "Excel workbook containing README_Index and all 58 audited data tables (Tables S1–S58, including "
                "10-cohort input hashes in Table S45, blinded E-MTAB-10026 in Tables S46–S50, four-method S_insuff in "
                "Tables S51–S55, known-injection stress test in Table S56, min_group_prop end-to-end RNA rescue in "
                "Table S57, and Donor-WLS & De Novo Harmony + Leiden stratified pseudobulk comparison in Table S58)."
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
                "The openkit-sc Python package (MIT license; v2.0.0 frozen core archived on Zenodo and backward-"
                "compatible v2.1.0 with min_group_prop, enable_ood, and donor_weights on GitHub), CLI tools, all 58 "
                "Supplementary Tables (Additional file 2), real-data BMMC Fold A fixture, compact sufficient-statistics "
                "fixtures for E-MTAB-10026, Wilk, and BMMC, pre-locked protocols, standalone verification scripts, "
                "claims-to-table traceability matrix, and isolated /tmp verification entry point "
                "(bash reproduce_final_independent_verify.sh) are openly archived at "
                "https://github.com/babarose2023/openkit-sc and permanently archived at Zenodo "
                "(https://doi.org/10.5281/zenodo.24688734; Concept DOI https://doi.org/10.5281/zenodo.24688733)."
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
        "(E) Descriptive complete-reference comparison (10 Complete_Ref combos, zero omitted lineages; SingleR 4.4% and scANVI OpenOOD 5.4% lower than OpenKit 7.5%, contrasting with SingleR's 29.6% omission collapse in Panel C) on the identical FAR@10% scale and 10-method ordering."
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
        "(A) Full-width paired ΔAURC 95% CI forest across three pre-locked retrospective external cohorts (MARS-seq 66d, Liu 46d, RA 36d; symmetric per-block re-runs), Pure 39-ADT omission, and blinded E-MTAB-10026 (96 donors, 21 Site×Status blocks; showing both CanonicalGate and CrossSite; †GPU scANVI/scAdam upstream predictions fixed from full cohort, Theorem 2 recomputed per block; Tables S37–S39, S47): retrospective CIs cross zero while E-MTAB CanonicalGate vs scAdam 1-Bin (+0.0423 [+0.0045, +0.0801], red) lies strictly above zero (full 192-ADT & S_insuff audits in Figs. S5–S6; min_group_prop = 0.005 sensitivity in Table S57). "
        "(B) Orthogonal GSE155673 Pure 39-ADT zero-RNA MarkerExcluded benchmark comparing multi-lineage omission (colored bars; scANVI OpenOOD 13.0%, OpenKit 16.6%) against coarse 8-gate natural truth lacking CD41/CD235a (gray bars). "
        "(C) Liu 46d (~COVID + age + sex) nominal BH FDR ≤ 0.05 empirical FAR vs recall frontier across all 12 labeled methods (scANVI OpenOOD slightly Pareto-dominating OpenKit). "
        "(D) Liu 46d reference attribution quadrant confirming 785 within-state DE genes (navy), preventing 226/328 Whole-cohort PB false calls (orange), and correctly excluding 8/8 pure composition-shift genes (red diamonds)."
    ),
    (
        "Figure 5. Clinical stress test in nine-cohort human intervertebral disc degeneration (374,508 cells, 54 donors).",
        "(A) Seven-cohort surgical discovery NP atlas UMAP (253,686 QC cells, eight states). "
        "(B) Two-part raw-UMI endothelial audit (Table S35): top, raw PECAM1⁺ detection (% of cohort QC cells with n/N denominators) contrasting sparse cadaveric GSE230809 (0.03%) against surgical discovery (4.23%) and surgical GSE153066 (5.23%); bottom, pooled cell-level Endothelial assignments comparing uncentered closed transfer in GSE230809 (88.1% pooled; 84.4%/89.5% by arm) against OpenKit closed mode (8.2%) and open-set mode (1.15% in GSE230809, 0.43% in GSE153066). "
        "(C) Pre-locked SHA256 external replication boundary on GSE230809 (primary 95% CIs cross 0 below +0.10; Sens. 1–2 point estimates only; Table S31). "
        "(D) Exact donor age distributions showing a 10-year zero-overlap gap in GSE230809 (left; Table S36) and ~Deg + Age Theorem 2 confounding instability (right: 804 → 449 nominal p_dom < 0.05 genes; 0 FDR ≤ 0.05). "
        "(E) Exploratory ~Deg + Age + Sex Theorem 2 decomposition (dimensionless s_pool-scaled β̂) of top six protein-coding HGNC genes in GSE153066 (nominal p_dom = 0.015–0.020; all BH FDR = 1.00)."
    ),
    (
        "Figure 6. Sparse paired control, nine-regime Pareto frontier, CPU scaling, and deployment workflow.",
        "(A) Cross-chemistry paired longitudinal vaccination control (GSE164378 5' 54-ADT, same 8 Hao volunteers P1–P8, N_TruePos = 85/3,000): top status strip separates nominal BH FDR ≤ 0.10 zero-call methods (0 calls, empirical FAR N/A; conservation 1.85 × 10⁻¹⁵) from the 0% FAR baseline below; dashed teal line marks the 71.7% forced top-10% lower bound, whereas Whole-cohort PB makes 44 calls at 63.6% empirical FAR (Table S24). "
        "(B) Nine-regime mean FAR@10% versus mean AURC Pareto frontier across 15 methods (Whole-cohort PB off-scale at 39.3%, 0.563; Table 3; Figs. S1A, S2). "
        "(C) Post-fit linear O(N) CPU scaling (5k–80k query cells in 4.69 s; 0.59 s/10k) with one-time reference-fit cost inset (10k Liu: 9.36 s; 15.9k Hao: 14.95 s; Table 4; Tables S41–S42). "
        "(D) Practical deployment workflow (openkit_decompose_anndata): select closed mode (2A, enable_ood=False) on >92%-covered references or default open-set spherical gating and multi-cluster substate discovery (2B, enable_ood=True) under omitted lineages or platform shifts—with min_group_prop = 0.005 recommended for large cohorts (n_arm ≥ 20)—before entering the unified three-way engine (≤ 1.24 × 10⁻¹⁴) and three attribution outcomes."
    ),
]

# Full 70 references in verified BMC 6-author Vancouver format (strictly ordered 1->70!)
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
