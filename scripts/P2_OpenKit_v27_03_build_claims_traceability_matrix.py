#!/usr/bin/env python3
"""
P2_OpenKit_v27_03_build_claims_traceability_matrix.py
Generates a formal Claims Traceability Matrix (V27_Claims_Traceability_Matrix.tsv)
mapping every headline claim in the Abstract, Main Text, and Cover Letter to its
exact Estimand, Statistical Unit, Denominator, Truth Construction, Raw Input,
Code Location, Audited Result Table Row, and Boundary Condition.
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
V17 = ROOT / "results/v17_sprint_audit"


def main():
    rows = [
        {
            "Claim_ID": "C1_Algebraic_Conservation",
            "Manuscript_Location": "Abstract; Results §1; Methods; Table 4; Fig. S1B; Cover Letter",
            "Headline_Claim": "Exact covariate-adjusted donor- and gene-level conservation (<= 1.24e-14)",
            "Estimand": "max_g |beta_total(g) - beta_shift(g) - beta_within(g) - beta_unident(g)| under common OLS projection P_X",
            "Statistical_Unit": "Donor-level outcomes (D donors x 3,000 genes)",
            "Denominator": "All 3,000 expressed shared genes per cohort",
            "Truth_Construction": "Exact IEEE-754 algebraic identity (internal estimator property, NOT biological proof)",
            "Raw_Input_Accession": "GSE155673, GSE230809, GSE153066, GSE164378, GSE161918 (Table S45)",
            "Code_Location": "openkit_sc/inference.py:320-466",
            "Result_Table_Row": "Table S28, S41, S45; Fig. S1B (max 1.24e-14 on GSE153066 ~Deg+Age+Sex)",
            "Boundary_Condition": "Internal mathematical identity of shared linear OLS projection; biological accuracy audited separately.",
        },
        {
            "Claim_ID": "C2_Cohort_Inventory",
            "Manuscript_Location": "Abstract; Background; Table 1; Methods; Cover Letter",
            "Headline_Claim": "1,279,832 QC cells across 340 unique donors from 9 independent human studies (10 assay cohorts)",
            "Estimand": "Unique donor and QC cell counts across audited benchmarks",
            "Statistical_Unit": "Unique human donor; QC cell",
            "Denominator": "348 donor-cohort entries minus 8 overlapping Hao GSE164378 volunteers (P1-P8) = 340 unique donors",
            "Truth_Construction": "Direct audit of raw metadata files (GSE164378 3P/5P CSVs, Spine h5ads, E-MTAB-10026)",
            "Raw_Input_Accession": "GSE164378, GSE194122, GSE155673, GSE150728, GSE117156, GSE161918, CELLxGENE e1a9ca56 (Binvignat 2024), E-MTAB-10026, 9 Spine GEOs",
            "Code_Location": "scripts/P2_OpenKit_v24_00_build_s45_exhaustive_hashes.py",
            "Result_Table_Row": "Table 1; Table S45 (40-row SHA256 manifest)",
            "Boundary_Condition": "GSE164378 5' vaccination shares donors P1-P8 with 3' reference and is explicitly not counted as an independent study.",
        },
        {
            "Claim_ID": "C3_MultiCluster_OOD_Ablation",
            "Manuscript_Location": "Abstract; Results §1; Fig. 1D; Discussion; Cover Letter",
            "Headline_Claim": "Same-model multi-cluster OOD slashes BMMC 16-omission FAR@10% from 24.6% (1-Bin) to 0.31%",
            "Estimand": "Mean tie-safe FAR@10% across 16 BMMC omission combos (2 outer folds x 2 omit regimes x 4 scenarios) inside 1 fitted 5-head model",
            "Statistical_Unit": "Top-10% expressed genes per combo (300/3,000 genes) under single-thread BLAS (1/1/1/1)",
            "Denominator": "16 omission combos across Fold A (Donors 6-9) and Fold B (Donors 2-5)",
            "Truth_Construction": "Orthogonal 134-ADT CLR protein labels (zero RNA) + reference 3-way evaluation labeler (1.5x/1.25x margin)",
            "Raw_Input_Accession": "GSE194122 (BMMC 134-ADT CITE-seq)",
            "Code_Location": "scripts/P2_OpenKit_v22_01_locked_multiseed_2x2_ablation.py:133",
            "Result_Table_Row": "Table S43 (4 factorial 2x2 arms + 1 Closed_NoOOD reference: 1-Bin 24.6% vs Multi-On 0.31%, Closed 15.1%)",
            "Boundary_Condition": "Under complete reference (zero omission, Fig. 2E) OpenKit mean 7.5% does not beat SingleR (4.4%) or scANVI OpenOOD (5.4%).",
        },
        {
            "Claim_ID": "C4_BMMC_CaseOnly_Sinsuff",
            "Manuscript_Location": "Abstract; Results §1 & §5; Fig. 1C; Fig. S6A-B; Cover Letter",
            "Headline_Claim": "Isolating S_insuff halves emergent-state false calls in end-to-end BMMC RNA (13.6%/13.1%/14.0% -> 6.8%)",
            "Estimand": "Unident_FC_Cov20 (% of top-20% called genes that are true Unidentifiable) across 4 CaseOnly_EmergentState omission combos",
            "Statistical_Unit": "Top-20% called genes per combo (600/3,000)",
            "Denominator": "4 outer-fold omission combos (Fold A/B x Omit Myeloid / Omit Myeloid+B)",
            "Truth_Construction": "Orthogonal 134-ADT CLR labels + frozen 4-method unified t_dom comparison (Table S55); legacy 7-arch multithread Table S1 gives 14.3%->7.0%",
            "Raw_Input_Accession": "GSE194122 (BMMC 134-ADT CITE-seq)",
            "Code_Location": "scripts/P2_OpenKit_v26_01_sinsuff_corrected_and_abstaining_baselines.py",
            "Result_Table_Row": "Table S55 (OpenKit_RNA_EndToEnd); Table S1 (multithreaded 7-architecture comparison)",
            "Boundary_Condition": "Constructed case-only lineage omission regime; end-to-end RNA reduces error ~50% (13.6%->6.8%), exact 134-ADT eliminates to 0.0%.",
        },
        {
            "Claim_ID": "C5_Controlled_CD14Mono_Sinsuff",
            "Manuscript_Location": "Abstract; Results §5; Fig. S6A-D; Discussion; Cover Letter",
            "Headline_Claim": "Fixed 192-ADT CD14-monocyte Unident_FC@20% drops 23.3%/19.2%/14.3% -> 0.0% (at 0% FDR<=0.05 recall; RNA bleed-through 18.5%)",
            "Estimand": "Unident_FC_Cov20, PureWithin_WTop20, Indep_WTop20 (stratified OLS), PureWithin_FDR05 under frozen W, X, t_dom",
            "Statistical_Unit": "96 donors (~COVID+Site+Sex+Age_z), 21-block Site x Status symmetric jackknife",
            "Denominator": "N_Unid=716, N_Within=86, N_Comp=436 (Indep OLS N=352)",
            "Truth_Construction": "Fixed pure 192-ADT CanonicalGate labels with healthy CD14_Mono removed + non-circular per-state donor-OLS truth",
            "Raw_Input_Accession": "E-MTAB-10026 (Stephenson 192-ADT CITE-seq, 96 balanced donors)",
            "Code_Location": "scripts/reproduce_sinsuff_external_validation.py (Check #5 in verify script)",
            "Result_Table_Row": "Tables S51, S52, S53 (Delta vs 2W_Shared2IUT UnidFC20 = -14.3 pp [-20.1, -8.6]; RNA check N_Sinsuff=0, UnidFC20=18.5%)",
            "Boundary_Condition": "Requires clean state isolation; calibrated FDR<=0.05 recall drops to 0.0% (1.2% in 2W_Shared2IUT); frozen RNA transfer suffers control-arm bleed-through.",
        },
        {
            "Claim_ID": "C6_Blinded_Natural_Blood_Boundary",
            "Manuscript_Location": "Abstract; Results §4; Table 3; Fig. 4A; Fig. S5; Discussion; Cover Letter",
            "Headline_Claim": "High-coverage (>92%) natural 96-donor blood establishes neither superiority nor +/-2 pp equivalence (32.6 s CPU)",
            "Estimand": "Paired Delta FAR@10% and Delta AURC (21-block Site x Status jackknife) under BOTH CanonicalGate (§5) & CrossSite (§3)",
            "Statistical_Unit": "96 unique ADT+ baseline donors (214,362 PBMCs, <=2,500/donor)",
            "Denominator": "3,000 expressed genes; 21 Site x Status blocks",
            "Truth_Construction": "Both Pure192ADT_CanonicalGate_12State (pure antibody rule) and Pure192ADT_CrossSite_12State (68.55% cell concordance)",
            "Raw_Input_Accession": "E-MTAB-10026 (protocol V24 SHA256=ffca4b46...; GSE228597 excluded pre-modeling for 100% batch collinearity)",
            "Code_Location": "scripts/P2_OpenKit_v24_01_blinded_emtab10026_192adt_validation.py",
            "Result_Table_Row": "Table 3; Tables S46-S50 (vs scANVI +1.33/+1.00 pp; vs scAdam 1-Bin CanonicalGate AURC +0.0423 [+0.0045,+0.0801] fixed GPU preds)",
            "Boundary_Condition": "Defines high-coverage natural-blood operating boundary; GPU comparators reused full-cohort cell predictions per block (non-symmetric).",
        },
        {
            "Claim_ID": "C7_KnownInjection_StressTest_S56",
            "Manuscript_Location": "Results §1; Methods; SI Note S6; Cover Letter",
            "Headline_Claim": "Known-injection 20-rep stress test: 0.0 non-injected calls in CD14_Mono for OpenKit (32.07% detect) & 2W_Shared2IUT (47.67% detect)",
            "Estimand": "Empirical non-injected call fraction and injected-gene detection rate at nominal BH<=0.05 under active comp + S_insuff shifts",
            "Statistical_Unit": "20 Monte Carlo replicates x 96 real donors x 3,000 genes (60,000 gene tests/regime)",
            "Denominator": "~2,400 non-injected genes (delta_within==0) and 600 1.45x injected genes per replicate",
            "Truth_Construction": "Binary known-injection labels on real E-MTAB-10026 donor proportions & permuted residuals (NOT strict IUT dominance truth; 33-52/600 CD14 injected genes fall below dominance threshold)",
            "Raw_Input_Accession": "V26_Fixture_EMTAB10026_96d_SufficientStats.npz (derived from E-MTAB-10026)",
            "Code_Location": "scripts/P2_OpenKit_v27_01_composite_null_calibration.py (Check #6 in verify script)",
            "Result_Table_Row": "Table S56 (Plasmablast OpenKit 0.37% / 83.67% vs 2W_Shared2IUT 0.51% / 84.48% vs Whole_PB 6.46% misattrib; CD14 OpenKit 0.00% / 32.07% vs 2W_Shared2IUT 0.00% / 47.67% vs Whole_PB 34.12% misattrib)",
            "Boundary_Condition": "Whole_PB tests total expression rather than within-state dominance; non-injected call fraction measures within-state misattribution, not failure of Whole_PB's total-DE FDR.",
        },
        {
            "Claim_ID": "C8_CrossPlatform_Anchor_TradeOff",
            "Manuscript_Location": "Results §1 & §3; Fig. 1E; Fig. 3A-D; Discussion; Cover Letter",
            "Headline_Claim": "Anchor recentering cuts Seq-Well distance gating 13-fold (23.1%->1.8%) across 5/5 seeds while Multi-Cluster FAR@10% rises 1.3%->2.9%",
            "Estimand": "5-seed paired OOD trigger rates and tie-safe FAR@10% inside identical 5-head model",
            "Statistical_Unit": "5 random seeds {42,101,202,303,404} on 44,721 Seq-Well cells (13 donors)",
            "Denominator": "All 44,721 query cells (OOD rates); top-10% expressed genes (FAR@10%)",
            "Truth_Construction": "Wilk AuthorCoarse13 & AuthorFine20 reference attribution",
            "Raw_Input_Accession": "GSE150728 (Wilk Seq-Well COVID-19)",
            "Code_Location": "scripts/P2_OpenKit_v22_01_locked_multiseed_2x2_ablation.py",
            "Result_Table_Row": "Table S44 (5/5 seeds Dist 23.10->1.77%, Union 27.29->12.22%, 1-Bin 7.53->4.87%, Multi-Cl 1.27->2.87%)",
            "Boundary_Condition": "Anchor recentering reliably curbs distance-gate over-triggering; downstream attribution gain depends on cohort and routing.",
        },
        {
            "Claim_ID": "C9_Spine_IVDD_Clinical_Boundary",
            "Manuscript_Location": "Results §6; Fig. 5A-E; Discussion; SI Note S4; Cover Letter",
            "Headline_Claim": "Human IVDD 9-cohort atlas (374,508 cells, 54 donors): raw PECAM1+ 0.03% vs 84-89% closed Endo; pre-locked GSE230809 Track B boundary",
            "Estimand": "Raw PECAM1+ fraction, locked correlation gain Delta R, and covariate-adjusted Theorem 2 transition",
            "Statistical_Unit": "54 distinct donors (27 discovery + 11 GSE230809 + 16 GSE153066)",
            "Denominator": "59,943 QC cells (GSE230809), 60,879 (GSE153066), 253,686 (7 discovery cohorts)",
            "Truth_Construction": "Raw UMI PECAM1>0 audit; SHA256-locked V3 replication verdict; exploratory ~Deg+Age(+Sex) Theorem 2 contrasts",
            "Raw_Input_Accession": "GSE165722, GSE251686, GSE199866, GSE205535, GSE255768, GSE160756, GSE244889, GSE230809, GSE153066",
            "Code_Location": "scripts/P2_OpenKit_v20_01_symmetric_celltypist_and_exact_audits.py",
            "Result_Table_Row": "Tables S28-S31, S35-S36 (Delta R = -0.0885 / -0.1367; GSE230809 804->449 nominal, 0 FDR<=0.05)",
            "Boundary_Condition": "Locked primary endpoints failed +0.10 threshold (Track B); GSE153066 candidates (n=16) are strictly exploratory (0 FDR<=0.05).",
        },
    ]
    out_p = V17 / "V27_Claims_Traceability_Matrix.tsv"
    pd.DataFrame(rows).to_csv(out_p, sep="\t", index=False)
    print(f"[SAVED] {out_p} ({len(rows)} headline claims mapped)")


if __name__ == "__main__":
    main()
