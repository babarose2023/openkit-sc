# OpenKit v2.0 Independent Three-Way ($S_{\text{insuff}}$) vs Two-Way Validation Protocol (v25)

- **Protocol Version**: v25-locked-1.0
- **Lock Timestamp (UTC)**: 2026-11-23T15:50:00Z (written and SHA256-locked strictly PRIOR to executing any Two-Way vs Three-Way comparison on `E-MTAB-10026` or `Wilk` in v25)
- **Frozen OpenKit Core**: `openkit_sc v2.0.0` (`transfer.py` + `inference.py` + `pipeline.py` + `baselines.py`, composite SHA256 = `d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29`) — ZERO code or threshold changes.

## 1. Scientific Objective
Directly validate the central methodological innovation of OpenKit v2.0 — **isolating states lacking bilateral donor support ($S_{\text{insuff}}$) in Three-Way decomposition versus Matched Two-Way Kitagawa decomposition** — on independent real human cohorts outside BMMC (`GSE194122`), holding cell labels `W`, covariate design `X`, and the Smyth EB-IUT inference engine **100% frozen and identical** between Two-Way (`min_cells_per_group=0, min_donors_per_group=0, min_donor_cell_weight=0`) and Three-Way (frozen default `min_cells_per_group=10.0, min_donors_per_group=2, min_donor_cell_weight=2.0`).

## 2. Independent Real-Cohort Scenarios (Strictly Separating Natural Zero-Deletion vs Controlled Asymmetric Support)

### Tier A — 100% Natural, Zero-Deletion Asymmetric Donor Support (NO cells or donors deleted)
1. **`EMTAB_Natural_Pure192ADT_CD169` (Pure Antibody Gate, Zero RNA, Zero Author Labels, Zero Deletion)**:
   - Cohort: Stephenson et al. `E-MTAB-10026` (96 baseline ADT+ donors across Cambridge + Newcastle, `214,362` PBMCs, `~COVID + Site + Sex + Age_z`, `df = 91`).
   - State partition: `Pure192ADT_CanonicalGate_12State` augmented with canonical Type-I IFN-induced inflammatory monocytes **`CD14_Mono_CD169hi`** gated strictly by surface antibodies (`AB_CD14 > 0.45` and `AB_SIGLEC1 > 1.0`, zero RNA, zero author clusters): **`2,107` cells across `36/75` COVID donors (`≥2` cells)** vs **`8` total cells (`< 10`) across `21` Healthy donors** (naturally enters $S_{\text{insuff}}$ under frozen defaults).
   - Sensitivity threshold check: `AB_CD14 > 0.45` & `AB_SIGLEC1 > 1.5` (`172` cells, `13/75` COVID `d≥2` vs `2` cells, `0/21` Healthy `d≥2`).
2. **`EMTAB_Natural_FullClustering_Clinical` (Real Clinical Fine-State Partition, Zero Deletion)**:
   - Cohort: Same `E-MTAB-10026` 96 donors (`214,362` PBMCs, `~COVID + Site + Sex + Age_z`).
   - Natural $S_{\text{insuff}}$ states present untouched in Stephenson et al. `full_clustering`: `B_malignant` (`2,291` cells, `1/75` COVID donor with incidental B-cell malignancy vs `0/21` Healthy), `Mono_prolif` (`158` cells, `18/75` vs `0/21`), `HSC_CD38neg` (`165` cells, `26/75` vs `7` cells/`1/21`), `HSC_prolif` (`35` cells, `7/75` vs `2` cells/`1/21`).
3. **`Wilk_Natural_SeqWell_ActivatedGranulocyte` (Cross-Platform Seq-Well, Zero Deletion)**:
   - Cohort: Wilk et al. `GSE150728` (13 donors, `44,721` PBMCs, `AuthorFine20`).
   - Natural $S_{\text{insuff}}$ state untouched in author annotations: `Activated Granulocyte` (`200` cells across `6/7` COVID donors vs `6` cells across `1/6` Healthy donors).

### Tier B — Explicitly Labeled Controlled Asymmetric-Support Validation (Pure 192-ADT `CanonicalGate` on Independent `E-MTAB-10026`, Zero Author Labels, Zero RNA Truth)
- Starting from pure antibody-gated `Pure192ADT_CanonicalGate_12State` (`96` donors, `~COVID + Site + Sex + Age_z`), construct clean controlled case-only donor-support gaps (retaining 0 Healthy donors, and separately 1 Healthy donor to test the `min_donors_per_group = 2` boundary) for four distinct protein-defined lineages one at a time:
  1. `Ctrl_Asym_Platelet_CD41` (expanded non-leukocyte lineage)
  2. `Ctrl_Asym_Plasmablast` (expanded `CD38++ CD27++` effector B lineage)
  3. `Ctrl_Asym_RBC_CD235ab` (expanded `CD235ab+` erythroid lineage)
  4. `Ctrl_Asym_CD14_Mono` (major myeloid stress test)
- Evaluate BOTH:
  - **Frozen exact protein labels (`W = W_ADT`)**: isolating the exact 2-Way vs 3-Way decomposition theorem with zero transfer error.
  - **Frozen RNA-inferred labels (`OpenKit v2.0`, `scANVI OpenOOD`, `scAdam OpenOOD`, `Harmony`)** on `Ctrl_Asym_Platelet_CD41` and `Ctrl_Asym_RBC_CD235ab` (testing whether $S_{\text{insuff}}$ benefits persist when cell labels are predicted purely from RNA!).

## 3. Pre-Specified Dual Endpoints & Strictly Symmetric Resampling
Every comparison holds `W`, `X`, and the Smyth EB-IUT backend **100% fixed and symmetric** across Two-Way and Three-Way, and reports:
1. **Pre-Specified Endpoint 1 (Unidentifiable Signal Protection)**:
   - `Unident_FalseCall_Cov20`: fraction of top-20% within-state calls that are truly `Unidentifiable`
   - `N_Unident_Called_FDR05` & `Unident_CallRate_FDR05`: count & percentage of truly `Unidentifiable` genes falsely called `Within-State DE` at calibrated `FDR ≤ 0.05` (plus `@FDR ≤ 0.10`)
   - `FAR@10%`, `FAR@20%`, `AURC` (`AllExpressed` and `MarkerExcluded`)
   - **External Non-Circular Sentinel Check**: false `Within-State DE (FDR ≤ 0.05)` rate on independent canonical lineage markers of the single-arm state (`CD79A/MS4A1/CD19/TCL1A/CD79B` for `B_malignant`; `PPBP/PF4/NRGN/GP9/TUBB1` for `Platelet_CD41`; `MZB1/JCHAIN/XBP1/IGHA1/IGHG1` for `Plasmablast`; `HBB/HBA1/HBA2/ALAS2/AHSP` for `RBC_CD235ab`).
2. **Pre-Specified Endpoint 2 (Bilaterally Supported Signal Preservation)**:
   - `Shared_Within_Recall_Cov20`: recall among bilaterally supported ($S_{\text{shared}}$) true within-state DE genes at 20% coverage
   - `Shared_Within_Recall_FDR05` (and `@FDR ≤ 0.10`): recall among bilaterally supported ($S_{\text{shared}}$) true within-state DE genes at calibrated `FDR ≤ 0.05`
   - Plus **strictly symmetric 21-block Site×Status paired donor jackknife 95% CIs** (`E-MTAB-10026`, `df = 20`) and **13-donor LOO jackknife 95% CIs** (`Wilk`, `df = 12`) comparing `Three-Way minus Two-Way` on identical per-block frozen labels.
