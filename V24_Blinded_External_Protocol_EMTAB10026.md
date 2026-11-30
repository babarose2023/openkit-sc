# OpenKit v2.0 Blinded External Validation Protocol — Stephenson et al. E-MTAB-10026 (192-ADT Multi-Center PBMC CITE-seq)

- **Protocol Version**: v24-locked-1.1 (memory-safe donor-balanced cap added after OOM exit 137 prior to any RNA model completing; strictly zero RNA model outputs viewed)
- **Lock Timestamp (UTC)**: 2026-11-23T12:27:00Z (locked strictly PRIOR to obtaining ANY RNA transfer, OOD, or differential attribution results on E-MTAB-10026)
- **Frozen OpenKit Core**: `openkit_sc v2.0.0` (`transfer.py` + `inference.py` + `pipeline.py` + `baselines.py`, sorted composite SHA256 = `d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29`) — **ZERO hyperparameter, threshold, or code changes permitted.**

## 1. Pre-Modeling Data Eligibility Audit & Cohort Selection
Two candidate public multi-donor CITE-seq cohorts were screened strictly on metadata, batch structure, and antibody coverage prior to any RNA modeling:
1. **Excluded — `GSE228597` (Blum et al., *Nature* 2024, ICI-myocarditis PBMC)**: Screened and **excluded prior to modeling** because 100% of `myocarditis` cells (`n = 239,183`) resided in 2023 `dash0_45` channels while 100% of `control` cells resided in 2024 `irAE_controls` channels (`n = 121,590`) or `dash1_8` CD8-sorted pools (`n = 5,293`), creating complete case–batch collinearity.
2. **Qualified — `E-MTAB-10026` (Stephenson et al., *Nature Medicine* 2021, `haniffa21.processed.h5ad`)**:
   - Contains integer raw UMI counts in `layers['raw']` across `24,737` RNA genes and `192` TotalSeq-C surface-protein antibodies (`feature_types == 'Antibody Capture'`), including 4 isotype controls (`AB_Mouse IgG1_K_Iso`, `AB_Mouse_IgG2a_K_Iso`, `AB_Mouse_IgG2b_K_Iso`, `AB_Rat_IgG2b_K_Iso`).
   - **Pre-locked inclusion criteria** (applied purely from sample metadata and ADT raw sums):
     - `Resample == 'Initial'` (one unique baseline draw per patient; strict donor independence),
     - `Status ∈ {'Covid', 'Healthy'}` (excluding `Non_covid` and `LPS` perturbation arms),
     - `Site ∈ {'Cambridge', 'Ncl'}` (excluding single-arm `Sanger` which has 11 COVID and 0 Healthy donors),
     - Donor-level `frac_adt_pos ≥ 0.90` and `n_cells ≥ 200`, keeping cells with `adt_raw_sum > 0`.
   - **Resulting qualified cohort**: **96 unique independent donors** (`75 COVID` vs `21 Healthy`: Cambridge `36 vs 11`, Newcastle `39 vs 10`), `493,128` eligible ADT+ PBMC cells (`min = 634`, `median = 4,100`, `max = 14,317` cells/donor), cross-platform **10x Genomics 5' v1.1** chemistry with balanced `Sex` and overlapping `Age_interval`. To keep peak host RAM strictly below 12 GB across all 10 CPU/GPU methods and 21 delete-group jackknife iterations while retaining **all 96 independent donors** and avoiding dominance by extreme 14k-cell donors, each donor is uniformly subsampled (`seed = 42`, group-blind) to at most `2,500` cells (`~220k` total PBMCs).

## 2. Frozen Reference Atlas & Natural Reference Missingness
- **Frozen Reference**: Hao et al. 10x 3' healthy PBMC reference (`GSE164378`, `18,259` subsampled Day-0 cells across 8 modeled leukocyte lineages: `B_Cell`, `CD14_Mono`, `CD16_Mono`, `CD4_T`, `CD8_T`, `DC_pDC`, `NK`, `Plasmablast`), identical to all prior PBMC benchmarks.
- **Confirmed Natural Reference Missingness (verified purely by 192-ADT surface proteins prior to modeling)**:
  - `Platelet_CD41`: `AB_ITGA2B` (+0.63) & `AB_SELP` (+0.68), expanded `1.62×` in COVID (`2.50% → 4.05%`), absent from Hao 8-state reference.
  - `RBC_CD235ab`: `AB_CD235ab` (+2.21), expanded `2.47×` in COVID (`0.57% → 1.40%`), absent from Hao 8-state reference.
  - `HSPC_CD34`: `AB_CD34` (+0.43), expanded `3.56×` in COVID (`0.14% → 0.49%`), absent from Hao 8-state reference.
  - `MAIT_Va72`: `AB_TCR_Va7.2` (+0.52), depleted `2.25×` in COVID (`2.09% → 0.93%`), absent as a distinct lineage in Hao 8-state reference.
  - Plus emergent `Mono_prolif` (29 COVID donors vs 0 Healthy donors with `≥ 2` cells).

## 3. Orthogonal Zero-RNA Surface-Protein Ground-Truth Definitions
All evaluated methods receive **exclusively RNA UMI counts** (`24,737` genes → top `3,000` expressed shared genes, full-library CP10K normalization). Ground-truth cell identities are defined **without any RNA input**:
1. **Primary Truth — `Pure192ADT_CrossSite_12State`**: Strict cross-site out-of-center L2 logistic classifier trained exclusively on isotype-corrected 192-ADT surface protein counts (Cambridge trains → predicts unseen Newcastle; Newcastle trains → predicts unseen Cambridge; zero RNA input — mirroring our published BMMC cross-site 134-ADT truth protocol) defining 12 states: 8 modeled (`B_Cell`, `CD14_Mono`, `CD16_Mono`, `CD4_T`, `CD8_T`, `DC_pDC`, `NK`, `Plasmablast`) + 4 natural unmodeled (`Platelet_CD41`, `RBC_CD235ab`, `HSPC_CD34`, `MAIT_Va72`).
2. **Secondary Sensitivity Truth #1 — `Pure192ADT_CanonicalGate_12State`**: Deterministic canonical immunological gating purely on isotype-corrected 192-ADT counts (zero author labels, zero RNA genes).
3. **Secondary Sensitivity Truth #2 — `Author18State`**: Original Stephenson et al. 18-state `initial_clustering` annotations.

## 4. Shared Inputs, Covariate Design, and Frozen Comparator Panel
- **Normalization**: Exact full-library CP10K across all `24,737` RNA genes (`layers['raw']`) prior to selecting top `3,000` expressed shared genes (`AllExpressed`, plus `MarkerExcluded` sensitivity excluding 158 canonical lineage/MT/ribo/HLA/IG genes).
- **Covariate Design**: Exact Theorem 2 donor-level OLS design `~ COVID + Site + Sex + Age_mid` (`D = 96`, `p = 5`, `df = 91`; `Age_mid` = midpoint of `Age_interval`, standardized).
- **Evaluated Methods (all state-anchored methods feed identical frozen Theorem 2 EB-IUT backend; BLAS pinned `1/1/1/1` for deterministic CPU runs)**:
  1. `OpenKit_v2_EB` (frozen `openkit_sc v2.0.0`, anchor recentering On + donor-harmonized multi-cluster OOD `k_ood ≤ 4`)
  2. `OpenKit_v2_1Bin_EB` (same-model spherical OOD pooled into 1 Unknown bin)
  3. `OpenKit_v2_Closed_EB` (same-model closed-world transfer, OOD disabled)
  4. `scANVI_3Way_OpenOOD_EB` (GPU `scvi-tools 1.1.6.post2` reference-to-query surgery + OpenKit multi-cluster OOD)
  5. `scANVI_3Way_Closed_EB` (GPU `scANVI` closed transfer)
  6. `scPoli_3Way_OpenOOD_EB` (GPU `scarches 0.6.1` reference-to-query surgery + OpenKit multi-cluster OOD)
  7. `scAdam_1Bin_3Way_EB` (*NAR* 2026 `scparadise 1.2.0` Transformer + Otsu `UnknownCellDetector` native 1-Bin Unknown)
  8. `scAdam_OpenOOD_3Way_EB` (*NAR* 2026 `scAdam` Unknown cells routed into OpenKit donor-harmonized multi-cluster OOD)
  9. `Harmony_Transfer_3Way_EB` (closed-world Harmony reference transfer)
  10. `Pseudobulk_EB_DE` (whole-cohort covariate-adjusted pseudobulk EB DE)

## 5. Primary Endpoint, Donor-Paired Uncertainty, Biological Decision Audit, and Binding Stopping Rule
- **Primary Endpoint**: Donor-paired `ΔFAR@10%` (`OpenKit_v2_EB` minus comparator; negative favors OpenKit v2.0) on `Pure192ADT_CanonicalGate_12State` (`AllExpressed` and `MarkerExcluded`), estimated with 95% CIs via **21-block Site×Status-stratified delete-group jackknife** (`df = 20`, each block dropping 1 Healthy + 3–4 COVID donors from matched sites; OpenKit v2.0, 1-Bin, Closed, Harmony, and Theorem 2 EB-IUT re-executed from scratch inside every block).
- **Secondary Metrics**: `FAR@20%`, `AURC`, `FDR ≤ 0.05` empirical FAR, Recall, Abstention (`N_Called`, `S_insuff` states), and wall-clock runtime (CPU vs RTX 5090 GPU).
- **Pre-Defined Practical Margin**: `|ΔFAR@10%| ≥ 2.0 pp` defines a practically meaningful attribution gain; `|ΔFAR@10%| < 2.0 pp` defines practical parity.
- **Pre-Defined Concrete Biological Decision Audit (separating protein cell identity from gene attribution)**:
  1. **Unmodeled Platelet Expansion Trap (`Platelet_CD41`)**: Direct donor-level ADT proportion test (`COVID vs Healthy`) + direct within-`Platelet_CD41` donor pseudobulk test on canonical platelet genes (`PPBP`, `PF4`, `NRGN`, `GP9`, `TUBB1`, `ITGA2B`, `TREML1`, `CAVIN2`), auditing which methods avoid false `Within-State DE` calls.
  2. **Unmodeled Erythroid/HSPC Expansion Trap (`RBC_CD235ab` & `HSPC_CD34`)**: Same direct donor proportion + within-state pseudobulk check on canonical erythroid (`HBB`, `HBA1`, `HBA2`, `ALAS2`, `AHSP`) and HSPC (`SPINK2`, `AVP`, `SOX4`, `CD34`, `PRSS57`) genes.
  3. **Genuine Within-State Transcriptional Program (`CD14_Mono` Type-I IFN)**: Direct within-`CD14_Mono` (ADT-gated) donor pseudobulk check on canonical ISGs (`IFI44L`, `ISG15`, `MX1`, `IFIT1`, `IFIT3`, `RSAD2`, `OAS1`, `IFI6`, `SIGLEC1`, `EPSTI1`), verifying preserved within-state recall.
- **Binding Stopping & Reporting Rule**:
  - **Outcome A (`ΔFAR@10% ≤ −2.0 pp` vs strong GPU baselines with 95% CI < 0)**: Feature as headline external proof for *Genome Biology (Methodology)*.
  - **Outcome B (Clear win vs 1-Bin/Closed/Harmony/PB/scAdam + practical parity `|Δ| < 2.0 pp` or CI spanning 0 vs GPU `scANVI OpenOOD` at much faster pure-CPU runtime)**: Report transparently as fast, zero-GPU, conserved diagnostic parity with deep variational surgery for *Genome Biology (Methodology / Software)*.
  - **Outcome C (GPU `scANVI OpenOOD` or `scAdam` beats OpenKit v2.0 by `> 2.0 pp` with 95% CI > 0)**: Report candidly as an applicability boundary without post-hoc model modification; recommend *Genome Biology (Software)* or *Journal of Genetics and Genomics* / *Science China Life Sciences*.
