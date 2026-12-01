# OpenKit (`openkit-sc` v2.0.0) — Reproducibility & Code Archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24688734.svg)](https://doi.org/10.5281/zenodo.24688734)

Official code, frozen software package (`openkit-sc` v2.0.0, MIT license), locked validation protocols, 56 audited supplementary tables, formal claims traceability matrix, compact sufficient-statistics fixtures, and 8-check isolated `/tmp` verification suite accompanying the *Genome Biology* (Method) manuscript:

> *Open-set three-way attribution isolates unidentifiable cell-state contributions and separates composition shifts from covariate-adjusted within-state changes*

- Permanent Zenodo Archival Release (`v2.0.0`): [`https://doi.org/10.5281/zenodo.24688734`](https://doi.org/10.5281/zenodo.24688734) (Concept DOI: `10.5281/zenodo.24688733`)
- Frozen core engine (`transfer.py + inference.py + pipeline.py + baselines.py`): `SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29`
- Claims traceability matrix: `V27_Claims_Traceability_Matrix.tsv` (maps all 9 headline claims to estimands, code locations, result tables, and operating boundaries)
- Locked protocols: `V24_Blinded_External_Protocol_EMTAB10026.md`, `V25_Protocol_Sinsuff_Independent_Validation.md`, and `V26_Protocol_Sinsuff_CorrectedEndpoints_And_AbstainingBaselines.md`
- Exhaustive 40-row 10-system input SHA256 manifest & runtime environment: `results_audited/V24_RuntimeEnvironment_CompleteInputHashes.tsv` (Table S45; distinguishes `Public_Raw_Input` vs `Processed_Analysis_Object`)
- Audited summary TSVs: `results_audited/` (all 56 data tables matching `Supplementary_Tables_S1_to_S56.xlsx` cell-for-cell)
- Bundled real-data & sufficient-statistics fixtures (`data/`):
  1. `V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz` (real human BMMC Fold A, `Omit Myeloid+B`, 3,500 unseen cells)
  2. `V26_Fixture_EMTAB10026_96d_SufficientStats.npz` (exact 96-donor, 214,362-cell 192-ADT donor×state sufficient statistics)
  3. `V26_Fixture_Wilk13d_SufficientStats.npz` (exact 13-donor, 44,721-cell Seq-Well donor×state sufficient statistics)
  4. `V26_Fixture_BMMC_CaseOnly_SufficientStats.npz` (exact 4-combo BMMC `CaseOnly_EmergentState` sufficient statistics for end-to-end OpenKit RNA and exact 134-ADT labels)
- Portable 8-check isolated `/tmp` verification (including standalone Table S56 stress-test recomputation) (ZERO workspace path dependencies!): `bash reproduce_final_independent_verify.sh` (set `OPENKIT_PYTHON=/path/to/python` for a custom venv).
- Standalone v26 `S_insuff` core recomputation command: `python scripts/reproduce_sinsuff_external_validation.py --bundle-dir . --out-dir /tmp/openkit_recomp` (recomputes ALL 4 methods — `2W_Forced`, `2W_DropReNorm`, `2W_Shared2IUT`, `OpenKit_3Way` — across E-MTAB-10026 96d, Wilk 13d, and BMMC CaseOnly_EmergentState and verifies exact numerical parity against Tables S51 & S55).
- Public raw data accessions to regenerate fixtures from scratch: ArrayExpress `E-MTAB-10026` (`haniffa21.processed.h5ad`), GEO `GSE150728`, GEO `GSE194122`, and Hao et al. PBMC 3' reference (`GSE164378`).
