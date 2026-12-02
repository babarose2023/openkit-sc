# OpenKit (`openkit-sc`) — Reproducibility & Code Archive

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24688733.svg)](https://doi.org/10.5281/zenodo.24688733)

Official code, Python package (`openkit-sc`, MIT license), locked validation protocols, 58 audited supplementary tables (S1–S58), formal claims traceability matrix, compact sufficient-statistics fixtures, and 8-check standalone verification suite accompanying the *Genome Biology* (Method) manuscript:

> *Open-set three-way attribution isolates unidentifiable cell-state contributions and separates composition shifts from covariate-adjusted within-state changes*

- Core engine (`transfer.py + inference.py + pipeline.py + baselines.py`): `SHA256 = 72ee18e48da53d7c2732797e8fe6e027bc00af86036887831af8d693de601113` (includes `enable_ood`, `min_group_prop`, `donor_weights`, and zero-call `NaN` tie-safe evaluation; Zenodo Concept DOI `https://doi.org/10.5281/zenodo.24688733`)
- Claims traceability matrix: `V27_Claims_Traceability_Matrix.tsv`
- Locked protocols: `V24_Blinded_External_Protocol_EMTAB10026.md`, `V25_Protocol_Sinsuff_Independent_Validation.md`, and `V26_Protocol_Sinsuff_CorrectedEndpoints_And_AbstainingBaselines.md`
- Exhaustive runtime environment, five-design Theorem 2 conservation checks, and 10-cohort input SHA256 manifest: `results_audited/V24_RuntimeEnvironment_CompleteInputHashes.tsv` (Table S45) and `results_audited/V29_Theorem2_Conservation_5Designs.tsv`
- Audited summary TSVs: `results_audited/` (all 58 data tables matching `Additional_file_2_Supplementary_Tables_S1_to_S58.xlsx`, including `S57` `min_group_prop` RNA rescue & multi-cohort specificity sweep and `S58` Donor-WLS + De Novo Harmony/Leiden `StratLog2EB` vs Theorem 2 audit)
- Bundled real-data & sufficient-statistics fixtures (`data/`):
  1. `V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz` (real human BMMC Fold A, `Omit Myeloid+B`, 3,500 unseen cells)
  2. `V26_Fixture_EMTAB10026_96d_SufficientStats.npz` (exact 96-donor, 214,362-cell 192-ADT donor×state sufficient statistics)
  3. `V26_Fixture_Wilk13d_SufficientStats.npz` (exact 13-donor, 44,721-cell Seq-Well donor×state sufficient statistics)
  4. `V26_Fixture_BMMC_CaseOnly_SufficientStats.npz` (exact 4-combo BMMC `CaseOnly_EmergentState` sufficient statistics)
- Portable 8-check standalone verification (zero external workspace path dependencies): `bash reproduce_final_independent_verify.sh` (set `OPENKIT_PYTHON=/path/to/python` for a custom venv).
- Standalone `S_insuff` core recomputation command: `python scripts/reproduce_sinsuff_external_validation.py --bundle-dir . --out-dir /tmp/openkit_recomp`.
- Public raw data accessions: ArrayExpress `E-MTAB-10026` (`haniffa21.processed.h5ad`), GEO `GSE150728`, GEO `GSE194122`, and Hao et al. PBMC 3' reference (`GSE164378`).
