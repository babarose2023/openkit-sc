# OpenKit v2.0 Independent Three-Way ($S_{\text{insuff}}$) Validation — v26 Protocol Addendum (Corrected Endpoints, Abstaining Two-Way Baselines, Independent Stratified-OLS Truth & Standalone Reproducibility)

- **Protocol Version**: v26-addendum-1.0 (superseding v25 metric bug on `SharedRecall_Cov20` and zero-denominator fill)
- **Frozen OpenKit Core**: `openkit_sc v2.0.0` (`transfer.py` + `inference.py` + `pipeline.py` + `baselines.py`, composite SHA256 = `d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29`) — **ZERO code or threshold changes**.

## 1. Exact Metric & Baseline Corrections Addressed in v26
1. **Pure Within-State Recall (`PureWithin_Rec20` and `PureWithin_WTop20`) Separated from Combined `Power_cov20`**:
   - v25 erroneously assigned `evaluate_tie_safe_risk_coverage()["Power_cov20"]` (whose numerator and denominator pool BOTH `Comp` and `Within` true positives) to `SharedRecall_Cov20`.
   - v26 computes strictly tie-safe **Pure Within-State Recall** (denominator = `N_SharedWithin_GT = sum(true_cls == "Within")` ONLY):
     - `PureWithin_Rec20`: tie-safe recall of true `Within` genes (sign-matched and predicted `Within`) inside the joint top-20% predictions ranked by `conf = where(|β_shift| ≥ |β_within|, score_dom_shift, score_dom_within)`.
     - `PureWithin_WTop20`: tie-safe recall of true `Within` genes (sign-matched) inside the top-20% genes ranked strictly by `score_dom_within` (evaluating within-state prioritization without joint `Comp`-budget displacement).
     - `PureWithin_FDR05`: recall of true `Within` genes at calibrated `fdr_dom_within ≤ 0.05` (explicitly displaying error–recall trade-offs on high-variance single-arm compartments).
     - `Combined_Power_Cov20`: explicitly labeled as `Comp + Within` combined power for transparent traceability to v25.
2. **Strict Zero-Denominator Discipline (`N/E` vs `0.00%`)**:
   - Whenever `N_Unident_GT == 0` (either on the full cohort or inside any jackknife block), `Unident_FC_Cov20`, `Unident_CallRate_FDR05`, and all jackknife deltas/CIs are stored as `NaN` (`N/E (0 pos)` in tables and figures) — NEVER imputed to `0.00 [0.00, 0.00]`.
3. **Two Abstention-Capable Two-Way Baselines Added Alongside Forced Two-Way (Identical `t_dom` Scoring Transform Across All Four Methods)**:
   - `2W_Forced`: classical Kitagawa two-way decomposition (`min_cells=0, min_donors=0, min_donor_w=0`) with identical Smyth EB-IUT backend.
   - `2W_DropReNorm` (Abstention-Capable Two-Way Baseline A): drops cells in $S_{\text{insuff}}$ states (abstaining on unsupported states), renormalizes donor proportions over $S_{\text{shared}}$, and fits classical 2-way Kitagawa + identical Smyth EB-IUT (breaks total-tissue conservation).
   - `2W_Shared2IUT` (Abstention-Capable Two-Way Baseline B): retains un-renormalized total-tissue proportions on $S_{\text{shared}}$, masks $S_{\text{insuff}}$ out of `Y_shift`/`Y_within`, and tests 2-term dominance $|\beta_{\text{within}}| > |\beta_{\text{shift}}|$ without incorporating `Y_unident` inside Berger's IUT.
   - `OpenKit_3Way`: frozen Theorem 2 three-way exact conservation + 3-term Berger IUT ($|\beta_{\text{within}}| > \max(|\beta_{\text{shift}}|, |\beta_{\text{unident}}|)$).
4. **Independent Non-Circular Stratified-OLS Attribution Truth (Zero OpenKit 3-Way Formula)**:
   - Independently fits covariate-adjusted per-state donor-level OLS (`log2(mu_{d,k,g} + 1) ~ cond + covariates`) inside every bilaterally supported state $k \in S_{\text{shared}}$ (`wsum >= 2.0`), with BH-FDR control per state:
     - `Indep_Within`: expressed genes passing `min_fdr_shared ≤ 0.05` & `|β_OLS| ≥ 0.35` in at least one shared state (not single-arm-restricted).
     - `Indep_SingleArm_Only`: expressed genes enriched `≥ 3×` in $S_{\text{insuff}}$ (`mean_single ≥ 0.5`) with zero shared-state BH-FDR ≤ 0.10 DE (`min_fdr_shared > 0.10`).
5. **Cross-Cohort Scope (BMMC 134-ADT + E-MTAB-10026 192-ADT + Wilk Seq-Well) & Standalone `/tmp` Reproducibility**:
   - Evaluates all four methods across BMMC `CaseOnly_EmergentState` (both end-to-end `OpenKit_RNA` transfer and exact `134-ADT` labels), E-MTAB-10026 Tier A (natural zero-deletion `CD169hi`, `CD169hi_Strict`, `Clinical_FullClustering`) and Tier B (controlled pure-antibody `Platelet_CD41`, `Plasmablast`, `RBC_CD235ab`, `CD14_Mono`, both `0-Healthy` and `1-Healthy`), and Wilk natural zero-deletion `Activated Granulocyte`.
   - Exports compact SHA256-verified donor×state sufficient-statistics fixtures (`reproducibility_final/data/V26_*_SufficientStats.npz`) so `reproducibility_final/reproduce_final_independent_verify.sh` independently reconstructs all core v26 comparisons inside an isolated `/tmp` directory with zero workspace path dependencies.
