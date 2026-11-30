# OpenKit (`openkit-sc` v2.0.0)

**Open-Set Three-Way Attribution Isolating Unidentifiable Cell-State Contributions and Separating Composition Shifts from Covariate-Adjusted Within-State Changes.**

## Key Capabilities
1. **Dataset-Standardized Multi-Head Open-Set Reference Transfer (`OpenKitTransferModel`)**:
   - LODO temperature-calibrated 5-head ensemble (4/5 dataset-standardized heads).
   - Anchor-recentered spherical cosine OOD gate + ensemble posterior confidence gate (zero cell deletion; curbs cross-platform Euclidean PCA distance-gate saturation).
   - Strictly group-blind, donor-only Harmony multi-cluster OOD discovery (zero disease-label leakage).
2. **Theorem 1 — Exact Three-Way Identifiability-Aware Kitagawa Identity**:
   - $L_{\mathrm{total}}(g) \equiv L_{\mathrm{shift}}^{\mathrm{shared}}(g) + L_{\mathrm{within}}^{\mathrm{shared}}(g) + L_{\mathrm{unident}}^{\mathrm{single}}(g)$ to machine precision ($\le 10^{-14}$), zero cell deletion.
3. **Theorem 2 — Covariate-Adjusted Exact Donor-Level Three-Way Decomposition & Smyth Empirical Bayes IUT Inference**:
   - Group-blind donor-level additive decomposition $Y_d^{\mathrm{total}}(g) \equiv Y_d^{\mathrm{shift}}(g) + Y_d^{\mathrm{within}}(g) + Y_d^{\mathrm{unident}}(g)$ preserving exact conservation under arbitrary OLS covariate design matrices (`~ condition + age + sex + site`).
   - Smyth (2004) Empirical Bayes moderated-$t$ $p$-values and Benjamini-Hochberg FDR for Total, Composition Shift, Within-State DE, and Unidentifiable terms.
   - Berger (1982) two-sided Intersection-Union Test (IUT) yielding finite-sample calibrated $p$-values and FDR for mechanism dominance (`Comp` vs `Within` vs `Unident`).

## Quick Start (`AnnData`-Native API)
```python
import scanpy as sc
from openkit_sc import openkit_decompose_anndata

adata_ref = sc.read_h5ad("reference.h5ad")
adata_q = sc.read_h5ad("query_cohort.h5ad")

res = openkit_decompose_anndata(
    adata_query=adata_q,
    adata_ref=adata_ref,
    ref_label_key="cell_type",
    ref_donor_key="donor_id",
    query_donor_key="donor_id",
    condition_key="disease",
    case_value="COVID-19",
    covariate_keys=["age", "sex", "site"],
)
print(res["gene_table"].head())
```
