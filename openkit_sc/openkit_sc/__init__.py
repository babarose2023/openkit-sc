"""
openkit_sc: OpenKit v2.0 — Platform-Invariant Open-Set Three-Way Kitagawa
Decomposition & Covariate-Adjusted Empirical Bayes Inference for Multi-Donor scRNA-seq.
"""

from .transfer import (
    EPS_CP10K,
    OpenKitTransferModel,
    labels_to_onehot,
    normalize_log1p_cp10k,
    select_hvgs_sparse,
)
from .inference import (
    exact_3way_kitagawa_from_weights,
    covariate_adjusted_3way_eb,
    smyth_empirical_bayes_ols,
    bh_fdr,
    fast_donor_bootstrap_se,
    clopper_pearson_upper,
    calibrate_tie_safe_threshold,
    evaluate_tie_safe_threshold,
    classify_ground_truth_genes_3way,
    get_gene_predictions_and_errors,
    evaluate_tie_safe_risk_coverage,
)
from .pipeline import (
    discover_ood_clusters_group_blind,
    run_openkit_v2,
    pack_3way_eb_method,
    openkit_decompose_anndata,
)

__version__ = "2.1.0"
__all__ = [
    "__version__",
    "EPS_CP10K",
    "OpenKitTransferModel",
    "labels_to_onehot",
    "normalize_log1p_cp10k",
    "select_hvgs_sparse",
    "exact_3way_kitagawa_from_weights",
    "covariate_adjusted_3way_eb",
    "smyth_empirical_bayes_ols",
    "bh_fdr",
    "fast_donor_bootstrap_se",
    "clopper_pearson_upper",
    "calibrate_tie_safe_threshold",
    "evaluate_tie_safe_threshold",
    "classify_ground_truth_genes_3way",
    "get_gene_predictions_and_errors",
    "evaluate_tie_safe_risk_coverage",
    "discover_ood_clusters_group_blind",
    "run_openkit_v2",
    "pack_3way_eb_method",
    "openkit_decompose_anndata",
]
