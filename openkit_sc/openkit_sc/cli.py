#!/usr/bin/env python3
"""openkit_sc/cli.py — Command-line interface for OpenKit (`openkit-sc`)."""

from __future__ import annotations

import argparse
import anndata as ad
from . import __version__
from .pipeline import openkit_decompose_anndata


def main():
    ap = argparse.ArgumentParser(
        prog="openkit-sc",
        description=f"OpenKit (openkit-sc v{__version__}): Open-Set Three-Way Attribution & Covariate-Adjusted EB Inference",
    )
    ap.add_argument("--ref-h5ad", required=True, help="Reference AnnData (.h5ad) with raw counts")
    ap.add_argument("--query-h5ad", required=True, help="Query AnnData (.h5ad) with raw counts")
    ap.add_argument("--ref-label-key", required=True, help="Reference obs column for cell states")
    ap.add_argument("--ref-donor-key", required=True, help="Reference obs column for donor ID")
    ap.add_argument("--query-donor-key", required=True, help="Query obs column for donor ID")
    ap.add_argument("--condition-key", required=True, help="Query obs column for biological condition")
    ap.add_argument("--case-value", required=True, help="Case group value inside condition-key")
    ap.add_argument("--covariates", nargs="*", default=None, help="Optional query donor covariates (e.g. age sex site)")
    ap.add_argument("--pair-key", default=None, help="Optional paired donor ID column")
    ap.add_argument("--n-hvgs", type=int, default=1200)
    ap.add_argument("--n-ood-clusters", type=int, default=4)
    ap.add_argument("--disable-ood", action="store_true", help="Run closed-world mode (enable_ood=False; recommended for >92%%-covered references)")
    ap.add_argument("--disable-anchor-recenter", action="store_true", help="Disable query anchor recentering on spherical cosine distance gate (enable_anchor_recenter=False)")
    ap.add_argument("--min-group-prop", type=float, default=0.0, help="Minimum mean arm proportion for S_shared bilateral support (default 0.0; recommended 0.005 for cohorts with >=20 donors/arm)")
    ap.add_argument("--out-tsv", required=True, help="Output gene-level decomposition TSV path")
    ap.add_argument("--out-query-h5ad", default=None, help="Optional annotated query AnnData output path")
    args = ap.parse_args()

    ad_ref = ad.read_h5ad(args.ref_h5ad)
    ad_q = ad.read_h5ad(args.query_h5ad)
    res = openkit_decompose_anndata(
        adata_query=ad_q,
        adata_ref=ad_ref,
        ref_label_key=args.ref_label_key,
        ref_donor_key=args.ref_donor_key,
        query_donor_key=args.query_donor_key,
        condition_key=args.condition_key,
        case_value=args.case_value,
        covariate_keys=args.covariates,
        pair_key=args.pair_key,
        n_hvgs=args.n_hvgs,
        n_ood_clusters=args.n_ood_clusters,
        enable_ood=not args.disable_ood,
        enable_anchor_recenter=not args.disable_anchor_recenter,
        min_group_prop=args.min_group_prop,
    )
    res["gene_table"].to_csv(args.out_tsv, sep="\t", index=False)
    if args.out_query_h5ad:
        ad_q.write_h5ad(args.out_query_h5ad)
    print(
        f"[openkit-sc v{__version__} OK] genes={len(res['gene_table'])} | "
        f"conservation_err={res['max_err']:.2e} | ood_frac={res['frac_ood']:.3f} | "
        f"anchor_recenter={not args.disable_anchor_recenter} | "
        f"min_group_prop={args.min_group_prop} | design={res['design_cols']} -> {args.out_tsv}"
    )


if __name__ == "__main__":
    main()
