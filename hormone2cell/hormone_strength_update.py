"""HPC hormone strength for pseudobulk-like groups (metacell / donor pseudobulk) where the
specificity / coverage adjustment is decided at the CELL TYPE level.

Why: hormone_strength(adjustment=True) judges specificity (tau) and coverage on the hormone x group
matrix of the first pass. With hundreds of metacells / donor pseudobulks per tissue, a cell type with
many groups dominates coverage and many groups lower tau, so the same hormone may be adjusted at one
level and not at another.

[UPDATE] summary of what is new (everything else is the original hormone_strength logic):
  1. first pass per group                       -> calculate_hormone_strength (unchanged)
  2. decision per CELL TYPE (celltype_adjustment_table):
       cell type strength = mean strength over its groups (undetected group = 0)
       tau                = fTau over cell types;      by_specificity: 0 < tau < specificity_threshold
       coverage           = fraction of cell types in which the hormone is detected in >= min_frac_detected
                            of the cell type's groups; by_coverage:    coverage >= coverage_threshold
  3. adjusted hormones are re-scored per group with the strict thresholds and replace the first-pass rows
     (replace_adjusted_rows), then the usual post-processing (families -> *_all, mature hormone needs pro-hormone).
Run one tissue and one assay (suspension type) at a time.
With group_celltype=None every group is its own cell type, which reproduces hormone_strength(adjustment=True).
"""
from __future__ import annotations
from typing import Optional

import pandas as pd

from . import utils as hu

# same dictionaries as in hormone_strength (copied: they are inline there)
HORMONE_MEMBER_TO_ALL = {
    "activin_a": "activins_all", "activin_ab": "activins_all", "activin_b": "activins_all", "activin_e": "activins_all",
    "adm": "adm_all", "adm2": "adm_all",
    "cgrp_alpha": "cgrp_all", "cgrp_beta": "cgrp_all",
    "csh1": "csh_all", "csh2": "csh_all",
    "endothelin_1": "endothelins_all", "endothelin_2": "endothelins_all", "endothelin_3": "endothelins_all",
    "inhibin_a": "inhibin_all", "inhibin_b": "inhibin_all",
    "anp": "natriuretic_peptides_all", "bnp": "natriuretic_peptides_all", "cnp": "natriuretic_peptides_all",
    "prokineticin_1": "prokineticin_all", "prokineticin_2": "prokineticin_all",
    "relaxin__relaxin_2": "relaxin_like_all", "relaxin_like__relaxin_1": "relaxin_like_all",
    "relaxin_like__relaxin_3": "relaxin_like_all", "relaxin-like__insl3": "relaxin_like_all",
    "relaxin-like__insl4": "relaxin_like_all", "relaxin-like__insl5": "relaxin_like_all",
    "relaxin-like__insl6": "relaxin_like_all",
    "urocortin_1": "urocortins_all", "urocortin_2": "urocortins_all", "urocortin_3": "urocortins_all",
}
HORMONE_TO_PROHORMONE = {
    "amylin_iapp": "pro_amylin_iapp", "avp": "pro_avp", "cart": "pro_cart", "cck": "pro_cck",
    "dynorphin": "pro_dynorphin", "enkephalin": "pro_enkephalin", "gastrin": "pro_gastrin",
    "ghrelin_acylated": "pro_ghrelin", "gip": "pro_gip", "glucagon": "pro_glucagon", "insulin": "pro_insulin",
    "neuropeptide_y": "pro_npy", "somatostatin": "pro_somatostatin", "trh": "pro_trh",
    "acth": "pomc", "pomc_acth_1_17": "pomc", "pomc_aMSH": "pomc", "pomc_beta_endorphin": "pomc",
    "pomc_bMSH": "pomc", "pomc_gMSH": "pomc", "crh": "pro_crh", "glp1": "pro_glucagon", "glp2": "pro_glucagon",
}


def celltype_adjustment_table(
    hormone_wide: pd.DataFrame,
    group_celltype: pd.Series,
    specificity_threshold: float = 0.8,
    coverage_threshold: float = 0.5,
    min_frac_detected: float = 0.25,
    group_evaluable: Optional[pd.Series] = None,
) -> pd.DataFrame:
    """[UPDATE] Decide, per hormone, whether to adjust - using cell types instead of groups.

    hormone_wide    : hormone x group first-pass strengths
    group_celltype  : Series group -> cell type, for ALL groups of the assay (also groups without signal)
    group_evaluable : bool Series group -> enough cells to be scored; a cell type that has evaluable
                      groups uses only those (a 3-cell pseudobulk is not "negative", it can never be called)
    """
    if group_evaluable is not None:
        has_evaluable = group_evaluable.groupby(group_celltype).transform("any")
        group_celltype = group_celltype[group_evaluable | ~has_evaluable]
    wide = hormone_wide.reindex(columns=group_celltype.index, fill_value=0)   # groups without signal = 0
    ct = group_celltype.values
    ct_mean = wide.T.groupby(ct).mean().T                 # hormone x cell type: mean strength
    ct_frac = (wide > 0).T.groupby(ct).mean().T           # hormone x cell type: fraction of groups detected
    # tau only over cell types that have a group in the first-pass matrix
    in_matrix = group_celltype[group_celltype.index.isin(hormone_wide.columns)].unique()

    # a hormone can have several rows (several definitions): tau over all its rows, coverage from its best row
    by_hormone = ct_mean.groupby(level=0, sort=False)
    out = pd.DataFrame({
        "tau": by_hormone.apply(lambda m: hu.fTau(m[in_matrix].values.ravel())).astype(float),
        "n_celltypes": ct_mean.shape[1],
        "n_celltypes_detected": (ct_frac >= min_frac_detected).sum(axis=1).groupby(level=0, sort=False).max(),
    })
    out["coverage"] = out["n_celltypes_detected"] / out["n_celltypes"]
    out["by_specificity"] = (out["tau"] > 0) & (out["tau"] < specificity_threshold)   # NaN -> False
    out["by_coverage"] = out["coverage"] >= coverage_threshold
    out.index.name = "Hormone"
    return out


def _postprocess(long: pd.DataFrame, celltype_column: str) -> pd.DataFrame:
    """Post-processing of hormone_strength after an adjustment (same order of operations)."""
    long = long[long["Strength"] > 0]
    # hormone family members -> *_all
    family = long[long["Hormone"].isin(HORMONE_MEMBER_TO_ALL)].assign(
        Hormone=lambda d: d["Hormone"].map(HORMONE_MEMBER_TO_ALL))
    long = pd.concat([family, long[~long["Hormone"].isin(HORMONE_MEMBER_TO_ALL.values())]]).drop_duplicates()
    long = long.sort_values("Strength", ascending=False).drop_duplicates(["Hormone", celltype_column])

    # mature hormone is kept only in groups where its pro-hormone is detected (if the pro-hormone is detected at all)
    pro_groups = {p: set(long.loc[long["Hormone"] == p, celltype_column]) for p in set(HORMONE_TO_PROHORMONE.values())}
    mature = long[long["Hormone"].isin(HORMONE_TO_PROHORMONE)]
    keep = [not pro_groups[HORMONE_TO_PROHORMONE[h]] or g in pro_groups[HORMONE_TO_PROHORMONE[h]]
            for h, g in zip(mature["Hormone"], mature[celltype_column])]
    other = long[~long["Hormone"].isin(HORMONE_TO_PROHORMONE)]
    return pd.concat([mature[keep], other], ignore_index=True).drop_duplicates()


def hormone_strength_celltype_adjusted(
    ave_all: pd.DataFrame,
    geneset_definition: pd.DataFrame,
    group_celltype: Optional[pd.Series] = None,
    celltype_column: str = "Celltype_tissue",
    tissue_col: str = "Tissue",
    assay: Optional[str] = None,
    include_cols=tuple(f"hpc_include{i}" for i in range(1, 9)),
    exclude_cols=("hpc_exclude1", "hpc_exclude2"),
    thresh_expr_low=0.01, thresh_pct=5,
    specificity_threshold=0.8, coverage_threshold=0.5,
    thresh_included_initial=0.1, thresh_excluded_initial=0.15,
    thresh_included_adjusted=0.5, thresh_excluded_adjusted=0.15,
    use_precomputed: Optional[str] = None,
    max_expression_file="gene_max_expression.csv",
    replace_specificity: bool = False,
    min_frac_detected: float = 0.25,    # [UPDATE] a cell type is "detected" if >= this fraction of its groups is
    min_cells_evaluable: int = 10,      # [UPDATE] groups with fewer cells are ignored when deciding (never scored)
):
    """Drop-in for hormone_strength(adjustment=True) for ONE tissue and ONE assay, with the adjustment
    decided on cell type mean strengths.

    group_celltype : Series group (value of `celltype_column`) -> cell type; None = each group is a cell type.
    replace_specificity : as in hormone_strength, only coverage hormones are replaced (specificity hormones are
                    flagged only); True also replaces the specificity ones.
    Returns (result, adjustment_table); the table has tau, coverage, by_specificity, by_coverage, adjusted.
    """
    if assay and "suspension_type" in ave_all:
        ave_all = ave_all[ave_all["suspension_type"] == assay]
    assert ave_all[tissue_col].nunique() == 1, "run one tissue at a time"
    tissue = ave_all[tissue_col].iloc[0]
    include_cols, exclude_cols = list(include_cols), list(exclude_cols)
    common = dict(include_cols=include_cols, exclude_cols=exclude_cols, thresh_expr_low=thresh_expr_low,
                  thresh_pct=thresh_pct, celltype_column=celltype_column, use_precomputed=use_precomputed)
    annotate = lambda long: hu.annotate_hormone_long(long, geneset_definition, celltype_column=celltype_column, assay=assay)

    # I. first pass, per group (unchanged)
    hormones = geneset_definition["hormone_short"].dropna().unique().tolist()
    inc, exc = hu.collect_hormone_genes(geneset_definition, hormones, include_cols, exclude_cols)
    wide = hu.calculate_hormone_strength(ave_all, geneset_definition, all_included_genes=inc, all_excluded_genes=exc,
                                         thresh_included=thresh_included_initial, thresh_excluded=thresh_excluded_initial,
                                         max_expression_file=max_expression_file, **common)
    if wide is None or wide.empty:
        return pd.DataFrame(), pd.DataFrame()

    # II. [UPDATE] which hormones to adjust: decided on cell types
    groups = ave_all[celltype_column].drop_duplicates()
    if group_celltype is None:
        group_celltype = pd.Series(groups.values, index=groups.values)
    group_celltype = group_celltype.reindex(groups.values)
    assert group_celltype.notna().all(), "group_celltype is missing groups of ave_all"
    evaluable = ave_all.groupby(celltype_column)["TotalCellNumber"].max().reindex(group_celltype.index) >= min_cells_evaluable
    table = celltype_adjustment_table(wide, group_celltype, specificity_threshold, coverage_threshold,
                                      min_frac_detected, evaluable)
    table["adjusted"] = table["by_coverage"] | (table["by_specificity"] & replace_specificity)

    long = hu.reshape_hormone_wide(wide, celltype_column=celltype_column, tissue_col=tissue_col)
    if not (table["by_specificity"].any() or table["by_coverage"].any()):
        return annotate(long), table      # nothing flagged: first pass as is, like hormone_strength

    # III. re-score the adjusted hormones per group (strict thresholds) and replace their rows
    adjust = table.index[table["adjusted"]].tolist()
    if adjust:
        sub = geneset_definition[geneset_definition["hormone_short"].isin(adjust)]
        inc_a, exc_a = hu.collect_hormone_genes(geneset_definition, adjust, include_cols, exclude_cols)
        wide_adj = hu.calculate_hormone_strength(ave_all, sub, all_included_genes=inc_a, all_excluded_genes=exc_a,
                                                 thresh_included=thresh_included_adjusted,
                                                 thresh_excluded=thresh_excluded_adjusted,
                                                 max_expression_file="Adjustment_" + max_expression_file, **common)
        long_adj = hu.reshape_hormone_wide(wide_adj, celltype_column=celltype_column, tissue_col=tissue_col)
        long = hu.replace_adjusted_rows(long, long_adj, {h: [tissue] for h in adjust}, tissue_col=tissue_col)
    return annotate(_postprocess(long, celltype_column)), table
