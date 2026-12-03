from __future__ import annotations
from .data import load_hormone_file
import os
import gc
import warnings
from typing import List

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy.sparse import csr_matrix


def get_exp_percentage(
    sub: AnnData,
    gene_ids: List[str],
    clusteruse: str
) -> pd.DataFrame:
    """
    Calculate, for each cluster (cell type), the average expression of each gene,
    the number of expressing cells, and the percentage of expressing cells.
    Efficiently operates on sparse matrices to avoid expensive DataFrame conversions.

    Parameters
    ----------
    sub : AnnData
        AnnData object containing the expression matrix `X` and cell metadata `obs`.
    gene_ids : List[str]
        List of gene IDs corresponding to `sub.var.index`.
    clusteruse : str
        The column name in `sub.obs` used to group cells into clusters.

    Returns
    -------
    result_df : pd.DataFrame
        A DataFrame summarizing average expression, expressed cell counts, 
        total cell counts, and expression percentage per cluster and gene.
    """
    # Ensure sub.X is a CSR sparse matrix
    obs_matrix = sub.X if isinstance(sub.X, csr_matrix) else sub.X.tocsr()
    
    # Extract cluster labels
    cluster_labels = sub.obs[clusteruse].values
    unique_clusters = np.unique(cluster_labels)
    
    # Initialize result containers
    average_obs_list = []      # Stores mean expression values
    expressed_cell_list = []   # Stores counts of expressing cells (> 0)
    total_cell_list = []       # Stores total cell counts per cluster

    # Iterate through each cluster and compute statistics
    for cluster in unique_clusters:
        mask = cluster_labels == cluster       # Boolean mask for current cluster
        cluster_matrix = obs_matrix[mask]      # Subset sparse matrix rows

        # 1. Compute mean expression
        cluster_mean = cluster_matrix.mean(axis=0)
        average_obs_list.append(np.array(cluster_mean).flatten())

        # 2. Count cells with expression > 0
        cluster_expressed = (cluster_matrix > 0).sum(axis=0)
        expressed_cell_list.append(np.array(cluster_expressed).flatten())

        # 3. Get total number of cells in this cluster
        total_cells = cluster_matrix.shape[0]
        total_cell_list.append(total_cells)
    
    # Convert results into DataFrames
    average_obs_df = pd.DataFrame(np.vstack(average_obs_list), columns=gene_ids, index=unique_clusters)
    expressed_cell_df = pd.DataFrame(np.vstack(expressed_cell_list), columns=gene_ids, index=unique_clusters)
    total_cell_df = pd.DataFrame(total_cell_list, columns=['TotalCellNumber'], index=unique_clusters)
    
    # Reshape to long format
    average_obs_melt = average_obs_df.reset_index().melt(id_vars='index', var_name='Gene', value_name='Expression')
    average_obs_melt.rename(columns={'index': clusteruse}, inplace=True)
    
    expressed_cell_melt = expressed_cell_df.reset_index().melt(id_vars='index', var_name='Gene', value_name='ExpressedCellNumber')
    expressed_cell_melt.rename(columns={'index': clusteruse}, inplace=True)
    
    # Merge all results
    result_df = pd.merge(average_obs_melt, expressed_cell_melt, on=[clusteruse, 'Gene'])
    result_df = pd.merge(result_df, total_cell_df, left_on=clusteruse, right_index=True)
    
    # Compute percentage of expressing cells
    result_df['Percentage'] = (result_df['ExpressedCellNumber'] / result_df['TotalCellNumber']) * 100
    
    return result_df



# Define a function to scale values in column A to the range 0-1, similar with scanpy function
# def scale_within_group(x):
#     """Scale values between 0 and 1 within a group."""
#     return (x - x.min()) / (x.max() - x.min()) if x.max() != x.min() else x

# calculate the mean expression and pct of each gene in each cell type.
import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData


# calculate the mean expression and pct of each gene in each cell type.
def get_result_df(sub: AnnData, celltype_col: str, tissue_col: str) -> pd.DataFrame:
    """
    Calculate average gene expression and percentage per cell type, supporting multiple tissues.

    Parameters
    ----------
    sub : AnnData
        AnnData object containing expression matrix `X`, var (genes), and obs (cell metadata).
    celltype_col : str
        Column in `obs` that defines cell types (will be converted to categorical).
    tissue_col : str
        Column in `obs` that indicates tissue identity.

    Returns
    -------
    pd.DataFrame
        Aggregated expression statistics per (tissue, cell type, gene).
    """
    # 1) Filter out genes expressed in fewer than 3 cells
    sc.pp.filter_genes(sub, min_cells=3)

    # 2) Prepare gene IDs and cell type categories
    gene_ids = list(sub.var.index.values)
    sub.obs[celltype_col] = sub.obs[celltype_col].astype("category")

    # 3) Core stats from your existing helper
    result_df = get_exp_percentage(sub, gene_ids, clusteruse=celltype_col)

    # 4) Attach tissue per cell type via a de-duplicated mapping from obs
    tissue_map = sub.obs[[celltype_col, tissue_col]].drop_duplicates(celltype_col)
    result_df = result_df.merge(tissue_map, on=celltype_col, how="left")

    # 5) Standardize column names (only if needed)
    # If your get_exp_percentage already returns 'Percentage', this is unnecessary.
    result_df.columns = result_df.columns.str.replace("percentage", "Percentage", regex=False)

    # 6) Reorder/select columns (keep only those that exist)
    keep_cols = [
        tissue_col,                      # dynamic tissue column
        celltype_col,                    # dynamic celltype column
        "Gene",
        "ExpressedCellNumber",
        "TotalCellNumber",
        "Percentage",
        "Expression",
    ]
    result_df = result_df[[c for c in keep_cols if c in result_df.columns]]

    # 7) Log-transform average expression
    result_df["logExpression"] = np.log1p(result_df["Expression"])

    # Optional: a concise status message
    print(f"Tissues in input: {sub.obs[tissue_col].unique().tolist()} — average calculation done.")

    return result_df


# ## list the files and sort by file size
# def get_sorted_file_names(folder_path):
#     files = [f for f in os.listdir(folder_path) if os.path.isfile(os.path.join(folder_path, f))]
#     files_sorted = sorted(files, key=lambda f: os.path.getsize(os.path.join(folder_path, f)), reverse=False)
#     return files_sorted


def _ensure_csr_x(adata: AnnData) -> AnnData:
    """Ensure that `adata.X` is a CSR sparse matrix for efficient operations."""
    if isinstance(adata.X, csr_matrix):
        return adata
    adata = adata.copy()
    adata.X = adata.X.tocsr()
    return adata


def _map_celltype_tissue_to_cluster(sub: AnnData, celltype_tissue_col: str) -> AnnData:
    """
    Create a new integer-encoded `Cluster` column based on `Celltype_tissue`.

    Uses pandas.Categorical codes (0..K-1) to represent unique categories.
    """
    sub = sub.copy()
    cats = pd.Categorical(sub.obs[celltype_tissue_col])
    sub.obs["Cluster"] = pd.Index(cats.codes, dtype="int64")
    return sub


def check_count_data(adata: AnnData) -> AnnData:
    """
    Check whether adata.X or adata.raw.X contains raw counts.
    Rules:
      - If max(adata.X.data) > 100 -> return a copy of adata
      - Else, if adata.raw exists and max(adata.raw.X.data) > 100 -> return adata.raw.to_adata()
      - Else -> print message in English and raise ValueError
    """
    # 1. Check adata.X (assumed sparse matrix)
    max_x = adata.X.data.max() if adata.X.data.size > 0 else 0.0
    if max_x > 100:
        return adata

    # 2. Check adata.raw if available
    if adata.raw is not None:
        max_raw = adata.raw.X.data.max() if adata.raw.X.data.size > 0 else 0.0
        if max_raw > 100:
            return adata.raw.to_adata()

    # 3. Neither X nor raw look like raw counts
    msg = (
        "Neither adata.X nor adata.raw.X seems to contain raw counts. "
        "Hormone2cell requires raw counts as input to compute celltype-level average expression."
    )
    print(msg)
    raise ValueError(msg)


# =====================================================================
# [UPDATE] Everything below this line is new / rewritten.
# Everything above (get_exp_percentage, get_result_df, check_count_data, ...)
# is unchanged from aveExp.py, kept for backward compatibility.
# =====================================================================
from sklearn.neighbors import NearestNeighbors
from scipy.sparse import coo_matrix

MODES = ("average", "pseudobulk", "metacell")


# ---------- [UPDATE] metacell helpers (adapted from A_prepare_scenic_readable_v2.py) ----------
def _get_embedding(adata: AnnData, key: str | None, seed: int) -> np.ndarray:
    """Use obsm[key] if present, otherwise PCA on log1p(HVGs). Only used to find similar cells."""
    if key and key in adata.obsm:
        return np.asarray(adata.obsm[key], dtype=np.float32)
    print(f"obsm['{key}'] not found; computing PCA for metacell assignment.")
    tmp = adata.copy()                      # adata is already normalize_total'ed here
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=min(2000, tmp.n_vars))
    tmp = tmp[:, tmp.var["highly_variable"]].copy()
    sc.tl.pca(tmp, n_comps=min(50, tmp.n_obs - 1, tmp.n_vars - 1), random_state=seed)
    return np.asarray(tmp.obsm["X_pca"], dtype=np.float32)


def _choose_sizes(n: int, min_size: int) -> list[int]:
    """Split n cells into k = n // min_size near-equal metacells (each >= min_size, < 2*min_size)."""
    k = n // min_size
    if k == 0:
        return []                           # too few cells: stratum is dropped
    base, extra = divmod(n, k)
    return [base + (i < extra) for i in range(k)]


def _make_groups(emb: np.ndarray, sizes: list[int], seed: int) -> list[np.ndarray]:
    """Greedy: pick a random unassigned seed cell, take its nearest unassigned neighbours."""
    n = len(emb)
    rng = np.random.default_rng(seed)
    neighbors = NearestNeighbors(n_neighbors=min(n, 80)).fit(emb).kneighbors(emb, return_distance=False)
    free, order, cursor, groups = np.ones(n, dtype=bool), rng.permutation(n), 0, []
    for size in sizes:
        while not free[order[cursor]]:
            cursor += 1
        center = order[cursor]
        chosen = neighbors[center][free[neighbors[center]]][:size]
        if len(chosen) < size:              # neighbourhood exhausted: fall back to all free cells
            rest = np.flatnonzero(free)
            d2 = ((emb[rest] - emb[center]) ** 2).sum(axis=1)
            chosen = rest[np.argsort(d2)[:size]]
        free[chosen] = False
        groups.append(chosen)
    return groups


def assign_metacells(
    adata: AnnData,
    strata_cols: list[str],
    embedding_key: str | None = "X_scVI",
    min_size: int = 10,
    seed: int = 42,
) -> pd.Series:
    """Return a per-cell metacell id (NaN for cells in strata too small to form one).

    Cells are only grouped *within* a stratum (tissue x celltype x sc_sn [x donor]),
    so a metacell never mixes tissues / cell types / assays / donors.
    """
    emb = _get_embedding(adata, embedding_key, seed)
    labels = np.full(adata.n_obs, None, dtype=object)
    n_mc, n_drop_strata, n_drop_cells = 0, 0, 0
    strata = adata.obs.groupby(strata_cols, observed=True).indices
    for i, pos in enumerate(strata.values()):
        pos = np.asarray(pos)
        sizes = _choose_sizes(len(pos), min_size)
        if not sizes:                       # stratum smaller than min_size
            n_drop_strata += 1
            n_drop_cells += len(pos)
            continue
        for local in _make_groups(emb[pos], sizes, seed + i):
            labels[pos[local]] = f"metacell_{n_mc:06d}"
            n_mc += 1
    # [UPDATE] explicit report of what was lost
    print(f"Metacells: {n_mc} created (min size {min_size}) from {len(strata) - n_drop_strata} / {len(strata)} strata.")
    print(f"Metacells: dropped {n_drop_strata} strata ({', '.join(strata_cols)}) with < {min_size} cells, "
          f"i.e. {n_drop_cells} / {adata.n_obs} cells ({n_drop_cells / adata.n_obs:.1%}).")
    return pd.Series(labels, index=adata.obs_names)


# ---------- [UPDATE] one generic summariser replacing get_result_df's per-cluster loop ----------
def _group_summary(adata: AnnData, keys: list[str]) -> pd.DataFrame:
    """Mean expression / #expressing cells / #cells for every gene in every group defined by `keys`.

    One sparse matrix product (groups x cells) @ (cells x genes), so it is fast for any
    number of groups (cell types, donors or metacells).
    """
    obs = adata.obs[keys]
    codes = obs.groupby(keys, observed=True).ngroup().to_numpy()     # -1 = cell with NaN key
    valid = codes >= 0
    n_groups = codes.max() + 1
    # indicator matrix: G[g, c] = 1 if cell c belongs to group g
    G = coo_matrix((np.ones(valid.sum(), dtype=np.float32), (codes[valid], np.flatnonzero(valid))),
                   shape=(n_groups, adata.n_obs)).tocsr()
    X = adata.X.tocsr()
    n_cells = np.asarray(G.sum(axis=1)).ravel()
    total = (G @ X).toarray()
    n_expr = (G @ (X > 0).astype(np.float32)).toarray()

    # group labels in the same (sorted) order as ngroup
    meta = obs.groupby(keys, observed=True).size().index.to_frame(index=False)
    n_genes = adata.n_vars
    out = meta.loc[meta.index.repeat(n_genes)].reset_index(drop=True)
    out["Gene"] = np.tile(adata.var_names.to_numpy(), n_groups)
    out["ExpressedCellNumber"] = n_expr.ravel().astype(int)
    out["TotalCellNumber"] = np.repeat(n_cells, n_genes).astype(int)
    out["Percentage"] = out["ExpressedCellNumber"] / out["TotalCellNumber"] * 100
    out["Expression"] = (total / n_cells[:, None]).ravel()
    out["logExpression"] = np.log1p(out["Expression"])
    return out


def preprocess_adata(
    adata: AnnData,
    sc_sn_col: str = "suspension_type",
    celltype_col: str = "Celltype",
    tissue_col: str = "Tissue",
    donor_id_col: str | None = None,
) -> AnnData:
    """[UPDATE] The expensive, mode-independent part, so it can be done ONCE per dataset:
    check raw counts, add Celltype_tissue / Cluster, drop cells with < 100 genes, normalize to 1e4.

    Pass the result to compute_aveExp_by_category(..., prepared=True) for each mode.
    Returns a new AnnData (all genes); the input is not modified.
    """
    adata = _ensure_csr_x(check_count_data(adata)).copy()
    # [FIX] NaN in a grouping column used to crash _group_summary (empty "nan" group) or be dropped
    # silently; cast to str so NaN becomes an explicit "nan" group.
    for col in (sc_sn_col, tissue_col, celltype_col, donor_id_col):
        if col is None:
            continue
        n_nan = int(adata.obs[col].isna().sum())
        if n_nan:                           # tell the user NaN cells are kept as their own group
            warnings.warn(f"'{col}' has {n_nan} / {adata.n_obs} cells with NaN; "
                          f"they are kept as an explicit \"nan\" group.", UserWarning)
        adata.obs[col] = adata.obs[col].astype(str)
    # Cluster / Celltype_tissue are functions of tissue+celltype, kept as output columns for backward compatibility
    adata.obs["Celltype_tissue"] = adata.obs[tissue_col] + "____" + adata.obs[celltype_col]
    adata.obs["Cluster"] = pd.Categorical(adata.obs["Celltype_tissue"]).codes.astype("int64")
    # QC and normalization must run before subsetting genes.
    sc.pp.filter_cells(adata, min_genes=100)
    sc.pp.normalize_total(adata, target_sum=10000)
    return adata


def compute_aveExp_by_category(
    adata: AnnData,
    sc_sn_col: str = "suspension_type",
    celltype_col: str = "Celltype",
    tissue_col: str = "Tissue",
    mode: str = "average",              # [UPDATE] 'average' | 'pseudobulk' | 'metacell'
    donor_id_col: str | None = None,    # [UPDATE] required for 'pseudobulk'; optional stratifier for 'metacell'
    embedding_key: str | None = "X_scVI",  # [UPDATE] metacell only: embedding used to find similar cells
    metacell_min_size: int = 10,        # [UPDATE] metacell only: min cells per metacell (sizes fall in [min, 2*min))
    seed: int = 42,
    pseudobulk_min_cells: int = 5,      # [UPDATE] pseudobulk only: drop donor groups with fewer cells
    prepared: bool = False,             # [UPDATE] True = adata is the output of preprocess_adata (skip QC / normalization)
) -> pd.DataFrame:
    """Average expression of hormone-related genes, at three levels of granularity.

    mode='average'    : one value per tissue x celltype x sc_sn_col            (previous behaviour)
    mode='pseudobulk' : one value per donor x tissue x celltype x sc_sn_col
    mode='metacell'   : one value per metacell. Metacells are built from similar cells
                        *within* tissue x celltype x sc_sn_col (x donor if donor_id_col is given).
    Expression is the mean of library-size normalised (target_sum=1e4) counts.
    """
    # [UPDATE] validate the new arguments early
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, got '{mode}'")
    if mode == "pseudobulk" and donor_id_col is None:
        raise ValueError("mode='pseudobulk' requires donor_id_col")
    if donor_id_col is not None and donor_id_col not in adata.obs:
        raise ValueError(f"donor_id_col '{donor_id_col}' not found in adata.obs")

    # [UPDATE] QC + normalization once per dataset: call preprocess_adata yourself and pass prepared=True
    # to run several modes on the same data without repeating the full-gene normalization.
    if not prepared:
        adata = preprocess_adata(adata, sc_sn_col, celltype_col, tissue_col, donor_id_col)

    # base grouping = tissue x celltype x sc_sn
    group_cols = [sc_sn_col, tissue_col, celltype_col, "Celltype_tissue", "Cluster"]
    if mode in ("pseudobulk", "metacell") and donor_id_col is not None:   # [UPDATE] extra grouping columns
        group_cols.append(donor_id_col)
    if mode == "metacell":
        group_cols.append("metacell")

    # hormone related genes, in the order of adata.var (a set intersection has a random order between runs)
    hormone_genes = set(load_hormone_file()["Gene"].unique())
    genes_use = [g for g in adata.var.index if g in hormone_genes]
    if not genes_use:
        raise ValueError("No hormone-related genes were found in the current AnnData object.")

    # [UPDATE] metacell assignment needs the full embedding (all genes only if PCA is computed), so it runs before
    # the gene subset. Strata = sc_sn x tissue x celltype (x donor). Cells and genes are then subset in ONE copy,
    # (freeing the full-gene matrix unless the caller keeps it); nothing is written to the (possibly shared) prepared adata.
    if mode == "metacell":
        strata_cols = [sc_sn_col, tissue_col, celltype_col] + ([donor_id_col] if donor_id_col else [])
        ids = assign_metacells(adata, strata_cols, embedding_key, metacell_min_size, seed)
        keep = ids.notna().to_numpy()                       # drop cells in too-small strata
        adata = adata[keep, genes_use].copy()
        adata.obs["metacell"] = ids[keep].to_numpy()
    else:
        adata = adata[:, genes_use].copy()
    gc.collect()
    print(f"{len(genes_use)} hormone-related genes are found.")

    # [UPDATE] single loop covers both the old 'one assay' and 'multiple assays' cases
    results = []
    for cat in pd.unique(adata.obs[sc_sn_col].astype(str)):
        print(f"Computing {mode} expression in the {cat} dataset.")
        sub = adata[adata.obs[sc_sn_col].astype(str) == cat].copy()
        sc.pp.filter_genes(sub, min_cells=3)
        results.append(_group_summary(sub, group_cols))

    res_df = pd.concat(results, ignore_index=True)
    # [UPDATE] pseudobulk: a donor group with very few cells gives an unreliable mean
    if mode == "pseudobulk":
        small = res_df["TotalCellNumber"] < pseudobulk_min_cells
        n_small = res_df.loc[small, group_cols].drop_duplicates().shape[0]
        print(f"Pseudobulk: dropped {n_small} groups with < {pseudobulk_min_cells} cells.")
        res_df = res_df.loc[~small]
    return res_df.loc[res_df["logExpression"] > 0]
