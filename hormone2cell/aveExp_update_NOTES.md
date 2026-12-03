# aveExp_update.py — 修改说明

文件：`aveExp_update.py`（原 `aveExp.py` 未改动）。所有改动处在代码中以 `# [UPDATE]` 标注。

## 1. 新接口
```python
compute_aveExp_by_category(adata, sc_sn_col, celltype_col, tissue_col,
    mode="average",          # 'average' | 'pseudobulk' | 'metacell'
    donor_id_col=None,       # pseudobulk 必须；metacell 可选
    embedding_key="X_scVI",  # 仅 metacell：找相似细胞的 embedding，缺失则自动算 PCA
    metacell_min_size=10, seed=42,
    pseudobulk_min_cells=5)  # pseudobulk：细胞数少于该值的 donor 组被丢弃
```
| mode | 一行输出对应的分组 | 额外列 |
|---|---|---|
| average | sc_sn × tissue × celltype（与原来一致） | 无 |
| pseudobulk | donor × sc_sn × tissue × celltype | donor_id_col |
| metacell | 每个 metacell（只在 tissue × celltype × sc_sn [× donor] 内部成团） | metacell（及 donor_id_col） |

表达值 = 标准化后（`normalize_total` 1e4）细胞表达的平均值；输出列与旧版相同（`Expression` 也一并保留），并过滤 `logExpression > 0`。

## 2. 具体改动
1. **`_group_summary`（新）**：用一个稀疏矩阵乘法 `(组×细胞) @ (细胞×基因)` 一次算出任意分组的均值 / 表达细胞数 / 细胞总数 / 百分比。三种 mode 共用它，所以 mode 之间只差「分组列」不同。
2. **mode 分发**：`group_cols` 基础为 `[sc_sn, tissue, celltype, Celltype_tissue, Cluster]`；pseudobulk 追加 `donor_id_col`；metacell 追加 `donor_id_col`（若有）和 `metacell`。
3. **metacell 分配（新）**：`assign_metacells` + `_choose_sizes` + `_make_groups` + `_get_embedding`，逻辑取自 `A_prepare_scenic_readable_v2.py`（NearestNeighbors 贪心取近邻）。只保留一个大小参数 `metacell_min_size`：一个 stratum 有 n 个细胞，就切成 `n // min_size` 个近似等大的 metacell，大小落在 [min, 2·min)。
   - strata = `sc_sn × tissue × celltype`，若给了 `donor_id_col` 则再 × donor，保证 metacell 不跨 tissue/celltype/assay/donor。
   - 细胞数 < `metacell_min_size` 的 stratum 被丢弃，并打印丢弃的 stratum 数和细胞数（占比）。
   - **必须在取激素基因子集之前**分配（embedding/PCA 需要全基因）；有 `obsm[embedding_key]` 就直接用，否则对 HVG 做 PCA。
4. **合并 one/multiple assay 两个分支**：原来两段几乎重复的代码改为一个 `for cat in categories` 循环。
5. **小修正**：原来输出列硬编码 `"Tissue"`，现在用 `tissue_col`；原来的 `Cluster` / `Celltype_tissue` 仍保留以兼容下游。
6. 原有的 `get_exp_percentage`、`get_result_df` 等函数原样保留（compute 不再调用）。

## 3. 用法
```python
df = compute_aveExp_by_category(adata, mode="pseudobulk", donor_id_col="donor_id")
df = compute_aveExp_by_category(adata, mode="metacell", donor_id_col="donor_id", embedding_key="X_scVI")
```

## 4. 注意
- 用合成数据测试了 4 种调用（average / pseudobulk / metacell 含/不含 donor）均可运行；**尚未与旧版 average 结果做数值对比，也未在真实数据上跑**。
- pseudobulk 是「细胞标准化后取平均」，不是「先 sum counts 再标准化」。
- 大数据 metacell 且无 embedding 时，PCA 在全基因 adata 的拷贝上进行，内存较大；建议提供 `X_scVI` / `X_pca`（把 `embedding_key` 指过去）。
- 未提供 donor 时 metacell 可能混合多个 donor（`donor_id_col` 给了则不会）。

## 5. 复查后的修复
- 分组列（sc_sn / tissue / celltype）含 NaN 时原来会报错或被静默丢弃，现在转成字符串，NaN 变成显式的 "nan" 组。
- 激素基因的顺序原来来自 `set`，每次运行可能不同，现在按 `adata.var` 的顺序。
- pseudobulk 新增 `pseudobulk_min_cells=5`，少于 5 个细胞的 donor 组被丢弃并打印数量。
