# hormone_strength_update.py — 修改说明

文件：`hormone_strength_update.py`（`hormone_strength.py`、`utils.py` 均未改动）。
逻辑来自已有原型 `pseudobulk_v3/hormone2cell_celltype_adjust.py`，这里整理为包内模块（相对导入 `from . import utils as hu`），并把写死的数值改成参数。

## 1. 要解决的问题
原来的 `hormone_strength(adjustment=True)` 在第一遍的「激素 × 组」矩阵上判断 specificity（τ）和 coverage。
在 metacell / donor pseudobulk 层面，「组」是成百上千个 metacell 或 donor 组，而不是细胞类型：
metacell 多的细胞类型会主导 coverage，组越多 τ 越低，同一个激素可能只在某个 level 被校正。

## 2. 新函数
```python
from hormone2cell.hormone_strength_update import hormone_strength_celltype_adjusted
result, table = hormone_strength_celltype_adjusted(
    ave_all, geneset_definition,
    group_celltype=...,           # Series: 组(celltype_column 的取值) -> 细胞类型；None = 每个组自成一类(= 原行为)
    celltype_column="Celltype_tissue", tissue_col="Tissue", assay="cell",
    min_frac_detected=0.25,       # 细胞类型被算作"检出"所需的、有信号的组比例
    min_cells_evaluable=10)       # 少于该细胞数的组不参与判断（本来也无法被打分）
```
一次只处理**一个组织、一个 suspension type**。返回 `(result, table)`，`table` 每个激素一行：`tau, n_celltypes, n_celltypes_detected, coverage, by_specificity, by_coverage, adjusted`。

## 3. 三步流程（`# [UPDATE]` 处是新增/改动）
1. **第一遍（不变）**：`calculate_hormone_strength` 得到每个组的 strength。
2. **在细胞类型层面判断（新，`celltype_adjustment_table`）**
   - 细胞类型的 strength = 该细胞类型**全部**组的平均 strength（未检出的组记 0）。
   - τ = `fTau`（对细胞类型），`0 < τ < 0.8` → `by_specificity`。
   - coverage = 组织中「检出」该激素的细胞类型比例，`≥ 0.5` → `by_coverage`；细胞类型「检出」= `≥ 25%` 的组有信号。
   - 为什么不用「平均 strength > 0」：只要有一个组有信号它就成立，组多时几乎所有细胞类型都算覆盖，校正过多。
   - 只统计能被打分的组（≥ 10 个细胞）；一个细胞类型一个都没有时保留它的组（全记 0）。
3. **替换（不变，复用）**：被校正的激素在**组**的层面用严格阈值重算，`replace_adjusted_rows` 替换，再做与原函数相同的后处理（家族 → `*_all`，成熟激素需前体激素存在）。

## 4. 行为说明
- 与原函数一致：只有 coverage 校正的激素会被替换，specificity 的只做标记；`replace_specificity=True` 可一并替换。
- `group_celltype=None` 时结果与 `hormone_strength(adjustment=True)` 一致。
- 如果第一遍没有任何结果，返回两个空 DataFrame（此时 `table` 没有 `adjusted` 列）。
- `include_cols` / `exclude_cols` 默认是 `hpc_include1..8` / `hpc_exclude1,2`（与 `hormone_producing_definition` 的列一致；`hormone_strength` 的默认值 `hormonegene_*` 已过时）。
- HTC（receptor）不做校正，仍用 `hormone_strength(adjustment=False)`。
- 配合 `aveExp_update.py`：`ave_all` 的组标签是 metacell / donor 等，`group_celltype` 用组到 `celltype_col` 的映射构造。

## 5. 测试（pancreas_downsample200CT.h5ad，cell）
- `group_celltype=None` 与 `hormone_strength(adjustment=True)`：148 个 hormone-celltype 对，**完全一致**（Hormone、组、Strength）。
- metacell 层面（159 个 metacell，9 个细胞类型）：用细胞类型判断时 11 个激素被校正（均为 coverage），按组判断（旧行为）只有 3 个。这说明两种判断确实会给出不同的校正集合，**但这只是该数据上的一个例子，不能证明哪种更准确**。
- 尚未在 Ovary / Hypothalamus 等真实 metacell、donorbulk 数据上复现「32 vs 8」的对比。
