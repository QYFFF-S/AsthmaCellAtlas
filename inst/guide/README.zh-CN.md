# AsthmaCellAtlas

[English](../../README.md)

`AsthmaCellAtlas` 给儿童哮喘裂红外周全血和小鼠哮喘模型肺组织的 scRNA-seq 聚类提供细胞注释候选。包内置源自封版图谱 v1.0.4 的 64 条人全血和 70 条小鼠肺参考，保留原编号、阳性与排除标志物、Cell Ontology 编号、文献及图表定位。

## 安装并注释

基础依赖为 R ≥ 4.1、`Matrix` 和 `jsonlite`。从指向安装包所在目录的 R 会话运行以下代码。

```r
# 如缺少依赖，先运行 install.packages(c("Matrix", "jsonlite"))
install.packages("AsthmaCellAtlas_0.1.2.tar.gz", repos = NULL, type = "source")
library(AsthmaCellAtlas)
demo("asthma-atlas", package = "AsthmaCellAtlas", ask = FALSE)
```

`reference` 要按样本准备选择。`human_whole_blood` 用于裂红全血。`mouse_lung` 用于全肺组织。人 PBMC、鼻灌洗、成人 BAL 和小鼠 BALF 各有不同的细胞组成和参考范围。默认用完整 RNA 表达矩阵保留低丰度标志物及排除基因，行名为与物种、GTF 对应的基因符号。

```r
# Seurat 5。已有 RNA 的 data 层及 seurat_clusters 列。
fit <- annotate_asthma(
  seurat_obj, reference = "human_whole_blood",
  clusters = "seurat_clusters"
)
fit$clusters

# 用矩阵分析小鼠肺。mouse_clusters 按细胞名匹配，或与矩阵列顺序一致。
lung <- annotate_asthma(mouse_rna_matrix, "mouse_lung", clusters = mouse_clusters)

# SingleCellExperiment。显式指定 colData 中的聚类列。
fit_sce <- annotate_asthma(sce, "human_whole_blood", clusters = "cluster")
```

Seurat 入口使用 `SeuratObject` 5，默认取 `RNA` assay 的 `data` 层，原始 UMI 可用 `layer = "counts"`。合并前若有多个分样本的表达层，用 `SeuratObject::JoinLayers()` 得到联合层，或显式指定一个层分析该批细胞。[SeuratObject 表达层文档](https://satijalab.github.io/seurat-object/reference/Layers.html)

SingleCellExperiment 默认读取 `logcounts`，原始 UMI 可用 `assay = "counts"`。矩阵输入支持普通数值矩阵和 `Matrix` 数值矩阵，包括常用稀疏格式。请使用原始计数或保留真实零值的归一化 RNA 数据。[SingleCellExperiment 文档](https://www.bioconductor.org/packages/release/bioc/vignettes/SingleCellExperiment/inst/doc/intro.html)

## 核对每个候选

```r
fit$clusters[, c("cluster", "status", "label", "best_candidate_id", "reason")]
head(subset(fit$candidates, cluster == fit$clusters$cluster[1]), 3)
ref <- asthma_reference("human_whole_blood")
ref[ref$reference_id == "HWB-08", ]

# 以细胞名回填聚类标签，保留状态供人工检查。
idx <- match(colnames(seurat_obj), fit$cells$cell)
seurat_obj$asthma_atlas_label <- fit$cells$label[idx]
seurat_obj$asthma_atlas_status <- fit$cells$status[idx]
```

| 状态 | 怎么读 |
| --- | --- |
| `subtype_candidate` | 输出分数领先、共检出及排除条件达标的亚群候选和其参考编号。 |
| `lineage_only` | 同一谱系的候选分数接近，保留谱系级标签。 |
| `review_required` | 查看排除基因、共检出、来源组织或合并群的复核依据。 |
| `unassigned` | 簇太小、阳性支持不足或跨谱系候选分数接近。 |

`candidates` 提供所有候选及命中的基因、覆盖率、来源、候选得分和同一细胞中共检出的比例。`marker_detection` 保留每个基因在每簇的实际检出比例。`feature_map` 记录用到的原始特征名、符号和映射方式。`parameters` 留存阈值、包版本和图谱快照哈希。

## 评分与适用范围

每个基因的检出率是该簇中表达大于零的细胞比例。每组标志物按完整面板求均值，低于检出率阈值及未测到的基因计零。得分为 `0.75 × 核心阳性 + 0.25 × 辅助 − 0.50 × 排除`。默认至少 5 个细胞、15% 检出率、50% 核心与排除面板覆盖率、0.12 得分及超过 0.05 的候选差距。谱系之间按各自领先的合格候选比较。两个以上细胞须各自共检出至少两个核心阳性，且满足簇内比例阈值。对指定面板，这些细胞还须共检出至少两个鉴别基因。排除标志物的零检出也可能受表达掉失影响。

人、鼠嗜酸细胞有独立的组合规则。小鼠肺泡巨噬细胞与嗜酸细胞共享 `Siglecf`，两类候选各用额外基因核对。BALB/c 与 C57BL/6 小鼠 NK 评估核心组合，并要求 `Ncr1/Klrd1/Eomes` 中至少两个共检出。鼻灌洗来源的 Neut4-like、Eos3-like，以及仅有人肺来源支持的六个小鼠候选转人工复核。各条目的文献与样本范围见 `asthma_reference()`。

对旧版 GTF 的少量已知符号，包内按物种匹配旧名，正式符号行优先。对于 Ensembl 等特征 ID，可传入 `gene_symbols = setNames(approved_symbols, feature_ids)`。请以所用参考 GTF 核对歧义符号，例如 `MPP6`，并在映射前解决一名多行的问题。

当前阈值用于开发试跑。合成矩阵测试覆盖主要流程，课题的下机数据和独立供者或动物队列仍待验证。实际数据定稿时需复核双细胞、环境 RNA、低 UMI 嗜酸粒细胞留存以及同一候选在不同供者或动物中的表现。反卷积还需另外建立定量表达参考。

代码采用 MIT 许可，项目整理的标志物字典采用 CC BY 4.0。 [字典许可](../extdata/LICENSE.md)
