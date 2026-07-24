# 睡眠剥夺—应激易感性多数据集整合分析

本项目严格按照 [analysis_specification.txt](docs/analysis_specification.txt) 完成。分析主线为：三个睡眠剥夺 bulk 数据独立差异分析 → 方向感知 RRA Meta → GSE109315 应激易感性验证 → GSE211088 动物级 snRNA pseudobulk 定位 → GSE275205 池级 PLX 辅助分析 → 证据矩阵和大鼠实验可行性分级。

核心结论：得到 265 个 Meta 显著基因，但 GSE109315 中没有基因达到预先冻结的严格易感性 FDR 支持；最终没有严格 A 级候选，仅有 3 个“条件性 A 级”预验证候选：`Lman2l`、`Hdac4`、`Crkl`。焦亡/炎症小体相关 GSEA 与核心基因均未形成稳定跨数据集证据，`P2rx7` Meta FDR=1，因此不能作为本项目的稳定候选或把主线解释为小胶质细胞焦亡。

## 目录

- `config/`：冻结分析合同、候选可行性来源、事后焦亡审计基因表。
- `data/raw/`：官方 GEO 输入文件。
- `data/metadata/`：样本合同和下载清单。
- `data/processed/`：标准化矩阵、稀疏矩阵、Seurat/RDS 中间对象。
- `scripts/`：全部 R 脚本。
- `results/tables/`：完整差异、Meta、验证、证据矩阵和审计表。
- `results/figures/`：300 dpi PNG。
- `results/reports/`：中文报告、论文描述和图注。
- `logs/`：各阶段 `sessionInfo()`。

## 环境与复现

当前环境为 R 4.4.3、Bioconductor 3.20，项目私有库位于 `.Rlib/`。所有随机过程固定 `set.seed(2026)`。

```powershell
conda run --no-capture-output -n r4 Rscript scripts/00_install_packages.R
conda run --no-capture-output -n r4 Rscript scripts/00_download_data.R
conda run --no-capture-output -n r4 Rscript scripts/run_all.R
```

`run_all.R` 默认复用已经存在且通过审计的阶段产物。若需从现有 raw 输入强制重跑全部阶段：

```powershell
$env:FORCE_REANALYSIS='1'
conda run --no-capture-output -n r4 Rscript scripts/run_all.R
```

GSE211088 原始 snRNA 矩阵约 12 GB，首次转换和重聚类耗时、内存需求较高；默认会复用已保存的稀疏矩阵和注释对象。

## 关键交付物

- 完整中文报告：`results/reports/完整生物信息学分析报告.md`
- 论文 Results 与结论草稿：`results/reports/论文结果描述草稿.md`
- 最小大鼠验证方案：`results/reports/最小动物实验验证方案.md`
- 最终证据分级：`results/tables/Step8_final_candidate_grading_and_feasibility.tsv`
- P2rx7 无偏审计：`results/tables/Step8_P2rx7_unbiased_selection_audit.tsv`
- 逐条需求审计：`results/tables/final_requirement_audit.tsv`
- 文件哈希清单：`results/tables/final_output_file_manifest_sha256.tsv`
- 最终环境：`logs/sessionInfo_final.txt`

不同研究的表达矩阵从未合并，也未进行跨数据集 ComBat；未实施五数据集交集、机器学习/ROC、WGCNA、PPI degree 排名或细胞级伪重复检验。
