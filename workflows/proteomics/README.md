# Proteomics DIA 统计分析流程

来源：`projects/P20220804802_20230918_normalize/src/`（已从原项目提取，原项目的样本数据和结果不再保留）。
脚本与 `archive/proteome/Statistics/CurrentVersion/DIA/DIA_SNS_Sta_new3dPCA_MC.R`、`.../Normalization/normalize_pipeline.R` 基本一致，差别仅是加了几个 `print()` 和 `using()` 包加载包装。

## 能做什么

输入 Spectronaut/DIA 导出的 **protein report + peptide report (.xls)**，在项目目录里依次完成：

1. **样本整理**：按样本清单筛选样本、给列改名（`1.R`、`CMD.sh` 里的 perl 片段，项目专用，按需改）。
2. **归一化**：用 QC 样本比较 Raw / VSN / KNN / ComBat / quantile / SVR(MetNormalizer) 几种方法，生成各自矩阵和 PCA 图，输出 `QC-svr-normalized_data.csv`（`normlise.R`）。
3. **统计与作图**（`DIA_SNS_Sta_new3dPCA_MC.R`，命令行运行）：
   - 输出 `质谱鉴定和定量结果/附件1_蛋白质鉴定列表.xlsx`、`附件2_肽段鉴定列表.xlsx`、`附件3_蛋白质定量和差异分析列表.xlsx`、`原始记录.xls`
   - `Evaluation/`：CV、QC 相关性、丰度分布、统计概况
   - `PCA/`、`PCA_QC/`、`Ratio_distribution/`、`Volcano/`、`Venn/`
   - 按 `groupvs.txt` 里的分组做差异分析（如 `FM_vs_CON`）：火山图、聚类、`diff_list.txt`、`1.txt`、差异蛋白展示图
   - 可选 `-w`：WGCNA 共表达模块与模块富集

## 文件说明

| 文件 | 说明 |
|---|---|
| `DIA_SNS_Sta_new3dPCA_MC.R` | 主统计流程，getopt 命令行，约 85K |
| `normlise.R` | omics 数据归一化流程（SVR/KNN/VSN/ComBat/quantile 对比），需配合 `config.R` |
| `config.R` | `using()` 包加载函数（缺包时只 warning 不中断） |
| `CMD.sh` | 项目实际执行命令示例：生成 samples.txt → 调 `normlise.R` → 调 `DIA_SNS_Sta_new3dPCA_MC.R -i ./`（含硬编码路径，需改） |
| `1.R` | 项目专用数据处理：按样本名单 xlsx 过滤列、整理肽段/蛋白表（示例参考） |
| `title.pl` | 打印 xls 表头列号的小工具（`perl title.pl file.xls`） |

## 用法要点

```bash
# 在项目根目录（含 groupvs.txt、samples.txt、蛋白/肽段 xls、样本名单 xlsx）运行
Rscript DIA_SNS_Sta_new3dPCA_MC.R -i .            # 默认 fc=1.5
Rscript DIA_SNS_Sta_new3dPCA_MC.R -i . -f 2 -w    # 自定义差异倍数 + 做 WGCNA
```
- `-i` 输入目录（必填，脚本会 `setwd` 进去）
- `-f` 差异倍数阈值（不填默认 1.5）
- `-w` 做 WGCNA
- `-d` 数据库类型：不填 = uniprot，`e` = ensembl，`n` = 自建库

`groupvs.txt` 每行：`比较组名<tab>n`（如 `FM_vs_CON	n`），脚本据此创建差异分析目录。

## 依赖

R 包：tidyverse、data.table、openxlsx、ggplot2、ggpubr、ggrepel、RColorBrewer、myplot、MetNormalizer、pca3d、impute、preprocessCore、vsn、sva、cluster、dendextend、e1071、demoData、WGCNA、Mfuzz、FactoMineR、getopt、VennDiagram、plotly 等（完整列表见脚本开头）。
注意：`myplot`、`MetNormalizer`、`demoData` 不是普通 CRAN 包，换环境时要先确认已安装（MetNormalizer 在 GitHub 上）。
