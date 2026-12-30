# microbiomics —— 宏基因组 / 宏转录组脚本与报告

本轮**只做体检和文档，未删除任何文件**（该目录无重复副本，4 个子目录各自独立）。

## 子目录

| 目录 | 作用 | 入口 |
|---|---|---|
| `meta-WRAP/` | 宏基因组分箱（metaWRAP：assembly/binning/refine/QUAST/CheckM 等） | `metawrap_binning_v2.0.sh`、`metawrap_binning_v3.0.sh`（位置参数 `SAMPLE`，顶部为不同 HPC 的 conda `source` 行，需按机器选一行） |
| `MetaGenomeReadsOffline/` | 宏基因组 reads 离线分析主流程 + 报告 | `metagenome_offline.sh`（主入口）；分析 R：`1.3.3_nrGeneset.R`（NR 基因集）、`1.4.2_Abundance_boxplot.R`（丰度箱线图）、`Taxa_Count.R`、`QC_json_plot.R`；`2_taxAnalysis/` 物种分类、`3_funcAnalysis/` 功能（KEGG/eggNOG/CAZy 等）、`4_taxFuncCorr/` 物种-功能相关、`multitreat_split/` 样本拆分；`report/` 报告模板（`make_Image.sh`、`make_Table.sh`、`md/`、`md2html.py`） |
| `MetaTrans/` | 宏转录组流程 | `meta_transcan_v2.sh`（主控，内部按南京/上海 HPC 选 `bin_Path`）、`salmon.sh`（定量）、`tpm.R`（TPM 计算/整理） |
| `Sequence_Only/` | 只测序（无组装）项目的 QC 与报告 | `QC_report.sh`（用法 `bash QC_report.sh [-t] [-g]`）、`report/` 报告模板 |

## 可选的瘦身项（未动，仅提示）

- `MetaGenomeReadsOffline/` 含两套中文字体（`ARIAL.TTF`、`NotoSerifCJKsc-Regular.otf`，共约 23M）和 `report/img` 等示例图片；`Sequence_Only/report`、`MetaGenomeReadsOffline/report` 里的 demo 表/图若不需要出报告模板可再删。留着则报告脚本可直接用。
- `MetaGenomeReadsOffline/multitreat_split`、`2_taxAnalysis` 等下属目录里有少量示例数据 tsv，保留作输入格式样例。

## 注意

- 所有 `.sh` 写死 `/PERSONALBIO/...`（南京/上海 HPC 的 miniconda、MetaDenovo_V1 路径），`MetaTrans/meta_transcan_v2.sh` 甚至按 `pwd` 第二段是否为 `PERSONALBIO`/`Business` 判断机器，迁移时需重写这段逻辑。
