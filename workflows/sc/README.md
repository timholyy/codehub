# sc —— 单细胞分析脚本库

## 目录结构

```
sc/
├── SRC/                 # 主力零散分析脚本（Seurat/V3 流程 + 各方法脚本，47 个文件 + S4WorkFlow/）
├── zhaoyunfei/          # 按方法分的完整小流程：CellChat、cellphoneDB、COMMOT、cell2location、Seurat_muti_double_harmony
├── Cat/                 # 一套早期单细胞（RNA+ATAC 混合命名 "Cat"）流程快照（run_sc.V3.py、run_atac.py、seurat.R、qb/qc.slurm）
├── SPOTlight/           # 空间转录组反卷积（spotlight）脚本（2 个版本）
├── CelliD/              # CelliD 运行环境文件（CelliD.yml + env.sh），不是代码流程
├── ScriptManager/       # 任务/流程管理框架（bin + cfg + lib + tools + examples），lib 为各组学流程正式部署副本
└── SRC_vs_R_lib.md      # SRC 与 CODEHUB/R/lib 的对应表（写新脚本时先查 R/lib 有没有现成函数）
```

## SRC/ 主要脚本

| 主题 | 文件 |
|---|---|
| 主流程 / 建库 | `run_sc.V3_C7.1.py`（Seurat V3 单样本/多样本分析主入口）、`RNA-seq_pipeline.py`（流程调度）、`run_vdj.V4.py`、`stdPipe.V2.VDJ.sh`、`VDJ.R`、`vdj_functions.R`、`S4WorkFlow/`（另一套流程脚本副本：`seurat.R`、`seurat.plot.R`、`enrichment2.r`、`color.R`、`plot.r`） |
| 降维/聚类/绘图 | `seurat.R`、`seurat.plot.R`、`plot.r`、`rename_clusterv2.R`、`cor.R`、`groupdiff.R`、`gdiff.function.r` |
| 富集/评分 | `enrichment.R`、`enrichment2.r`、`GSEA.v3.R`、`gsva.R`、`plotGSVA.heatmap.R`、`gson.R`、`geneswitchs.path1.R`、`geneswitchs.path.cp.R`、`reflect_script.R` |
| 轨迹/拟时序 | `Monocle2.R`、`Monocle3.R`、`monocle.func.R`、`scVelo.slurm`、`Cytotrace.R`、`CytoTRACE.slurm`、`Arch.R`（ArchR，ATAC 用） |
| 拷贝数/变异 | `infercnv.R`、`copykat_debug.R`、`run_copykat.R` |
| 细胞通讯 | `cellchat.func.R`、`run_cellchat.R`、`run_cellchat.slurm`、`STCellchat.R`（空间+CellChat）、`cellphoneDB.py`、`cpdb.slurm` |
| 空间/反卷积 | `spotcz.R`、`hotspot.scRNA.py`、`hotspot.space.py`、`spotlight.slurm` |
| 其它 | `getloom.R`（Seurat→loom 给 velocyto）、`scWGCNA.R`、`sample_info.txt`、`S4WorkFlow/` |

## zhaoyunfei/（按方法整理的完整流程）

- `CellChat/`：`CellChat_v2_single_sample.R`、`function.R`、`run_test.slurm`（由原 `test/` 中提交脚本提升为 `run_test.slurm`，原来 test 目录下的三个测试结果已删）。
- `cellphoneDB/`：`cellphoneDB.slurm`、`plot_cellphonedb.R`、`plot_cellphonedb_(2).R`。
- `COMMOT/`：`COMMOT.py`（空间通讯）。
- `cell2location/`：`Spatial_cell2location.py`（与 `workflows/cell2location/` 中同名脚本为不同版本，均保留）。
- `Seurat_muti_double_harmony/`：`run_single_seurat.R`、`run_multiple_seurat.R`、`a1.3.seurat_harmony_cao.R`、`utils.R`。

## SPOTlight/

`spotlight_beifen.R`、`source_beifen.R`。原目录有 3 个 md5 完全相同的 `source_beifen*.R`，只保留 `source_beifen.R`。

## Cat/

早期单细胞流程快照：`run_sc.V3.py`、`run_atac.py`、`utils.py`、`seurat.R`、`seurat.plot.R`、`qb.slurm`、`qc.slurm`、`sample_info.txt`、`sample.txt`、`raw_fastq.txt`，以及当年的 `std.err`/`std.out` 运行日志。`run_sc.V3.py` 里还 `sys.path.append('/PERSONALBIO/.../Test/Cat')`，是 `sc/SRC/run_sc.V3_C7.1.py` 的前身版本；只作历史参考，新项目请用 `SRC/`。

## CelliD/

只有 `CelliD.yml`（conda 环境定义，R 4.3.2 + Seurat5 + CelliD 依赖）和 `env.sh`（`mamba env create -f ...`）。没有分析脚本，保留作环境复现参考（其中 `prefix:` 为作者服务器路径，需改）。

## ScriptManager/

内部流程管理框架（而非业务分析代码）：

- `bin/`：`ScriptManager.py`（根据 `cfg/scripts.json` 找各流程主脚本并生成/提交任务）、`ScriptManager.pm`、`ScriptManager.sh`、内置 `jq/zip/unzip`。
- `cfg/`：`scripts.json`（17 个类别：Annotation、AutoProcess、Compare、DE、Enrichment、Expression、Interaction、IsoSeq、LncRNA、MapQC、PrepRef、RawdataQC、report、Rip、Structure、Tools、… 的主脚本注册表）、`servers.json`、`env/`、`uid/`、`allUid/`。
- `lib/`（1.4G → 19M，2026-12-31 三次瘦身后仅剩代码与小配置）：`Enrichment/PathwayDB`（KEGG 通路 html/KGML，156M）、`report_src` 大模板/静态资源、`Annotation` 的 `gene_ontology_edit.obo`/`all.funccat.txt`、`Expression/PCA_DESeq` 里捆绑的第三方 R 包、`DE` 示例输出、旧 `*.tar`/旧通路库/旧报告模板等均已 `rm` 删除（日志 `~/.Trash/CODEHUB_WORKFLOWS_20261231/PURGED_20261231.log`）。流程脚本（`.pl/.r/.R/.py/.json`）全部保留；`Structure/SSR` 里还留有 primer3 的 6M 源码/测试文件。
- `tools/`：`inotify-tools-3.14`、`prettytable-0.7.2`、`rsync-3.1.3`、`spy.sh`。`examples/`：`category.ini`、`script.ini`、`script.json` 示例。

## 本轮删了什么

- `ScriptManager/ScriptManager/`（旧嵌套快照，508M、约 1.45 万文件）与 `ScriptManager/oldVersions/`（1.6M）。
- `SPOTlight/source_beifen*.R` 中 md5 相同的重复副本。
- `zhaoyunfei/CellChat/test/` 下测试输出（`run.slurm` 已提升为 `CellChat/run_test.slurm`）。
- `SRC/scATAC/`（与 `workflows/atac/` 同一套流程的副本）、`SRC/cell2location.py` 与 `SRC/C2L.slurm`（与 `workflows/cell2location/` 中文件 md5 相同）。
- 以上均在 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/sc/...`。

## 注意

- `SRC/`、`zhaoyunfei/`、`Cat/` 的多数脚本含 `/PERSONALBIO/...` 绝对路径、`.libPaths()`、conda 环境路径，复用前全局搜索替换。
- `zhaoyunfei/CellChat/run_test.slurm` 里物种是 `Zebrafish`、样本名 mam/psp/tfu，为当时测试项目，别直接套用。
