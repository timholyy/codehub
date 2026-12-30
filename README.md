# CODEHUB 目录说明

最近整理：2026-12-31（44G → 18G，已删除 archive 及 demo 数据；`workflows/` 已完成去重/合并/归类/瘦身，最终只保留代码与小文件共 77M，总地图见 `workflows/README.md`，每个项目目录内有独立 `README.md`）

## 目录结构

| 目录 | 内容 |
|---|---|
| `R/` | R 代码库（2026-12-31 整理）：`lib/` 团队函数库（9 个主题子目录 + `00_config.R`/`00_core.R`/`load_lib.R`，`source("R/lib/load_lib.R")` 一键加载）、`scripts/`（monocle2 CLI）、`data/`、`ZGXCode/`（ZGX 参考库，保留原结构）、`INDEX.md`（函数速查）、`README.md`（用法+变更记录） |
| `learning/` | 学习资料：`7.python程序员必备技能-算法+数据结构`、`DataManipulation`、`Minimalist_R` |
| `workflows/transcriptome/` | 转录组（已整理，含 README）：`RNASeq_Filter`（保留新版，旧 v1/Old 已删）、`Ref_NoRef_auto`、`noref_pipline/New_pipeline`（只留 `RNASeq_Denovo_Main_v9_slurm.pl`）、`RnaSeqFilter_auto`、`AutoProcess_wlp`、`BSSeq_script`、`Pb_IsoSeq`、`Psncloud`、`Psncloud_tools`、`Buchong`、`other_Script` |
| `workflows/sc/` | 单细胞（已整理，含 README + `SRC_vs_R_lib.md`）：`SRC`、`zhaoyunfei`、`Cat`、`CelliD`（仅环境文件）、`SPOTlight`、`ScriptManager`（lib 未动） |
| `workflows/genome/` | 基因组（已整理，含 README）：`EukDraft`、`EukCompleteGenome`、`ReportDemo`（67→32 个报告 demo）、`GBS`、`ComparativeGenome`、`ccs_Pipe`、`AutoAnalysis` |
| `workflows/microbiomics/` | 微生物（已整理，含 README，未删文件）：`MetaGenomeReadsOffline`、`Sequence_Only`、`MetaTrans`、`meta-WRAP` |
| `workflows/proteome_v3/` | 蛋白组分析流程最新版（已整理，含 README）：`Pro_3.1.4.20230523`（v3.1.4 主流程 + R/Python/shell 脚本）、`Pro_Report_v2.2.2.20230425`（报告生成器）、`Pro_ResultDir_v2.2.3.20230523`（结果模板）、`Statistics_CurrentVersion`（DIA/Normalization/WGCNA/GSEA/OLink 等统计模块） |
| `workflows/metabolome/` | 代谢组/脂质组流程最新版（已整理，含 README）：`common/`（Q350/Q650 共用 19 个脚本，两仪器目录同名文件为相对软链）、`T_Met_Q650_v1.1.1.20220124`、`T_Met_Q350_v2.1.1.20210709`、`Lipid_abso_v4.2.1.1.20210909`、`Target/unTarget` |
| `workflows/proteomics/` | 蛋白组 DIA 统计流程（提取自 `P20220804802` 项目：归一化、PCA/火山图/Venn、差异分析、WGCNA，含 README） |
| `workflows/cell2location/` | A484 空间转录组 cell2location 去卷积代码（含 README） |
| `workflows/atac/` | 原 `0ATAC` + `scATAC` 合并为同一套 scATAC 流程（含 README） |
| `workflows/癌症聚类预后流程/` | 分型建模流程（入口 `RScript.R`：init/precluster/premodel/xgene/model/cluster/score/drug/icb 共 9 个 step；含 README 与 `MISSING.md` 缺失模块清单） |
| `workflows/resources/` | 公共参考库/静态资源（未动，含 README）：`refcfg`、`Index`、`GSON`、`qiime2`、`mmseqs2`、`nt`、`GOKEGG` |
| `workflows/README.md` | workflows 总地图：11 个项目各自用途/入口/整理记录/硬编码注意事项 |

> 提示：`workflows/transcriptome/RnaSeqFilter_auto/mytool/refcfg` 是指向 `workflows/resources/refcfg` 的软链接，流程相对路径不受影响。

## 已删除 / 已移走

- 2026-12-30：434 个 `._*`、`.DS_Store`、81 个 `__pycache__` / 832 个 `.pyc`、`.ipynb_checkpoints`、`.vscode`；`workflows/resources/Index/.snakemake`（767M 缓存）；旧 CODEHUB 重复目录；`AutoProcess_wlp/miRNA copy`（2.3G）；`ScriptManager.tgz`（885M）；`scRNA/sckit` 重复文件。
- 2026-12-30：`projects/P20220804802_20230918_normalize` 提取代码到 `workflows/proteomics/` 后，数据移到废纸篓。
- 2026-12-30：`Python/`、`Julia/`、`scRNA/`、`Shell/`、`projects/` 由用户移到废纸篓。
- 2026-12-31：删除整个 `archive/`（15G）。其中仅保留：
  - 蛋白组最新版 → `workflows/proteome_v3/`（其余约 30 个 2020–2022 旧版本、`Statistics` 其他 demo、`code_Version1` 等已删）
  - 代谢组最新版 → `workflows/metabolome/`（Q650/Q350/Lipid_abso_v4/Target；旧版本 `test350` 等已删）
  - `archive/stray/RScript.R` → `workflows/癌症聚类预后流程/RScript.R`
  - 另删除了 proteome_v3 的 `nomap/Demodata`（412M）及 metabolome 的 `demo/`、`demoData/`、`huangtestP20211105115/`、`thirdP20210502133/`、`yushiyantest/` 等测试数据
  - `old_code/`、`EukDraft_bak20230717/`、`RNASeq_Filter_v1/`、`stray/Untitled-1.r` 均已随 archive 删除
- 2026-12-31：`R/` 清理：删 48 个旧/重复 .R（含 `_legacy_from_old/`、Jot 旧版、CuiyeCode/TmpCode 草稿、ZGXCode 死代码与 zip/tar）、6 个基础函数文件合并为 `R/lib/00_core.R`、其余 63 个团队函数按主题搬入 `R/lib/{survival,bulk,wgcna,immune,clinic,ml,scrna,plot,io}`、新增 `00_config.R`/`load_lib.R`、修 P0/P1 硬编码路径与 API 问题、生成 `R/INDEX.md`+`R/README.md`。备份：`~/.Trash/CODEHUB_R_20261231/`（`deleted/` 按原路径、`merged_into_core/`、`deleted_files_001525.tar`）。
- 2026-12-31：`workflows/` 整理（备份在 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/<原相对路径>`，清单 `moved.log`）：
  - 去重：`sc/ScriptManager/ScriptManager` 旧嵌套快照(508M) 与 `oldVersions`、SPOTlight 重复 `source_beifen*.R`、`sc/SRC/scATAC`（与 `atac/` 同套）、`sc/SRC/cell2location.py`+`C2L.slurm`（与 `cell2location/` 同 md5）、`transcriptome/RNASeq_Filter_v1` 与 `RNASeq_Filter_Old_v1`、`noref_pipline` 旧主控 v3~v8、`genome/ReportDemo` 35 个旧 demo(337M)、`proteome_v3` 内嵌旧 `nomap/{Statistics,ProReport,Pro_resultDir}`(335M)+`KEGG_old`、`metabolome` 旧 `fristStepv3`/`fristStep65v4`/`old/` 等。
  - 大体积 demo/test/垃圾产物：transcriptome 约 3G（miRNA/help 2.9G、Psncloud test/demo、noref Enrichment/test 342M、circRNA Results、zip 等）、`genome/ReportDemo/{Mg_QC_ONT_3/bak,Fungi_Draft_any_v3/bak20220914}`、各处 `*.bak/_bak*/_beifen*`（ScriptManager/lib 除外）。
  - 合并：`metabolome/common/` 放 19 个 Q350/Q650 共用脚本，两仪器顶层同名文件改相对软链；`Psncloud_tools/.../12_Static_Volcano/.../myFonts` 6 个字体软链到 `10_trend` 字体；癌症流程把 `111/`、`Ref/` 中 `src` 缺的模块并入 `src`。
  - 修复：`atac/human_function.R` 换成完整版、`atac/signac.R` 与 `atac/run_atac.py` 改相对路径、`癌症聚类预后流程/RScript.R` init 步骤改为按脚本目录复制 `src/`。
  - 文档：新增 `workflows/README.md` 总地图、11 个项目 `README.md`、`癌症聚类预后流程/MISSING.md`、`sc/SRC_vs_R_lib.md`、`transcriptome/RNASeq_Filter/README.md`（原 0 字节）。
  - 未动：`proteomics/`、`microbiomics/`（只写文档）。
- 2026-12-31（二次瘦身）：`workflows/` 12G → 5.3G，`rm` 删除 7.0G（日志 `~/.Trash/CODEHUB_WORKFLOWS_20261231/PURGED_20261231.log`）：`resources/refcfg/Homo_sapiens_GRCh38.98` 索引残件(2.4G)、Rosa 的 hisat2 索引+blast XML(2.7G，保留 fasta/GTF/最终注释表)、`resources/qiime2`、`mmseqs2/{names,nodes}.dmp`、`GOKEGG/{swissprot.gz,acb/swissprot.dmnd}`（公开可下）、`sc/ScriptManager/lib` 的 `enrichment.tar`、旧 `PathwayDB`、重复 obo、`Expression/PCA_DESeq` 捆绑的 R 包、旧报告模板/zip/bak；`resources/` 7.2G→1.0G、`sc/ScriptManager/lib` 1.4G→615M。恢复方式见 `workflows/resources/README.md` 与 `workflows/sc/README.md`。
- 2026-12-31（三次瘦身，只留代码+小文件）：`workflows/` 5.3G → **77M**（4453 个文件，其中代码 2129 个），`rm` 删除约 4.8G 数据/模板/二进制：所有 fasta/gtf/gff/bed/obo/xml/tsv/xls/docx/pdf/png/jpg/字体/rds/gz/zip/jar/dll、报告模板静态资源、示例输入输出、KEGG PathwayDB（两处）、`atac/hg38.annotation.rds`、`resources` 全部数据库（Rosa 参考数据、GSON、GOKEGG 数据、qiime2 已删）、`genome/ReportDemo` 模板、`proteome_v3` 报告模板 docx 等。剩余：sc 21M、transcriptome 20M、proteome_v3 14M、genome 11M、microbiomics 5.4M、metabolome 3.5M、resources 2.1M、atac 340K、癌症流程 180K、proteomics 128K、cell2location 44K。删除日志同上；各项目 README 保留作原结构说明（其中提到的数据/示例/模板文件已不在）。
