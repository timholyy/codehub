# CODEHUB/workflows 总地图

整理日期：2026-12-31。11 个目录，每个目录只保留**当前在用的流程代码 + 各自 README.md**。
所有被删除/合并/旧的副本都移到了 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/<原相对路径>`，清单见同目录 `moved.log`（每行 `时间\t大小\t相对路径`），需要时直接 `mv` 回原位置即可。

## 目录与用途

| 目录 | 用途 | 入口 | README |
|---|---|---|---|
| `癌症聚类预后流程/` | TCGA/idata 表达数据 → 分型建模 → 风险评分 → 临床/基因组特征/化疗耐药/免疫治疗响应（9 步 R 流程） | `RScript.R -d <wd> -s init\|precluster\|premodel\|xgene\|model\|cluster\|score\|drug\|icb` | 有（含 `MISSING.md`：部分模块文件不在下载快照中） |
| `atac/` | 单细胞 ATAC：fastq 准备 → cellranger-atac（count/aggr）→ Signac 质控/聚类/差异 peak/富集 | `run_atac.py --sample_info ... --step 1,2,3,4`，`qb.slurm` / `signac.R` | 有 |
| `cell2location/` | 空间转录组去卷积（cell2location 训练、结果可视化） | `C2L.slurm` → `Cell2Location.py` / `Spatial_cell2location.py`，`C2L_Visualisation.ipynb` | 有 |
| `genome/` | 基因组组装/注释/比较/重测序 QC 脚本 + 报告模板（报告 demo） | 各子目录脚本，见 README | 有 |
| `metabolome/` | 代谢组（Q350/Q650 非靶向、脂质绝对定量、靶向 GCMS）上机/搜库/差异/富集/网络图 | 各仪器目录 `apt_G*Target*.sh`、`fristStep*.R`；公共脚本在 `common/` | 有 |
| `microbiomics/` | 宏基因组 binning/分类/功能/报告，宏转录组 | `meta-WRAP/`、`MetaGenomeReadsOffline/`、`MetaTrans/` | 有 |
| `proteome_v3/` | 蛋白质组 3.x：搜库后注释（GO/KEGG/PPI/结构域/修饰）、统计作图、网页版报告生成 | `Pro_3.1.4.20230523/nomap/Pro_3.1.4.20230523.sh`、`Pro_Report_v2.2.2.20230425/ProReport.py` | 有 |
| `proteomics/` | 从项目抽出的 DIA 蛋白/肽段归一化+统计流程（独立小套） | `DIA_SNS_Sta_new3dPCA_MC.R`、`normlise.R` | 已有 |
| `resources/` | 共享参考数据库、GOKEGG、GSON、qiime2 库、mmseqs2、nt、refcfg、Snakemake 建索引流程 | `Index/Snakefile` | 有 |
| `sc/` | 单细胞：表达流程（Seurat/V3）、VDJ、Cytotrace、inferCNV、Monocle、CellChat、scVelo、WGCNA、SPOTlight、ScriptManager 任务管理 | `sc/SRC/`（零散脚本）、`sc/zhaoyunfei/`（按方法子目录）、`sc/ScriptManager/bin/ScriptManager.py` | 有（附 `SRC_vs_R_lib.md`） |
| `transcriptome/` | 转录组：RNASeq 过滤（ref/noref）、无参流程、miRNA/circRNA/lncRNA、BS-seq（WGBS）、Iso-Seq（Pb）、报告云平台工具 | 见 README | 有 |

## 本轮整理做了什么

1. **删除重复/旧版本**：`sc/ScriptManager/ScriptManager` 旧嵌套快照（508M）、`oldVersions`、SPOTlight 重复 `source_beifen*.R`、`sc/SRC/scATAC`（与 `atac/` 同一套）、cell2location 在 `sc/SRC` 的重复副本、`transcriptome/RNASeq_Filter_v1` 与 `RNASeq_Filter_Old_v1`（保留新版 `RNASeq_Filter`，独有文件已并入）、`genome/ReportDemo` 35 个旧报告 demo、`proteome_v3` 内嵌旧 `Statistics/ProReport/Pro_resultDir` 与 `KEGG_old`、`metabolome` 的 `fristStep*` 旧版/`old/`、`transcriptome` 的 demo/test/help 大体积产物（约 3G）以及各处 `*.bak / *_bak* / *_beifen*` 备份文件。
2. **合并共享脚本**：`metabolome/common/`（19 个 Q350/Q650 共用的 R/sh 脚本），两仪器目录顶层对应文件改为指向 `../common/<file>` 的相对软链接；`transcriptome/Psncloud_tools/trans-plots/12_Static_Volcano/.../myFonts` 6 个字体改为软链到 `10_trend/input/myFonts`。
3. **补全/修复**：`atac/human_function.R` 用完整版替换 debug 片段；`atac/signac.R`、`atac/run_atac.py` 的 `/PERSONALBIO/...` 绝对 source 路径改为按脚本目录相对定位；`癌症聚类预后流程` 把 `111/` 和 `Ref/` 里 `src/` 缺的模块/函数并入 `src`，`RScript.R` 的 `init` 步骤改为复制脚本自身 `src/`，并写 `MISSING.md` 列出快照中真正缺失的模块和外部硬编码依赖。
4. **归类写文档**：11 个项目各一份 `README.md` + 本总地图 + `sc/SRC_vs_R_lib.md`。
5. **二次瘦身（同日，`rm` 不可恢复，日志 `~/.Trash/CODEHUB_WORKFLOWS_20261231/PURGED_20261231.log`）**：`resources/` 7.2G→1.0G、`sc/ScriptManager/lib` 1.4G→615M，共再删 7.0G，整个 `workflows/` 12G→5.3G。删的是：无 fasta 的 `Homo_sapiens_GRCh38.98` 索引残件(2.4G)、Rosa 可重建的 hisat2 索引与 blast XML 中间产物(2.7G)、公开可下的 `qiime2`(PR2/SILVA 分类器)/NCBI taxonomy dmp/UniProt swissprot 与其 diamond 库(1.4G)、lib 里的 `enrichment.tar`、旧 `PathwayDB`、重复 obo、捆绑的第三方 R 包目录、旧报告模板与示例产出(0.75G)。详情与恢复方式见 `resources/README.md`、`sc/README.md` 及本文件第 6 节。
6. **仍保留未动**：`GSON/`(53M，KEGG 离线时不好重新生成)、Rosa 的 fasta/GTF/最终注释表、`transcriptome/`(1.8G)、`genome/`(1.0G，主要是 ReportDemo 32 个模板)、`proteome_v3/`(645M)、`sc/`(623M)。
7. **第三次精简（2026-12-31，只保留代码 + 小文件）**：`workflows/` **5.3G → 77M**，`rm` 删除约 4.8G 数据/模板/二进制（日志 `~/.Trash/CODEHUB_WORKFLOWS_20261231/PURGED_20261231.log`）。规则：删除所有数据文件（fasta/fa/gtf/gff/bed/obo/xml/tsv/xls/doc/docx/pdf/png/jpg/svg/字体/rds/db/dump/jar/dll/zip/tar/gz/…）、大 HTML 模板、示例输入输出、报告模板静态资源、KEGG PathwayDB（`sc/ScriptManager/lib/Enrichment/.../PathwayDB` 与 `transcriptome/noref_pipline/New_pipeline/Enrichment/PathwayDB`）、`atac/hg38.annotation.rds`(21M)、`microbiomics` 字体与示例表等；保留 2129 个代码文件（.R/.r/.py/.sh/.pl/.pm/.jl/.slurm/.smk）+ 配置/README/小 JSON；`genome/ReportDemo`、`proteome_v3` 报告 docx、`resources` 数据库均已清掉。各项目 README 里提到的 demo/模板/数据文件按此说明视为已删除，仅作原结构参考。
   - 当前体积：`sc` 21M、`transcriptome` 20M、`proteome_v3` 14M、`genome` 11M、`microbiomics` 5.4M、`metabolome` 3.5M、`resources` 2.1M、`atac` 340K、`癌症聚类预后流程` 180K、`proteomics` 128K、`cell2location` 44K；共 4453 个文件、77M。
   - 误删后重建：`atac/compare_group.tsv` 已按 `signac.R` 要求重建为 2 列带表头的示例（`case/control`），实际使用时替换为真实分组；`resources/Index/config/samples.tsv` 未被 config 引用，未重建。
   - 被删的数据需要时重下/重建（refcfg 基因组、qiime2 PR2/SILVA、NCBI taxdump、UniProt swissprot、KEGG PathwayDB、Rosa 注释中间表等），恢复来源见 `resources/README.md`；Rosa 的 fasta/GTF 等唯一数据若以后要用需从原服务器 `/YZGROUP4/STORAGE/personalbio/...` 取回。

## 需要留意的硬编码/环境相关

- `atac/run_atac.py` 顶部 `GENOME_CONFIG`、`CELLRANGER_ATAC` 以及 `*.slurm` 里的 `/PERSONALBIO/...` 是集群路径；`atac/merge.sh` 和 `Analysis.slurm` 里是具体项目路径。
- `sc/zhaoyunfei/*`、`sc/Cat`、`transcriptome/*`、`genome/*` 的 slurm 脚本普遍含 `/PERSONALBIO/...` 或个人目录绝对路径。
- `癌症聚类预后流程/src/0.config.R` 的 `Code_Center`、`Data_Center` 指向作者本机 `/Volumes/T7/...`。
- `metabolome/Q350|Q650` 顶层软链接假定你仍按原目录结构（同一 `workflows` 树）保存；只拷贝单个仪器目录会断链。
- `resources/refcfg` 里有 2.46G `Homo_sapiens_GRCh38.98`、3.4G `Rosa_multiflora` 等参考索引，按需保留。
