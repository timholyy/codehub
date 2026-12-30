# R 代码库（2026-12-31 整理后）

团队可复用的 R 函数库 + ZGXCode 参考库。原目录是 `Victor/`、`CuiyeCode/`、`Jot/`、`SimbaCode/`、`ZGXCode/`、`_legacy_from_old/` 六套个人目录混放（381 个 .R），已经按「保留有用的、合并重复的、删掉废的」重排。

## 结构

```
R/
├── lib/                 ← 团队函数库（65 个 .R，按主题分 9 个子目录）
│   ├── 00_config.R      全局路径变量（先加载）
│   ├── 00_core.R        公共基础函数：mkdir/check_dir/export(plotout)/color_fun1~3/swr/transid/unique_exprs
│   ├── load_lib.R       一键加载入口（source 这一个文件即可）
│   ├── survival/ (16)   KM、Cox、lasso/模型验证、ROC、森林图、诺莫图、校准曲线…
│   ├── bulk/ (14)       表达矩阵处理、GEO/TCGA/Xena、limma、富集、gmt 匹配、甲基化、oncoPredict…
│   ├── clinic/ (7)      临床特征分布/相关性绘图、临床清洗、免疫治疗队列、数据中心多数据集验证…
│   ├── wgcna/ (4)       WGCNA 质控/软阈值/建网/模块基因
│   ├── ml/ (4)          LASSO / RF / SVM 特征筛选、ConsensusClusterPlus 分型 + KM
│   ├── scrna/ (9)       Seurat QC/UMAP、DoubletFinder、monocle2、CellChat、SingleR、CSI 分析
│   ├── immune/ (2)      免疫得分、免疫特征模块
│   ├── plot/ (5)        Box_in_One_p、热图、QC 图、堆积图、CNV 图
│   └── io/ (1)          cbioportal 临床下载（cgdsr）
├── scripts/
│   └── monocle2_cli.R   命令行版 monocle2（getopt 参数，不在 lib 里自动加载）
├── data/
│   └── previous_name.RData   样本/数据集别名替换表（datacenter_validation 用）
├── ZGXCode/             ← ZGX 参考库（268 个 .R，保留原 0.LibData/1.IO/2.Bioinformatics/3.DataScience/4.Plotting 结构）
├── INDEX.md             全部文件的「函数 | 文件 | 说明」速查表（脚本自动生成，2026-12-31）
└── README.md
```

## 怎么用

```r
# 一把加载：config + core + lib 全部 9 个主题目录（加载到 globalenv）
source("/Users/tim/Downloads/CODEHUB/R/lib/load_lib.R")

# 只用一个文件时（先保证 00_config.R 与 00_core.R 已 source）
source("/Users/tim/Downloads/CODEHUB/R/lib/00_config.R")
source("/Users/tim/Downloads/CODEHUB/R/lib/00_core.R")
source("/Users/tim/Downloads/CODEHUB/R/lib/survival/uni_multi_cox.R")

# 找函数：查 INDEX.md，或
grep("uni_multi_cox", readLines("R/INDEX.md"), value = TRUE)
```

### 全局配置变量（`lib/00_config.R` 定义，均可用环境变量覆盖）

| 变量 | 含义 | 默认值 |
|---|---|---|
| `CODEHUB_HOME` | CODEHUB 根目录 | `/Users/tim/Downloads/CODEHUB` |
| `CODE_CENTER` | R 代码库根目录 | `$CODEHUB_HOME/R` |
| `CODE_DATA` | 代码库配套数据（`previous_name.RData` 等） | `$CODE_CENTER/data` |
| `DATAHUB` | 基因集等公共数据库根目录（`CODEHUB_DATAHUB` 覆盖） | `$CODEHUB_HOME/data` |
| `Data_Center` | 数据中心（TCGA/GEO 表达与临床、注释 gtf 等，`CODEHUB_DATA_CENTER` 覆盖） | `$DATAHUB/Data_Center` |

> 函数里原来写死的 `/Pub/Data/Data_Center/...`、`/Pub/.../msigdb...gmt`、gencode.v38 gtf 等默认路径都改成了读这几个变量；在公司服务器上跑之前，把 `00_config.R` 顶部（或环境变量）指到你本机的实际目录即可。

## 本次整理做了什么

### 1. 删除（49 个 .R，全部在 `~/.Trash/CODEHUB_R_20261231/` 有备份）

- 整目录 `_legacy_from_old/`（21 个 R + gene_map.RData；其中两个 MR 学习 notebook 先拷到 `learning/MendelianRandomization/`）
- 根 `characteristics_plot_by_group.R`、`Victor/characteristics_plot_by_group.R`（旧版，被 CuiyeCode/Jot 版本取代）
- `Jot/`：`ZJmonocle2.R`（旧 monocle2，被 Victor/monocle2.R 取代）、`v_immunotherapy.R`、`v_characteristics_plot_by_score.R`、`v_datacenter_validation.R`（均为 v_ 前缀旧版）
- `CuiyeCode/`：`clinical_pro.R`、`GEO_datapro.R`、`datacenter_validation_old.R`、`datacenter_validation_PCA.R`（旧版）
- `CuiyeCode/TmpCode/` 11 个草稿：`correct_batch_harmony`、`seurat_cluster`、`seurat_cluster_core`、`seurat_cluster_feature_plot`、`seurat_filter`、`seurat_qc`、`seurat_summary_10x`、`cellchat_patterns_plot`（与 ZGXCode 重复且不完善），以及 `seurat_create` / `seurat_normalize` / `cellchat_network_plot`（先合并其增强点再看，见下）
- `ZGXCode/`：`4.Plotting/ggplot2/theme_light_rotate45.R`、`1.IO/DataDownload/GEO/GEO_tinyarray.R`、`1.IO/DataDownload/TCGA/download_TCGA_hg38.R`、`4.Plotting/Circos/tmp/`（含全注释无函数的 `circos.source.R`）、`model_with_immunotherapy.R`、`index.html`（旧 myLib 生成，改用 INDEX.md）
- 小写扩展名的旧文件：`ZGXCode/2.Bioinformatics/BasicTools_MACS/macs.old.r`（MACS 1.4 旧版，已被 MACS2 两个文件取代）；同名系列 `4.Plotting/Timeline/drug_timeline.1.16.r` 统一改名为 `drug_timeline.R`（内容保留）
- 压缩包：`ZGXCode/2.Bioinformatics/Bulk_Transcriptome/scRNA_pipeline_dragon.tar.xz`、`Bulk_Metabolomics/metab_liwang.zip`（解压为 `metab_liwang/` 5 个脚本后删 zip）

### 2. 合并（10 组 → `lib/00_core.R` + `lib/`）

- `Victor/file.R` + `Victor/export.R` + `CuiyeCode/color_fun.R` 等 6 个文件合并成 `lib/00_core.R`：
  `mkdir()`、`check_dir()`（SimbaCode 别名）、`export()`（`plotout` 作为别名保留）、`color_fun1~3`、`swr()`、`transid()`、`unique_exprs()`
- 6 个源文件已移入 `~/.Trash/CODEHUB_R_20261231/merged_into_core/`
- `lib/plot/Box_in_One_p.R` 里重复定义的 `color_fun1` 已删（统一用 `00_core.R` 的）
- `CuiyeCode/TmpCode` 增强点并入 ZGXCode：
  - `seurat_create()` 新增 `r_project=`（直接传已读入的矩阵对象）
  - `seurat_normalize()` 新增 `npc / group.by / col / JackStraw_method / mean.cutoff / dispersion.cutoff`，补上高变基因散点图与 ElbowPlot，结尾调用 `seurat_umap_tsne()`（无则退回 `RunUMAP()`）；`col` 默认 NULL，若已加载团队库自动取 `color_fun3`，不再硬依赖团队库
  - `cellchat_network_plot()` 的信号主导散点图加了 `y=x` 虚线，heatmap 补 `print()`

### 3. 修改（P0/P1）

| 文件 | 修改 |
|---|---|
| `lib/clinic/characteristics_plot_by_group.R` | 函数统一命名为 `characteristics_plot_by_group`（原 `v2_characteristics_plot_by_group`），函数内 `library(tidyverse/magrittr)` |
| `lib/clinic/characteristics_plot_by_score.R` | 新增 `Score_lab` 参数，`dir.create` → `mkdir()` |
| `lib/clinic/ClinicalFeatures_plot.R` | 去 `v_` 前缀；`aes_string` → `aes(.data[[...]])`（字符串 aes 已废弃） |
| `lib/clinic/datacenter_validation.R` | 新增 `no_roc_pheatmap=TRUE` 透传；`/Pub/Data/Data_Center` → `Data_Center`；`od=` → `outdir=`（原写法会 unused argument 报错）；`previous_name` 改函数内按需 `load(file.path(CODE_DATA,...))`，删掉文件末尾顶层 `load()` |
| `lib/bulk/datacenter_TCGA_pro.R` | 两处 `/Pub/...` load 路径 → `Data_Center`（`TCGA_secondary/data_survival`、`TCGA/TCGA-<cancer>/data_exprs_FPKM.RData`） |
| `lib/bulk/get_map.R` | gtf 默认路径 → `file.path(Data_Center, "Annotation/gencode.v38.annotation.gtf")` |
| `lib/bulk/key_match_path_ingmt.R` / `path_match_gene_ingmt.R` | gmt 默认路径 → `file.path(DATAHUB, "GeneSet/MsigDB/v7.5.1/msigdb.v7.5.1.symbols.gmt")` |
| `lib/bulk/oncoPredict_calcPhenotype.R` | `setwd(od)` 后用 `on.exit(setwd(old_wd))` 还原工作目录 |
| `lib/survival/genelist_hr_plot.R` | `under_file` 默认 `NULL` 并在函数开头 `stop()` 提示必填，去掉 `/Pub/...` 写死默认值 |
| `lib/plot/Box_in_One_p.R` | `aes_string`/`get0()` → `.data[[...]]`；`stat_compare_means(aes(group=.data[[..]]), label="p.signif")`；`stat_summary` 用 `fun="mean"`+`linewidth`；`Cor_OneAndMore()` 真正使用 `key_in_df1df2` 参数（原来硬编码 `Sample` 列）并删 3 行调试输出 |
| `scripts/monocle2_cli.R` | 去掉写死的 shebang，`using(...)`（libr 包）→ `library()` |
| `ZGXCode/0.LibData/myLib.R` | 默认 `root=getwd()`、`out_html=NULL`；`write.table(res, out_xls)` 不再忽略参数写死 `res.xls` |
| `ZGXCode/0.LibData/check_package_support.R` | 默认 `codelib_home=getwd()` |
| `ZGXCode/model_evaluation.R` | 去掉 `source("/Pub/Users/fuxj/.../vis_roc_time.R")`，改用 `timeROC::timeROC` 直接算 1/3/5 年时依赖 ROC 并 ggplot 出图；文件从 ZGXCode 根移到 `2.Bioinformatics/Analysis_Survival/` |
| `ZGXCode/use_AUCell.R` | ZGXCode 根 → `2.Bioinformatics/Analysis_SCT/cell_anno/` |
| `ZGXCode/3.DataScience/StatisticTest/MutClassChisq .R` | 文件名去空格 → `MutClassChisq.R` |
| `ZGXCode/3.DataScience/.../tapplyMeanbarplot.R` | 去掉外部 `source("/pub6/temp/.../Order_ggplot.R")`，改用等价基础 R 排序 |
| `ZGXCode/1.IO/compress.R`、`decompress.R`、`BasicTools_Bedtools/bam2bed.R`、`BasicTools_MACS/chirp.pipeline.R` | `setwd()` 后加 `on.exit(setwd(old_wd))` |
| `ZGXCode/.../3.Quantification/quantify_kallisto.R` | 与 salmon 版同名不同实现的 `transcript2gene.quant` → 改名 `transcript2gene.quant_kallisto`（salmon 版保留原名，并在注释里互相指路） |

### 4. 校验

- 全部 334 个 `.R` 用 R 4.6 `parse()` 通过（0 语法错误）
- `source("lib/load_lib.R")` 实测通过：加载 64 个函数文件、89 个顶层对象，lib 内无重名对象、除 `load_lib.R` 外无顶层 `source()` 调用

## 已知遗留（不影响使用，按需再改）

- `ZGXCode` 是参考库、不自动加载；里面仍保留作者习惯的默认参数（`/home/zgx/...`、`/pub5/...`、`~/RCodes/CodeLib`、`~/Data/GEO/...`、`/IJob/...`），调用时显式传参即可
- `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/*.R`（新解压）开头有 `libSources <- list.files("~/RCodes/CodeLib", ...)` 的引导代码，按需改路径
- 少数 ZGXCode 文件正文整段被注释（只是草稿/示例），在 `INDEX.md` 里「函数」列为空，如 `SurvAnalysis_multi.R`、`metab_liwang/*`、`my_table1.R`
- `ZGXCode/1.IO/checkDir.R` 的 `checkDir()` 与团队 `00_core.R` 的 `check_dir()` 是两套名字，互不冲突，按需选用
- 包安装不自动做：`ZGXCode/0.LibData/check_package_support.R` 只做检查，函数里出现 `install.packages` 的地方实际都在注释里

## 回滚 / 找回被删文件

```
~/.Trash/CODEHUB_R_20261231/
├── deleted_files_001525.tar   整理前整个 R/ 的 tar 备份（2.9M）
├── deleted/                   被删文件（按原相对路径，如 deleted/CuiyeCode/TmpCode/seurat_normalize.R）
└── merged_into_core/          合并进 00_core.R 的 6 个源文件
```

恢复单个文件：`cp ~/.Trash/CODEHUB_R_20261231/deleted/CuiyeCode/TmpCode/xxx.R 目标路径`；整体回滚：`tar -xf ~/.Trash/CODEHUB_R_20261231/deleted_files_001525.tar -C 目标目录`。
