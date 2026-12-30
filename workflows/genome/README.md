# genome —— 基因组组装 / 注释 / 比较 / 重测序脚本与报告模板

## 子目录

| 目录 | 作用 |
|---|---|
| `AutoAnalysis/` | 基因组项目自动分析调度：`ReSeq.py`（重测序分析任务）、`survey.py`（survey/基因组调查）、`auto_analysis_filter.py`、`auto_analysis_survey.py`、`changeTaskStatus.py`、`copy_reseq.py`、`evo_reseq.py`、`summary.py`、`taskManager/`、`command/`、`library/`、`log/`。依赖内部任务系统与数据库。 |
| `ccs_Pipe/` | PacBio subreads → CCS/HiFi 的流程：`pipe_ccs.pl`（主入口，见 `readme.txt`）、`ccs.sh`、`bamStat.sh`、`plot_length.r`、`pacbio_stat_web.jl`、`file_tree_scp.pl`、`Report/` 报告模板。 |
| `ComparativeGenome/` | 比较基因组：OrthoMCL/直系同源（`orthomcl2species.pl`、`orfinder2orthomcl.pl`、`Compare_2run_divtime.r`）、基因家族扩张/收缩（CAFE：`cafetutorial_*.py`、`Run_cafe.sh`、`Check_orthNum_for_cafe.pl`、`Get_orthNum_for_cafe.pl`）、mcmctree 分歧时间（`mcmctree.ctl`、`Run_mcmctree_AAseq.sh`、`wag.dat`）、MAFFT 比对（`mafft.uniq*.pl`）、Venn（`Venn-DNAseq.pl`、`Draw_largeSample_venn.pl`）、注释（`annotation/`）。 |
| `EukCompleteGenome/` | 真核完整基因组（T2T 类）组装 polish/评估：`EukComplete_ass.sh`、`EukComplete_ass_new.sh`、`Euksh2_3cp.sh`、`cov/`、`src/`、project 配置示例。 |
| `EukDraft/` | 真核草图基因组：`pipe_Fungi_Geneprediction.pl`、`pipe-fungi-predict-anno.pl`、`anno-fungi.pl`、`pilon/`（polish）、`Annotation/`、`Survey/`、`GC_depth/`、`Circos/`、`ncRNA_run_v2.py`、`rRNA_run_v2.py`、`Scrip/`/`Script/`、`log_pasa.sh`、`config.txt`。 |
| `GBS/` | 简化基因组（GBS/2b-RAD 类）：`Script/`（`admixture.sh`、`annovar.sh`、`call.sh`、`ASustacks.py`、`bbmerge.sh`、`Assembly_stat_evaluation.pl`、`depth_v2.pl` 等，`Script/China/` 为国内项目变体）。 |
| `ReportDemo/` | 各产品线的**报告 HTML demo/模板**（每个项目类型一个目录，含静态 js/css、图片、表格）。 |

## 本轮整理（ReportDemo 精简）

原 67 个 demo 目录按系列去重：同一系列只保留最新版本，共保留 **32 个**（628M → 291M）：

`Bacclone_v2`、`BacCompleteGenome_ONT_any_v2`、`BacCompleteGenome_ONT_asm_v2`、`BacCompleteGenome_ONT_v4`、`BacCompleteGenome_pb_any_v2`、`BacCompleteGenome_pb_asm_v2`、`BacCompleteGenome_pb_HIFI_v2`、`BacCompleteGenome_pb_v4`、`BacDraft_any`、`BacDraft_ass_v2`、`BacDraft_v5`、`Fungi_Draft_any_v3`、`Fungi_Draft_v5`、`Fungi_ONT_v3`、`Fungi_pb_v3`、`Meth`、`Mg_2`、`Mg_QC_ONT_2_3_v2`、`Mg_QC_ONT_3`、`Mg_QC_Pb_2_3_HIFI_v2`、`Mg_QC_Pb_2_3_v2`、`Mg_QC_Pb_3`、`Mg_QC_Pb_HIFI_3`、`Mg_TDNA`、`Plasmid_asm`、`Reseq_Mg`、`Reseq_Mg_Pb`、`Tellseq_v3`、`Virus_Phage_asm_no`、`Virus_Phage_asm_v2`、`Virus_Phage_any`、`Virus_Phage_all_no`

其余 35 个旧 demo 及 `ReportDemo/Mg_QC_ONT_3/bak`、`ReportDemo/Fungi_Draft_any_v3/bak20220914`、`Reseq_Mg_Pb/Report_Mg_ToTal/static/js/tables.js.bak` 已移入废纸篓。被删 demo 清单见 `~/.Trash/CODEHUB_WORKFLOWS_20261231/moved.log`。

## 注意

- `AutoAnalysis`、`ccs_Pipe`、各 `*.sh`/`*.pl` 大量写死 `/PERSONALBIO/...`（python 路径、数据库、脚本目录、报告模板目录），仅作参考或需要批量替换。
- `EukDraft` 下有 `bak.pipe_Fungi_Geneprediction.pl`（文件名以 bak 开头但仍是流程脚本，未动）。
- `GBS/Script/China`、`EukDraft/Annotation`、`EukDraft/Circos` 本轮未整理，保持原样。
