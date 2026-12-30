# transcriptome —— 转录组（有参/无参、miRNA/circRNA/lncRNA、BS-seq、Iso-Seq、云平台工具）

## 子目录速查

| 目录 | 类型 | 说明 |
|---|---|---|
| `RNASeq_Filter/` | **有参 mRNA 过滤+报告（最新版）** | `auto_process.py`（主控）、`auto_process2.py`、`auto_process_report.py`、`auto_process_no_remove_rRNA.py`、`auto_process_bigSample.py`、`autoReport.py`、`create_json.py`、`data_check.py`、`Fastp_Filter.py`/`Fastp_Filter_multiJob.py`、`merge_summary.pl`、`reads_count.summary.sh`、`rRNA_remove.py`、`miRNASeq_checkAdapter_Filter.py`、`send_email*.py`、`BGI_filter/`、`BS_filter/`、`Data_final_Check/`、`info.json`、`sbatch.sh`、`WGCNA.md`。 |
| `Ref_NoRef_auto/` | 有参/无参自动建库与调度 | `Ref/`：`auto_cloud_analysis.py`（有参云分析入口）、`project_info_process5/6.py`、`ClassifyRawdataToSampleID.pl`、`rRNA_remove.py`、`run_fastqc.pl`、`map_rRNA.pl`、`genome_20230308_yangzi.txt`、`Ref_Genome_Info/`（`Genome_info*.db` 基因组信息库及历史快照）、`09_TFs/`；`NoRef/`：`auto_NoRef_v1.py`（无参入口）、`autoReport.py`、`data_check.py`、`rRNA_remove.py`、`venn.ready.sh`、`run_fastqc.pl`；顶层 `sbatch.sh`。 |
| `noref_pipline/New_pipeline/` | **无参转录组主流程（Snakemake/Perl）** | 主控 `RNASeq_Denovo_Main_v9_slurm.pl`（最新，v3~v8 旧版已移入废纸篓）；子模块目录：`QC`、`Assembly`（Trinity + `Get_Unigene.pl`、`Assembly_stat.pl`、`split_fa.pl`）、`Expression`、`DEG`、`Heatmap`、`Enrichment`（714M→约364M，含数据库）、`GSEA`、`TF`（406M TFDB）、`PPI`、`Annotation`、`SNP`、`SSR`、`Upset`、`NO_ref_smk/`、`Quick_Qsub.pl`、`config.txt`、`Defualt_set.txt`。 |
| `RnaSeqFilter_auto/` | 多产品线自动过滤/建表（Perl） | 主入口 `RnaSeqFilter_auto.pl`，子目录 `mRNASeq`、`lncRNASeq`、`miRNASeq`（含 `miRNASeqFilter.py`）、`CircRNA`、`CHIPSeq`、`RIPSeq`、`DNA_meath`、`QuanSeq`、`Protokaryon`、`mytool`。 |
| `AutoProcess_wlp/` | 历史自动分析脚本（按组学分） | `Expression/`（`DESeq_Anno.pl`、`SUB_DESeq.pl`、`SUB_expression.pl`）、`miRNA/`、`miRNA_target/`、`circRNA/`、`Prokaryote/`、`Genome/`、`Target_Annotation/`、`wanglp_miRNA_script/`。已删 `miRNA/help`（2.9G）等大体积产物。 |
| `BSSeq_script/` | 全基因组甲基化（WGBS/BS-seq） | `BS_Main_Process/`（含 `BS_Snakemake/`）、`Bismark` 统计（`bismark_map_stat.pl`、`bismark_mbias_plot.pl`）、`BS_conversion`、`call_methylated_site.pl`、`Chr_Methylation_stat`、`Circos`、`Correlation`、`Coverage`、`DMR_analysis`、`genomeRegion`、`single_site_methylation`。 |
| `Pb_IsoSeq/` | PacBio Iso-Seq 全长转录组 | `Isoseq3_stat`、`Isoseq_ref`、`SQANTI`、`Annotation`、`AS`、`APA`、`Fusion`、`LncRNA`、`Circos`、`collasped_stat`、`proovread.BaseQuality.barplot.r`，`README.md`。 |
| `Psncloud/` | 云平台（Psncloud）转录组分析主代码 | `transcriptome/analysis/`（`1_*`~`8_*` 步骤目录：QC、assembly、annotation、expression、diffExp…）、`src/`（`ParseDirTree.pm`、`refmRNA/`、`refmRNA.directory.txt`）、`CollectResultFromProjectDir.pl`、`LocalResultToPsnclout.pl`、`checkFile.pl`、`ListDirFromTree.pl`、`annotation.tsv`、`gene2pathway/`。 |
| `Psncloud_tools/trans-plots/` | 云平台交互式/静态作图模板（13 个主题） | `0_example_code`、`1_heatmap`、`2_DEG`、`3_Volcano`、`4_PCA`、`5_Cor`、`6_bar_diagram`、`7_goEnrichment`、`8_keggEnrichment`、`9_GSEA`、`10_trend`、`11_diffExp`、`12_Static_Volcano`、`13_PPI_net`，每个含 `input/` 示例与绘图脚本。`12_Static_Volcano/example/input/myFonts` 的 6 个字体已改软链到 `10_trend/input/myFonts`。 |
| `Buchong/` | 补充分析零散脚本/笔记 | `拆分长染色体`、`去核糖体过滤`、`节律和余弦分析`、`DESeq2多组比较.txt`、`rMATS可视化.txt`、`使用脚本发现的问题.txt`、`补充分析总结.txt`。 |
| `other_Script/` | 其它零散工具 | `make_annotation_fungi.pl`、`ReadMe`。 |

## 本轮整理记录

### 删掉的重复/旧版

- `RNASeq_Filter_v1/`（旧版；独有较新的 `miRNASeq_checkAdapter_Filter.py` 已复制到 `RNASeq_Filter/`）、`RNASeq_Filter/RNASeq_Filter_Old_v1/`。
- `noref_pipline/New_pipeline/RNASeq_Denovo_Main_v3.pl ~ v8.pl`、`v7_psnpublic.pl`（保留 `v9_slurm.pl`）。
- `Ref_NoRef_auto/Ref/old_version/`、`Ref_NoRef_auto/NoRef/bak/`。
- `Pb_IsoSeq/bak/`、`BSSeq_script/BS_Main_Process/BS_Snakemake/bak/`。
- 大体积 demo/test/help 产物：`AutoProcess_wlp/miRNA/help`(2.9G)、`circRNA/{Results,Results2,bin.zip,mapper.log_*}`、`circRNA.zip`、`miRNA_target.zip`、`AutoProcess_wlp/wanglp_miRNA_script/{report,sRNA.tar.gz}`、`Psncloud/{test,demo}`、`Psncloud/transcriptome/demo`、`noref_pipline/New_pipeline/Enrichment/test`(342M)、`RnaSeqFilter_auto/Pro_Filter_report.zip`、`Psncloud_tools/trans-plots/9_GSEA/output_bak`。
- 所有 `*.bak / *_bak* / *_bak2023xxxx` 备份文件（如 `Circos.py_bak*`、`heatmap_name.R.bak20211111`、`4.6_PCA_plot.R.bak`、`5.1_diffExp_analysis.py_bak20230706`、`input.pm_bak2`、`auto_process.py_bak20230427`、`autoReport_bak.py`、`WGBS.md_bak`、`DESeq_Anno.pl.bak`、`post_RP_bak.pl`、`PROGRAM_Protist_v1.pl_bak`、`sRNA_novel_miR_annotation.pl.bak`、`Genome_info.db_bak`、`rRNA_remove.py_bak`、`auto_NoRef_v1.py_20230404`）。

以上均在 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/transcriptome/...`。

### 合并

- `Psncloud_tools/trans-plots/12_Static_Volcano/example/input/myFonts` 中与 `10_trend/input/myFonts` 相同的 6 个字体（52M→11M）改为相对软链接；`10_trend` 原字体保留（两处 `.conf` 的 `FontPath` 都引用）。

## 注意

- `Psncloud/transcriptome/analysis/*`、`Psncloud_tools`、`Ref_NoRef_auto`、`RNASeq_Filter`、`noref_pipline` 中各 Perl/Python 脚本大量写死 `/PERSONALBIO/...`、`/PUB/...` 路径与 `$Bin` 相对调用混用，重现时需按 README/配置改路径。
- `RNASeq_Filter/README.md` 已补充为真实 README（原文件为 0 字节）。
- `noref_pipline` 只保留 `New_pipeline/`（没有其它子目录）。
- `Ref_NoRef_auto/Ref/` 中的 `genome_20230308_yangzi.txt`、`Ref_Genome_Info_20230308.txt`、`Ref_Genome_Info/db/Genome_info_20230308.db` 等带日期文件是基因组信息库快照/数据（非备份代码），保留。
