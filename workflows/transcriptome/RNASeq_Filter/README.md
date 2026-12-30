# RNASeq_Filter —— 有参转录组数据过滤与自动报告

主控入口 `auto_process.py`（optparse，读取项目 `info.json`）：

1. `Fastp_Filter.py`（或 `Fastp_Filter_multiJob.py`，多任务版）做 fastp 去接头/质控，`run_fastqc.pl` 做 FastQC，按 `RawData/`、`CleanData/` 建软链；
2. `rRNA_remove.py` 去 rRNA（`auto_process_no_remove_rRNA.py` 为不去 rRNA 的变体），`BGI_filter/`、`BS_filter/` 为不同建库类型的过滤分支；
3. `miRNASeq_checkAdapter_Filter.py` 为 miRNA 文库接头检查/过滤（从已删除的 `RNASeq_Filter_v1` 并入的新版）；
4. `data_check.py`、`Data_final_Check/` 做数据检查，`create_json.py` 生成云平台分析用 json；
5. `autoReport.py` / `auto_process_report.py` 生成过滤报告，`merge_summary.pl`、`reads_count.summary.sh` 汇总，`send_email*.py` 发邮件；
6. `auto_process2.py`、`auto_process_bigSample.py` 为不同项目类型的变体入口；`sbatch.sh` 为提交模板；`WGCNA.md` 为 WGCNA 备注；`info.json` 为项目信息示例。

## 注意

- 脚本顶部写死 `/PERSONALBIO/work/datamanage/Datum/transcriptome/202*/*/`、`/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/RawdataQC/RNASeq_Filter/` 等路径，换环境需改。
- 原 `RNASeq_Filter_v1/`、`RNASeq_Filter_Old_v1/` 已移入 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/transcriptome/`。
