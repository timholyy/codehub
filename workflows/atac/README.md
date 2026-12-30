# atac —— 单细胞 ATAC 流程（cellranger-atac + Signac）

## 流程概览

1. **原始数据准备**：`raw_fastq.txt`（样本→原始 fastq 列表）、`sample_info.txt`、`sample.txt`、`compare_group.tsv`（分组比较表）。`PrepareFastq.slurm` / `Format.slurm` / `merge.sh` 用于把原始测序文件按 cellranger 要求整理/改名/合并到 `1.raw_data/<样本>/`。
2. **cellranger-atac**：`run_atac.py` 按 `--step` 调度：
   - step 1 生成并提交 `cr.A.slurm` / `cr.B.slurm`（`cellranger-atac count`，按批）与 `qb.slurm`（QC 汇总）；
   - step 2 `Agg.slurm`（`cellranger-atac aggr` 合并多样本）；
   - step 3 `Format.slurm`（整理 cellranger 输出目录结构）；
   - step 4 `Analysis.slurm` → `signac.R`（Signac 质控、TF-IDF/LSI 降维聚类、差异 peak、分组比较、富集分析、报告）。
3. **下游**：`signac.R` 读取 `profile.R`（绘图/通用函数）、`enrichment.r`（GO/KEGG/peak 注释富集）、`human_function.R` / `mouse_function.R`（人/鼠物种函数）。
4. `Script/` 是上述 slurm/sh 模板的副本（`Agg.slurm`、`cr.A1.slurm`、`cr.A2.slurm`、`qc.slurm`、`format.sh`、`Report/` 等），以及 `Script/Report/` 报告模板。

## 文件说明

| 文件 | 作用 |
|---|---|
| `run_atac.py` | Python 主入口（argparse：`--sample_info --sample --datamanage --species --batch --contract --partner --workdir --step --groupcompare`） |
| `utils.py` | `run_atac.py` 的辅助函数（路径、json、slurm 生成） |
| `signac.R` | Signac 分析主脚本（原 `scATAC` 部署目录中的同名脚本，现为唯一版本） |
| `profile.R` / `enrichment.r` | 通用分析/绘图函数、富集分析函数 |
| `human_function.R` / `mouse_function.R` | 人/鼠基因注释与功能函数 |
| `hg38.annotation.rds` | hg38 基因注释（Signac 用，21M） |
| `*.slurm` | 各步骤提交脚本模板（含硬编码路径，见下） |
| `merge.sh`、`raw_fastq.txt`、`sample_info.txt`、`sample.txt`、`compare_group.tsv` | 示例/项目配置 |

## 已做的整理

- 删除 `0_qb.slurmx`、`0.shx`、`RunQC.1760605.err/.out`、`scATAC.err/.out` 等日志/误命名文件。
- `human_function.R` 原为 107 行 debug 片段，已替换为完整 454 行版本（原文件名 `human_function copy.R`）。
- `signac.R` 中 `source("/PERSONALBIO/.../profile.R|enrichment.r|human_function.R|mouse_function.R")` 改为按脚本所在目录相对 `source()`。
- `run_atac.py` 中 `sys.path.append('/PERSONALBIO/.../scATAC')` 与 `Rscript /PERSONALBIO/.../signac.R` 改为 `SCRIPT_DIR` 相对定位；代码已通过 `python ast.parse`。
- `sc/SRC/scATAC` 与本目录是同一流程的另一份部署拷贝（仅路径不同），已整体移入废纸篓，本目录为唯一位置。

## 注意（仍需按环境修改的硬编码）

- `run_atac.py` 顶部：`GENOME_CONFIG = "/PERSONALBIO/work/.../stdpipe_ATAC/atac.ref.json"`（物种→参考基因组目录映射）与 `CELLRANGER_ATAC = "/PERSONALBIO/.../cellranger-atac-2.1.0/bin/cellranger-atac"`。
- `qb.slurm`、`Analysis.slurm`、`Script/*.slurm` 中的 `/PERSONALBIO/...` 路径；`merge.sh`、`Analysis.slurm` 内为具体项目 `PN20230703026` 的路径和依赖 jobid。
- `signac.R` 中 `source("profile.R")` 等价写法已修正，但参数 `--input_path/--output_path/--sample_info` 仍要传对（`Analysis.slurm` 里是 `summary`、`sample_info.txt`）。
