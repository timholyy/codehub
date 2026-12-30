# resources —— 共享参考数据库、注释库与建索引流程（仅保留代码/小配置）

2026-12-31 第三次精简后：**7.2G → 2.1M**。数据库/索引/序列/字体等数据全部 `rm` 删除（日志 `~/.Trash/CODEHUB_WORKFLOWS_20261231/PURGED_20261231.log`），只留代码与小配置。

## 现在保留什么（`du -sh`）

| 路径 | 大小 | 内容 |
|---|---|---|
| `GOKEGG/` | 828K | `build.genome.sh` 建库脚本、`Statistic_of_supported_species.csv`、`acb/`（Acinetobacter baylyi 的 GO/KEGG 注释小文本与 gtf/fna 之外的小文件） |
| `refcfg/` | 580K | 仅剩各物种 `refCfg.ini` 路径配置模板 + `Rosa.../09_TFs/TF.out.txt` 等小文本 |
| `mmseqs2/` | 488K | `fungene/` 小脚本/索引说明、`mmseqs2.tree` |
| `Index/` | 212K | Snakemake 建索引流程：`Snakefile`、`workflow/ref.smk`、`star_index.py`、`gtftools.py`、`gene_info.py`、`gtf.yml`、`config/config.yaml`、`smk.yml`（基因组 blacklist bed 已随数据删） |
| `nt/` | 16K | 仅 `nt.tree` |
| `GSON/`、`qiime2/`、`mmseqs2/{names,nodes}.dmp`、`refcfg` 各物种数据 | — | 已删（见下） |

## 已删的数据与恢复方式

| 已删 | 大小 | 恢复方式 |
|---|---|---|
| `refcfg/Homo_sapiens_GRCh38.98/` | 2.4G | 原本就只有 bowtie2/hisat2 索引残件、没有 fasta；需要时整套重下 GRCh38，用 `Index/` 重新建索引 |
| `refcfg/Rosa_multiflora_v1.0/`（fasta、GTF、annoDB、PPI、注释表、hisat2 索引）及 Oryza 数据 | 929M | 月季参考基因组整套数据，需从原服务器 `/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/refcfg/` 取回；GTF 可用同目录 GFF/Ensembl 重建 |
| `qiime2/` | 627M | PR2 18S（PR2 官网/qiime2 data resources）、SILVA 16S 分类器（qiime2 data resources）、HOMD/MaarjAM |
| `mmseqs2/names.dmp`、`nodes.dmp` | 383M | NCBI taxdump（ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz） |
| `GOKEGG/swissprot.gz`、`acb/swissprot.dmnd`、acb 的 fasta/gtf/dmnd | 400M+ | UniProt Swiss-Prot + `diamond makedb`，`build.genome.sh` 可按物种重建 |
| `GSON/*.gson` | 53M | clusterProfiler `gson_KEGG()` / `gson_GO()` 重新生成（需联网） |

## 注意

- `refCfg.ini` 里为原服务器 `/YZGROUP4/STORAGE/personalbio/...` 路径；`Index/config/config.yaml` 为 `/home/data/wd/victor/...`，运行前都要改成本机路径并补回参考数据。
