# proteome_v3 —— 蛋白质组 3.x（注释 + 统计作图 + 网页版报告）

四个子目录分别对应生产流水线里的四段，版本号见目录名：

```
proteome_v3/
├── Pro_3.1.4.20230523/      # 搜库后的全套注释（nomap）：GO / KEGG / PPI / 结构域 / 修饰 / 聚类 / 提取 fasta 等
├── Statistics_CurrentVersion/ # 各产品线统计作图脚本总集（当前最新版）
├── Pro_Report_v2.2.2.20230425/  # 网页版报告生成（Python + 模板）
└── Pro_ResultDir_v2.2.3.20230523/ # 结果目录/报告附件文件夹模板与重组脚本、材料方法 docx
```

## Pro_3.1.4.20230523/nomap/

入口：`Pro_3.1.4.20230523.sh`（getopts 参数：`-f prefix -i id -d db_path -s species -t type_species -p nthread -c cluster_num -n noenrich -m domain -o cello`）。
`program_path=$(dirname $0)`，以脚本自身目录解析所有组件。

| 子目录/文件 | 作用 |
|---|---|
| `GO/` | `go_annotation.sh` → `unirpot_mapping.R`（Uniprot ID→GO）、`go_analysis.R`、`golevel2.R`、`goUD.R`、`topGO.R`、`enrichment_go.R`、`creat_go.pl`、`merge_annot.pl`、`extract_fasta.pl`、`standard_species.txt` |
| `KEGG/` | `kegg_annotation.sh`（KEGG 注释/通路映射/富集） |
| `domain/`、`Motif/`、`MoMo/` | 蛋白结构域、motif、MoMo 预测 |
| `PPI/` | 蛋白互作注释 |
| `Cluster/`、`cello/` | 聚类（COG/功能分类）、CellO 细胞类型注释 |
| `shotgun/` | shotgun（非修饰）蛋白注释 |
| `DAG/`、`annotationfile.R`、`extract_allfasta.py` | 注释表整理、DAG 相关、全部 fasta 提取 |
| `Pro_v3.1.3.20210207.docx`、`motif和PPI注释流程.pdf` | 流程文档 |

### 已删的内嵌旧版（都在废纸篓）

- `nomap/Statistics`（186M）、`nomap/ProReport`（52M）、`nomap/Pro_resultDir`（95M）：分别是 `Statistics_CurrentVersion/`、`Pro_Report_v2.2.2.20230425/`、`Pro_ResultDir_v2.2.3.20230523/` 的旧内嵌副本，主入口 `Pro_3.1.4.20230523.sh` 不引用。
- `nomap/KEGG_old`、`nomap/GO/unirpot_mapping_old.R`（未被引用；`GO/go_annotation.sh` 用的是 `unirpot_mapping.R`）。

## Statistics_CurrentVersion/（394M，最新超集）

按产品线分目录：`DIA`、`DIA-Phospho`、`Labelfree`、`Labelfree-Modification`、`TMT-Modification`、`Shotgun`、`Shotgun-Modification`、`Shotgun-onlyGO`、`Peaks`、`Pro-Modification`、`Pro-Meta-Cloud`、`PD14iTRAQTMT`、`PD24TMT16plex`、`OLink`、`Cello`、`Normalization`、`GSEA`、`KEGGmap`、`keggHL2400`、`WGCNA`、`Noreport`、`CloudCopy`。

每个目录里是该产品线的 R 统计/作图主脚本（例如 `DIA/DIA_SNS_Sta_new3dPCA_MC.R` 等 6 个 DIA 版本、`Labelfree/LabelfreePipeline_v2.2.1.201028.R` 等）。与原 `Pro_3.1.4/nomap/Statistics` 相比只差 1 个文件且多 31 个文件，所以以此为准。

已删：`CloudCopyold/`（旧副本）。

## Pro_Report_v2.2.2.20230425/

网页版报告：`ProReport.py` + `template/`（HTML 模板、各类报告模板 docx）+ `templatePy/`（按项目类型生成报告，如 `dia.py`、`diadif.py`、`diap.py`、`conjoint.py` 等）+ `requirements.txt`。

用法（见 `Readme.txt`/`readme`）：

```bash
pip install -r requirements.txt
# 项目路径下需有 project_information 文件（同网页版报告信息表）
python ProReport.py -i <项目路径> -t <项目类型>
# -t: l=labfree i=itraq t=TMT d=DIA pl=磷酸化labfree gl=泛素化 nl=糖基化 sl=琥珀酰化
#     yl=酪氨酸磷酸化 al=乙酰化 ml=丙二酰化 pt=磷酸化TMT at=乙酰化TMT ipi=蛋白磷酸化联合
# -y/-n 是否出无生信版报告
```

## Pro_ResultDir_v2.2.3.20230523/

结果目录/附件组织模板：`DIA`、`4dDIA`、`4dlabelfree`、`labelfree`、`iTRAQOrTMT`、`itraqOrtmt_modification`、`shotgun`、`modification_labelfree`、`modification_shotgun`、`DIA_modification` 等子目录；`append.py`、`newtofile.py`、`overview.R` 用于拼装报告和附件；`说明文档/` 及大量 `材料和方法-*.docx`（中英文实验/生信方法模板）供报告直接引用。

已删：`itraqOrtmt_modification/Acetyl/itraq/src/html/main.html.bak`。

## 与 `workflows/proteomics/` 的关系

`proteomics/` 是从项目 `P20220804802_20230918_normalize` 抽出的独立 DIA 归一化+统计小流程，主脚本与本目录 `Statistics_CurrentVersion/DIA/DIA_SNS_Sta_new3dPCA_MC.R` 同源（多了 `print`/`using()` 包装），两者都保留：大批量生产用本目录，单项目复用参考 `proteomics/`。

## 注意

- `Pro_3.1.4.20230523.sh` 依赖 `-d db_path`（数据库路径）和服务器上 R 包环境（`ggplot2`、`clusterProfiler`、`topGO`、`pheatmap`、`Cello` 等）。
- `Pro_Report_v2.2.2` 的 readme 提到 Windows 专用 `win32com` 等，非 Windows 环境如需生成 docx 要换实现。
