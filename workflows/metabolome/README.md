# metabolome —— 代谢组流程与脚本

## 目录结构

```
metabolome/
├── common/                      # Q350 与 Q650 两套仪器共用的 19 个脚本（唯一副本）
├── T_Met_Q350_v2.1.1.20210709/  # Q350 非靶向代谢组（最新版）
├── T_Met_Q650_v1.1.1.20220124/  # Q650 非靶向代谢组（最新版）
├── Lipid_abso_v4.2.1.1.20210909/ # 脂质绝对定量
└── Target/                      # 靶向代谢（GCMS.R、target.py、unTarget/）
```

### 公共脚本 `common/`

| 文件 | 用途 |
|---|---|
| `2.pie.R`、`3.pie.R`、`3.FCplot.R`、`3.FCplot2.R` | 分类占比饼图、差异/富集展示图 |
| `arrangefile11.R`、`arrangefile11v2.R` | 上机/搜库结果表整理 |
| `Cor_network_v2.R` | 相关性网络图/网络分析 |
| `G3_MVDA_v4.0.R`、`G3_MVDA_v4.2.R`、`norm_cluster_v2.R`、`old_nor.R` | 归一化、聚类、MVDA/OPLS-DA 等多元统计 |
| `G3_Non_target_auto.R`、`G3_Non_target_auto_v2.R` | 非靶向代谢组主分析（定性定量、差异、富集） |
| `kegg_meta_v2.sh`、`kegg_batch_meta_v2.R`、`local_kegg_map_v3cpd.R` | KEGG 通路注释/映射/富集 |
| `R2Q2-target.R` | 靶向定量/质控相关计算 |
| `volcano_plot_v2.R` | 火山图 |
| `test.R` | 小测试/示例脚本 |

`T_Met_Q350_*` 和 `T_Met_Q650_*` 顶层与 `common/` 同名的文件都是**指向 `../common/<file>` 的相对符号链接**（原为两份完全相同的副本，已合并）。服务器上仍按 `/database/metabolome/<instrument>/x.R` 调用时，经软链接可正常解析；因此请保持 `common/` 与两个仪器目录的相对位置，不要只单独拷走某个仪器目录。

### `T_Met_Q350_v2.1.1.20210709/`

- 入口/前端：`apt_G350Target_v3.sh`（上机/搜库提交）、`fristStepv4`、`fristStep65v4`、`fristStepv3JiaoZhen`（首步整理/校正，不同版本）、`databaseZhengli/`（数据库整理）。
- 差异与图：`4.lip_Difference_Analysis.R`、`Cor_network_v3.R`、`G3_Non_target_auto_v3.R`、`arrangefile11v3.R`。
- 文档：`G350_SOP_20220511.docx`（SOP）。
- 已删：`fristStepv3`（旧版）、`old/`、以及 `common/` 中已有同内容的所有顶层副本（改为软链）。

### `T_Met_Q650_v1.1.1.20220124/`

- 入口/前端：`apt_G650Target_v1.sh`、`fristStep65v5`、`nlmetFristStepv4`、`databaseZhengli/`。
- 其余同名文件同 Q350（软链到 `common/`）。
- 文档：`G650_SOP_20220511.docx`。
- 已删：`fristStep65v4`、`volcano_plot_v1.R`、以及顶层重复副本（改软链）。

### `Lipid_abso_v4.2.1.1.20210909/`

- `raw_apt_Lipid_abso.sh`：脂质绝对定量上机/搜库入口；`IS_prior-LipidSearch4.2.xlsx`：内标先验表。
- 定量/预处理：`1.lipid_absolute_quan*.R`（3 个版本：`quan` / `quanshen` / `quanshenv2`）、`2.Lipid_abso_preprocess*.R`、`yushiyan2.Lipid_abso_preprocess.R`。
- 分析：`4.Difference_Analysis*.R`、`4.mingZiTaiChang.R`、`5.Lipid_abso_analysis.R`、`MVDA_v3.0.R`、`venn_and_timeanalysis.R`、`vennflowerforread_lip.py`、`shenxia_0520.R`。
- 已删：`*.bak` / `*beifen*` 备份。

### `Target/`

- `target.py`、`GCMS.R` 为靶向代谢流程脚本，`unTarget/` 为反向（非靶向）子目录。

## 注意

- `apt_*.sh`、`fristStep*` 里有 `/database/metabolome/...`、`/home/...` 等服务器路径。
- 各 `*.R` 多有 `setwd` 或写死的输入输出目录，复用时按项目改。
