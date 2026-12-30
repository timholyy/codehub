# 缺失文件清单（癌症聚类预后流程）

本目录是从 `CODEHUB` 下载到的快照。入口脚本 `RScript.R` 与 `src/module/*.R` 内部 `source()` 的部分文件**不在快照中**，且在整个 `CODEHUB` 内也搜不到同名文件。运行前需要从原来的服务器/作者处补齐，否则对应步骤会报 `cannot open file` 错误。

## 一、入口 `RScript.R` 直接引用但缺失

| 步骤 | 引用文件 | 状态 |
|---|---|---|
| `precluster` | `src/module/0.precluster.R` | 缺失 |
| `premodel` | `src/module/0.premodel.R` | 缺失 |
| `drug` | `src/module/5.不同评分分组的化疗耐药性.R` | 缺失 |
| `xgene` | `src/module/1.0.xgene特征.R` | 存在 |
| `model` | `src/module/2.0.建模.R` | 存在 |
| `cluster` | `src/module/3.0.cluster.R` | 存在 |
| `score` | `src/module/4.0.score.R` | 存在 |
| `icb` | `src/module/6.不同评分分组的免疫治疗响应.R` | 存在（原在 `Ref/`，已移入 `src/module/`） |

## 二、被其他模块 `source()` 但缺失

- `src/module/1.1.xgene在不同分组间的表达差异.R`
- `src/module/1.2.xgene在基因组层面的SNV突变展示.R`
- `src/module/1.3.xgene在基因组层面的CNV突变展示.R`
- `src/module/1.5.训练集肿瘤样本的免疫细胞浸润以及HALLMRAK通路.R`
- `src/module/1.6.xgene与免疫细胞浸润的相关性.R`
- `src/module/2.1.xgene分子亚型识别.R`
- `src/module/2.5.独立验证集验证评分系统.R`
- `src/module/3.1.亚型间临床特征差异.R`
- `src/module/3.3.xgene表达PCA分析区分不同亚型.R`
- `src/module/4.1.评分系统与临床特征的关联.R`
- `src/module/4.3.不同评分分组的CNV突变差异.R`
- `src/module/4.5.评分系统与免疫细胞和HALLMARK.R`
- `src/module/4.6.评分系统与免疫检查点.R`
- `src/module/4.7.不同评分分组GSEA功能富集分析.R`
- `src/functions/v_characteristics_plot_by_group.R`
- `src/functions/v_uni_multi_cox.R`

## 三、外部硬编码依赖（不在本仓库，属于作者服务器环境）

以下 `source()` 为绝对路径，指向作者的服务器目录，需替换为本机已有实现或注释掉：

- `/Pub/Data/Code_Center/CodeLib/1.IO/file_manipulate/checkDir.R`
- `/Pub/Data/Code_Center/CodeLib/4.Plotting/Colors/getColor_palette.R`
- `/Pub/Users/cuiye/RCodes/CodeLib/4.Plotting/genomic_visual/Oncoprint/getData_OncoPrint.R`
- `/Pub/Users/cuiye/RCodes/CodeLib/4.Plotting/genomic_visual/Oncoprint/getOncoPrint.R`
- `/Pub/Users/cuiye/RCodes/UserCode/newlover/plotout.R`
- `/Pub/Users/wangyk/Project_wangyk/Codelib_YK/some_scr/NewLover/ComplexKM.R`

另外 `src/0.config.R` 里：

```r
Code_Center = '/Volumes/T7/CodeHub/RCode'   # 作者本地 R 代码库
Data_Center = '/Volumes/T7/DataHub'         # 作者本地数据盘
```

运行前改成自己的路径；`Code_Center` 下所有 `.R` 会被 `list.files()` 全部 `source()`。

## 四、整理时已补齐/保留的内容

- 从旧快照 `111/module/` 补入 `2.2`、`2.4`、`3.2`、`4.2`、`4.4` 五个模块（`src` 原来没有）。
- 从 `Ref/` 补入 `6.不同评分分组的免疫治疗响应.R` → `src/module/`。
- 从 `Ref/` 补入 `Drug_IC50.R` → `src/functions/`；`MULTICOX_MODEL.R` → `src/module/`（均原在 `Ref/`）。
- `RScript.R` 的 `init` 步骤已由写死 `/Volumes/T7/CodeHub/RWF1/src/` 改为按脚本自身位置复制 `src/`。
- `111/`（与 `src` 重复的旧快照）已移入废纸篓 `~/.Trash/CODEHUB_WORKFLOWS_20261231/deleted/癌症聚类预后流程/111`。
