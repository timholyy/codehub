# 癌症聚类预后流程 —— 分型建模 / 风险评分 / 临床与基因组特征分析

9 步 R 流程，输入 TCGA/idata 表达与临床数据，输出分子分型、预后 signature、风险评分及下游临床/基因组/免疫/耐药分析。

## 用法

```bash
Rscript RScript.R -d <工作目录> -s init        # 初始化：建 data/ results/，把 src/ 复制到工作目录
cd <工作目录>
Rscript <原路径>/RScript.R -d <工作目录> -s xgene   # 及其它步骤
```

`-s` 可选：`init`、`precluster`、`premodel`、`xgene`、`model`、`cluster`、`score`、`drug`、`icb`。
`RScript.R` 依 `switch(step, ...)` source `src/module/` 下对应主模块；各步骤内部再 source 子模块和 `src/functions/`（工作目录下需有 `src/`，由 `init` 复制而来）。参数（癌症类型、训练/验证队列、绘图数目等）在 `src/0.config.R` 的 `parameter_list` 里改。

## 目录

```
癌症聚类预后流程/
├── RScript.R            # 入口（参数解析 + 9 步调度 + init 复制 src）
├── src/
│   ├── 0.config.R       # 全局参数 parameter_list、包加载、按 Code_Center 加载外部函数库
│   ├── 2.获取xgene.R    # 另一步骤脚本（获取候选基因）
│   ├── functions/       # 通用函数：Box_in_One_p.R、ClinicalFeatures_plot.R、Heatmap_manul.R、immunetherapy_FUN.R、v_modelscore_km_roc.R、Drug_IC50.R
│   └── module/          # 各步骤模块（见下）
└── MISSING.md           # 缺失模块与外部依赖清单（必读）
```

### src/module/ 现有模块

| 步骤 | 模块文件 |
|---|---|
| xgene | `1.0.xgene特征.R`、`1.4.xgene在染色体上的位置分布.R` |
| model | `2.0.建模.R`、`2.2.亚型间DEG与富集分析.R`、`2.3.基于亚型间DEG识别预后相关基因.R`、`2.4.xgene相关signature构建.R`、`MULTICOX_MODEL.R`（多因素 Cox 片段，原 `Ref/`） |
| cluster | `3.0.cluster.R`、`3.2.亚型间免疫细胞和HALLMARK.R` |
| score | `4.0.score.R`、`4.2.不同评分分组的SNV突变差异.R`、`4.4.不同评分分组的基因组特征比较.R` |
| icb | `6.不同评分分组的免疫治疗响应.R`（原 `Ref/`） |

## 本轮整理

- 合并旧快照 `111/`：把 `src` 缺的 `2.2`、`2.4`、`3.2`、`4.2`、`4.4` 五个模块移入 `src/module/`；`111/` 其余与 `src` 重复的旧版（`1.0`、`2.0`、`3.0`、`4.0` 等）及 `111/module/2.3...`（比 src 旧）、`4.0.score.R`（与 src 略有差异，src 为保留版）已移入废纸篓。
- 合并 `Ref/`：`6.不同评分分组的免疫治疗响应.R` → `src/module/`；`Drug_IC50.R` → `src/functions/`；`MULTICOX_MODEL.R` → `src/module/`；空目录 `Ref/` 删除。
- 修复 `RScript.R` 的 `init` 步骤：原来写死 `file.copy(from="/Volumes/T7/CodeHub/RWF1/src/", ...)`，改为按 `RScript.R --file=` 自动定位脚本所在目录后复制其 `src/`（`Rscript` 语法已校验）。
- 写 `MISSING.md` 列出快照中真正缺失的模块和外部硬编码依赖。

## 注意

- **流程目前不完整**：`0.precluster.R`、`0.premodel.R`、`5.不同评分分组的化疗耐药性.R` 以及 1.1~1.6、2.1、2.5、3.1、3.3、4.1、4.3、4.5~4.7 等模块不在下载快照里，在 `CODEHUB` 其它目录也未找到同名文件，需从原作者/服务器补齐后才能跑通对应步骤。详见 `MISSING.md`。
- `src/0.config.R`：`Code_Center = '/Volumes/T7/CodeHub/RCode'`（会被 `list.files()` 全量 source）、`Data_Center = '/Volumes/T7/DataHub'` 为作者本机路径，必须改。
- 多个模块内还有 `source("/Pub/...")` 绝对路径，见 `MISSING.md` 第三节。
