# sc/SRC 与 CODEHUB/R/lib 对应表

`CODEHUB/R/lib` 是整理过的可复用 R 函数库（`source("R/lib/load_lib.R")` 按需加载，见 `R/README.md`、`R/INDEX.md`）。
`workflows/sc/SRC` 是当年直接跑的流程/分析脚本（多数带 `/PERSONALBIO/...` 硬编码路径、`argparser` 入参）。
**写新分析时优先用 R/lib 里的函数；SRC 只作流程步骤、参数和画图细节的参考。**

| 主题 | sc/SRC 中的脚本 | R/lib 中功能相近的函数/文件 | 说明 |
|---|---|---|---|
| 单细胞主对象/QC/降维 | `run_sc.V3_C7.1.py`、`seurat.R`、`seurat.plot.R`、`S4WorkFlow/Seurat4.R` | `scrna/SingleCell.R`、`scrna/seurat_plot_qc.R`、`scrna/seurat_umap_tsne.R` | SRC 是完整流程脚本（含 slurm/参数解析），R/lib 是可被 source 的封装函数 |
| 拟时序 | `Monocle2.R`、`Monocle3.R`、`monocle.func.R` | `scrna/run_monocle2.R` | R/lib 只有 Monocle2 封装 |
| 轨迹速度 | `scVelo.slurm`、`getloom.R` | — | velocyto/scVelo 为 Python 工具链，R/lib 无对应；`getloom.R` 转 loom |
| Cytotrace | `Cytotrace.R`、`CytoTRACE.slurm` | — | R/lib 无对应 |
| 拷贝数 | `infercnv.R`、`copykat_debug.R`、`run_copykat.R` | — | R/lib 无对应；`plot/cnvplot.R` 可画 CNV 热图 |
| 细胞通讯 | `cellchat.func.R`、`run_cellchat.R`、`STCellchat.R`、`cellphoneDB.py`、`cpdb.slurm` | — | CellChat/CellPhoneDB/COMMOT 属第三方包流程 |
| 空间/反卷积 | `spotcz.R`、`hotspot.scRNA.py`、`hotspot.space.py`、`spotlight.slurm`、`SPOTlight/*` | — | 第三方工具 |
| 富集/GSEA | `enrichment.R`、`enrichment2.r`、`GSEA.v3.R`、`gson.R`、`geneswitchs.path*.R` | `bulk/enrich.R`、`bulk/get_map.R`、`bulk/path_match_gene_ingmt.R`、`bulk/key_match_path_ingmt.R` | R/lib 封装了 GO/KEGG/GSEA 富集与通路基因映射；SRC 版本多为 clusterProfiler + gson 现场调用 |
| GSVA / 通路评分 | `gsva.R`、`plotGSVA.heatmap.R` | `immune/immune_score.R`、`immune/immune_module.R`、`scrna/calc_csi_module_activity.R`、`scrna/calculate_csi.R`、`scrna/do_si_predict.R`、`scrna/plot_csi_modules.R`、`scrna/plot_rss_ranking.R` | 免疫/基因集评分有较新封装，GSVA 热图可直接参考 `plotGSVA.heatmap.R` |
| 聚类/分组比较与绘图 | `groupdiff.R`、`gdiff.function.r`、`plot.r`、`cor.R`、`rename_clusterv2.R` | `plot/Box_in_One_p.R`、`plot/Heatmap_manul.R`、`plot/stack_plot.R`、`plot/QCPlot.R` | SRC 的 `groupdiff.R` 还 `source()` 了 `/PERSONALBIO/...` 的 `gdiff.function.r`/`enrichment2.r`，本目录已带副本；R/lib 的绘图函数更通用 |
| 临床特征比较 | `clinic/ClinicalFeatures_plot.R`（在 R/lib） | `clinic/characteristics_plot_by_group.R`、`clinic/characteristics_plot_by_score.R`、`clinic/clin_boxplot.R`、`clinic/clinical_pro_v2.R`、`clinic/immunotherapy.R` | 对应癌症聚类预后流程 `src/functions/ClinicalFeatures_plot.R` |
| 生存/KM/ROC | —（没有专门文件） | `survival/km_plot.R`、`survival/plot_km.R`、`survival/draw_KM.R`、`survival/roc_time.R`、`survival/timeROC_multi_timepoint.R`、`survival/modelscore_km_roc.R`、`survival/score_kmplot_by_clinicalGroup.R`、`survival/uni_multi_cox.R`、`survival/modelscore_km_roc.R`、`survival/forest_plot.R`、`survival/plot_calibration_curve.R`、`survival/lasso_model.R` | R/lib 独有，SC 结果做生存关联时用 |
| TCGA/公共数据 | — | `bulk/GEO_datapro_v2.R`、`bulk/datacenter_TCGA_pro.R`、`bulk/xena_TCGA_pro.R`、`bulk/tumor_type.R`、`clinic/datacenter_validation.R`、`io/download_clinical_by_cgdsr.R` | R/lib 独有 |
| WGCNA | `scWGCNA.R` | `wgcna/wgcna_qc.R`、`wgcna_picksoftpower.R`、`wgcna_built_net.R`、`wgcna_select_modulegene.R` | SRC 为单细胞版本，R/lib 为通用 bulk WGCNA |
| 建模/特征筛选 | — | `ml/LASSO_Feature.R`、`ml/RF_Feature.R`、`ml/SVM_Feature.R`、`ml/ConsensusClusterPlus_km.R` | R/lib 独有 |

## 命名差异提醒

- R/lib 统一用 `*_plot_by_group.R`/`modelscore_km_roc.R` 等；癌症聚类预后流程 `src/functions` 里仍是旧名 `ClinicalFeatures_plot.R`、`v_modelscore_km_roc.R`、`Heatmap_manul.R`、`Box_in_One_p.R`，内容与 R/lib 同源但版本略旧，新项目用 R/lib。
- `sc/SRC/S4WorkFlow/` 是另一份流程副本（`Seurat4.R` 等），只在参考旧写法时看。
