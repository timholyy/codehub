# R 代码库索引（自动生成 2026-12-31）

由脚本扫描每个 `.R` 文件的 `@title`/`@description`/`@TODO` 与 `xxx <- function()` 定义生成；仅作速查，细节以源码为准。

## lib
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
|  | `lib/00_config.R` |  |
| mkdir, check_dir, export, swr, transid, unique_exprs | `lib/00_core.R` | 新建目录（已存在时不报错） |
## lib/bulk
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| count2FPKM, count2FPKM_core | `lib/bulk/count2FPKM.R` | 将RNA-seq raw count matrix转换为FPKM |
| datacenter_TCGA_pro | `lib/bulk/datacenter_TCGA_pro.R` | ### 数据中心TCGA癌症表达谱处理 |
| enrich, bubble_plot | `lib/bulk/enrich.R` | ### 功能富集分析 |
| exp_martix_aggregate | `lib/bulk/exp_martix_aggregate.R` | ### 表达矩阵重复行处理 |
| exp_martix_id_convert_extract | `lib/bulk/exp_martix_id_convert_extract.R` | ### 表达矩阵ID转换以及提取处理 |
| GEO_datapro_v2 | `lib/bulk/GEO_datapro_v2.R` | ### GEO数据集简单处理v2 |
| get_map | `lib/bulk/get_map.R` | ### 根据gtf文件提取id,name,type的对应关系 |
| key_match_path_ingmt | `lib/bulk/key_match_path_ingmt.R` | ### 根据关键词匹配gmt文件中的通路 |
| limma_deg | `lib/bulk/limma_deg.R` | ### 基于limma进行两组间差异表达分析 |
| methyl_beta_pro_dmp | `lib/bulk/methyl_beta_pro_dmp.R` | ### 基于ChAMP进行两组间差异甲基化分析 |
| oncoPredict_calcPhenotype | `lib/bulk/oncoPredict_calcPhenotype.R` | ### 基于oncoPredict包的calcPhenotype函数预测药物IC50（基于公共数据库的药物数据或者用户自定义的数据作为训练集，去预测测试集的结果） |
| path_match_gene_ingmt | `lib/bulk/path_match_gene_ingmt.R` | ### 根据通路名称提取gmt文件中的基因 |
| tumor_type | `lib/bulk/tumor_type.R` | ### 根据输入的癌症字符串，返回使用的肿瘤样本类型 |
| xena_TCGA_pro | `lib/bulk/xena_TCGA_pro.R` | ### ucsc xena TCGA数据处理 |
## lib/clinic
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| characteristics_plot_by_group | `lib/clinic/characteristics_plot_by_group.R` | ### 根据样本分组信息，计算样本特征值的分布差异 |
| characteristics_plot_by_score, cell_fun | `lib/clinic/characteristics_plot_by_score.R` | ### 根据样本得分信息，计算样本特征值与得分的相关性 |
| clin_boxplot | `lib/clinic/clin_boxplot.R` | ### 不同临床特征分组下的score分布 |
| clinical_pro_v2 | `lib/clinic/clinical_pro_v2.R` | ### 临床信息简单处理 |
| ClinicalFeatures_plot | `lib/clinic/ClinicalFeatures_plot.R` | ## 临床特征分布差异 |
| datacenter_validation | `lib/clinic/datacenter_validation.R` | 循环遍历数据进行验证(PCA方法以及普通的方法) |
| immunotherapy | `lib/clinic/immunotherapy.R` | 基于免疫治疗队列进行相关分析 |
## lib/immune
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| immune_module | `lib/immune/immune_module.R` | ### 计算样本免疫特征得分，比较样本间免疫特征的差异 |
| immune_score | `lib/immune/immune_score.R` | ### 计算免疫得分 |
## lib/io
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| download_clinical_by_cgdsr | `lib/io/download_clinical_by_cgdsr.R` | ### 基于R包cgdsr从cbioportal上下载TCGA数据库的临床信息 |
## lib/ml
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| ConsensusClusterPlus_km, getOptK | `lib/ml/ConsensusClusterPlus_km.R` | ### 根据提供的基因列表，使用无监督聚类对样本进行分组，查看不同分组的预后 |
| LASSO_Feature | `lib/ml/LASSO_Feature.R` |  |
| RF_Feature | `lib/ml/RF_Feature.R` | ### 随机森林筛选变量 |
| SVM_Feature | `lib/ml/SVM_Feature.R` | ### 支持向量机筛选变量 |
## lib/plot
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| Box_in_One_p, SegmentPoint_p, Cor_OneAndMore | `lib/plot/Box_in_One_p.R` | 多变量同一分组在一个boxplot中 |
| cnvplot | `lib/plot/cnvplot.R` | 根据GISTIC2在线分析结果，绘制突变在染色体上的分布情况 |
| Heatmap_manul | `lib/plot/Heatmap_manul.R` | 组间分类绘制热图 |
| v_QCPlot, v_sd_filter | `lib/plot/QCPlot.R` | PCA、聚类图、热图 |
| chisq_test, fisher_test, stack_plot_stat, stack_plot | `lib/plot/stack_plot.R` | 堆积图统计与绘制 |
## lib/scrna
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| calc_csi_module_activity | `lib/scrna/calc_csi_module_activity.R` | ### 根据CSI矩阵划分regulon modules并进行可视化 |
| calculate_csi, compare_pcc, calc_csi | `lib/scrna/calculate_csi.R` | ### Calculate connection specificity index (CSI) for regulons |
| do_si_predict | `lib/scrna/do_si_predict.R` |  |
| plot_csi_modules | `lib/scrna/plot_csi_modules.R` | ### 根据CSI矩阵划分regulon modules并进行可视化 |
| plot_rss_ranking | `lib/scrna/plot_rss_ranking.R` | ### 绘制不同cell_type的RSS rank图 |
| run_monocle2 | `lib/scrna/run_monocle2.R` |  |
| seurat_plot_qc | `lib/scrna/seurat_plot_qc.R` | 根据基础统计信息绘制统计图 |
| seurat_umap_tsne | `lib/scrna/seurat_umap_tsne.R` | Seurat数据可视化 |
| write_MM, my_doubletFinder_v3, my_doubletFinder_v3_1, run_trajectory, run_cellchat, run_singleR_anno | `lib/scrna/SingleCell.R` |  |
## lib/survival
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| draw_KM, fun | `lib/survival/draw_KM.R` |  |
| forest_plot | `lib/survival/forest_plot.R` | ### 根据提供的结果绘制森林图 |
| genelist_hr_plot | `lib/survival/genelist_hr_plot.R` | ### 统计基因集在TCGA各癌症中的预后情况 |
| km_plot | `lib/survival/km_plot.R` | ### 绘制KM曲线 |
| lasso_model | `lib/survival/lasso_model.R` | ### lasso-cox构建预后模型 |
| modelscore_km_roc | `lib/survival/modelscore_km_roc.R` | ### 模型效能分析 |
| multiv_cox_nomogram | `lib/survival/multiv_cox_nomogram.R` | ### 构建多元cox回归模型，绘制诺莫图 |
| multiv_cox_regression | `lib/survival/multiv_cox_regression.R` | ### 单因素cox分析 |
| plot_calibration_curve | `lib/survival/plot_calibration_curve.R` | ### 绘制校准曲线 |
| plot_km | `lib/survival/plot_km.R` | ### 绘制km曲线 |
| roc_time | `lib/survival/roc_time.R` |  |
| score_kmplot_by_clinicalGroup | `lib/survival/score_kmplot_by_clinicalGroup.R` | ### 绘制不同临床特征分组间特征值（分组）的km曲线 |
| signature_cox | `lib/survival/signature_cox.R` | ### 单因素cox分析加km生存曲线绘制 |
| timeROC_multi_timepoint | `lib/survival/timeROC_multi_timepoint.R` | ### 计算AUC |
| uni_multi_cox | `lib/survival/uni_multi_cox.R` | ### 单多因素cox分析 |
| univ_cox_regression | `lib/survival/univ_cox_regression.R` | ### 单因素cox分析 |
## lib/wgcna
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| wgcna_built_net | `lib/wgcna/wgcna_built_net.R` | ### 根据选定参数构建WGCNA网络 |
| wgcna_picksoftpower | `lib/wgcna/wgcna_picksoftpower.R` | ### 筛选用于构建wgcna网络的软阈值 |
| wgcna_qc | `lib/wgcna/wgcna_qc.R` | ### WGCNA样本和基因过滤 |
| wgcna_select_modulegene | `lib/wgcna/wgcna_select_modulegene.R` | ### 根据选定参数筛选WGCNA网络模块基因（核心基因） |
## scripts
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| print_usage | `scripts/monocle2_cli.R` |  |
## ZGXCode/0.LibData
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| check_package_support | `ZGXCode/0.LibData/check_package_support.R` | 获取代码库中调用的全部R package并安装 |
| myLib | `ZGXCode/0.LibData/myLib.R` | 获取代码库全部函数说明 |
## ZGXCode/1.IO
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| checkDir, checkDir_core | `ZGXCode/1.IO/checkDir.R` | 检查给定目录是否存在，并确保可写 |
| compress | `ZGXCode/1.IO/compress.R` | 压缩给定目录的所有文件 |
| conv_img | `ZGXCode/1.IO/conv_img.R` |  |
| check_GEO_surv | `ZGXCode/1.IO/DataDownload/GEO/check_GEO_surv.R` | 在GEO中，查询所有具有surv数据的数据集 |
| downloadSRA, check_ncbi_config, checkSRA | `ZGXCode/1.IO/DataDownload/GEO/downloadSRA.R` | 下载sra文件，有时NCBI SRA 上面的文件没有实体路径，所以用之前的方法就无法下载了 |
| get_info_GEO | `ZGXCode/1.IO/DataDownload/GEO/get_info_GEO.R` | 基于GSE ID获取GSM样本的描述信息，包括title，生存数据等信息 |
| get_info_SRA | `ZGXCode/1.IO/DataDownload/GEO/get_info_SRA.R` | 基于GSE ID获取SRA ID等信息，从而配合downloadSRA.R下载测序数据 |
| get_Matrix_GEO | `ZGXCode/1.IO/DataDownload/GEO/get_Matrix_GEO.R` | 基于GSE ID获取对应的"series matrix"数据和表型数据 |
| getExprs_probes2gene | `ZGXCode/1.IO/DataDownload/GEO/getExprs_probes2gene.R` | 基于芯片探针表达矩阵获得基因表达谱 |
| init_GEOmetadb | `ZGXCode/1.IO/DataDownload/GEO/init_GEOmetadb.R` | 初始化GEOmetadb sqlite |
| init_SRAmetadb | `ZGXCode/1.IO/DataDownload/GEO/init_SRAmetadb.R` | 初始化GEOmetadb sqlite |
| download_KEGG_profile | `ZGXCode/1.IO/DataDownload/KEGG_profile.R` | 下载KEGG通路数据及其对应的基因 |
| processOSF_TCGA | `ZGXCode/1.IO/DataDownload/OSF/processOSF_TCGA.R` | 处理从OSF下载的数据(TCGA) |
| download_clinical_data | `ZGXCode/1.IO/DataDownload/TCGA/download_clinical_data.R` | 下载TCGA数据 - 临床数据 & 治疗数据(放化疗) |
| download_CNV_TCGA_hg38 | `ZGXCode/1.IO/DataDownload/TCGA/download_CNV_TCGA_hg38.R` | 下载TCGA数据 - CNV数据 |
| download_Exprs_TCGA_hg38 | `ZGXCode/1.IO/DataDownload/TCGA/download_Exprs_TCGA_hg38.R` | 下载TCGA数据 - 转录组数据 (RNA-seq) |
| download_SNV_TCGA_hg38 | `ZGXCode/1.IO/DataDownload/TCGA/download_SNV_TCGA_hg38.R` | 下载TCGA数据 - SNV数据 |
| download_subtypes_data | `ZGXCode/1.IO/DataDownload/TCGA/download_subtypes_data.R` | 下载TCGA数据 - 表型数据 |
| download_Exprs_TCGA_hg19 | `ZGXCode/1.IO/DataDownload/TCGA/download_TCGA_hg19.R` | 下载TCGA数据 - 转录组数据 (RNA-seq) |
| subset_Exprs_TCGA | `ZGXCode/1.IO/DataDownload/TCGA/subset_Exprs_TCGA.R` | 处理基于TCGAbiolinks下载的表达谱，转换基因ID并保留唯一的样本 |
| decompress | `ZGXCode/1.IO/decompress.R` | 解压输入的文件 |
| getHTML_FileName | `ZGXCode/1.IO/ReadWrite/getHTML_FileName.R` | 提取网页中的文件名 |
| getHTML_Table | `ZGXCode/1.IO/ReadWrite/getHTML_Table.R` | 提取网页中的表格 |
| getMarkDown | `ZGXCode/1.IO/ReadWrite/getMarkDown.R` | 获取R markdown 输出 |
|  | `ZGXCode/1.IO/ReadWrite/my_table1.R` |  |
| read_mut_cbioportal | `ZGXCode/1.IO/ReadWrite/read_mut_cbioportal.R` | 读取cBioPortal中下载的TCGA pancancer数据(SNA & CNA) |
| read_xls2 | `ZGXCode/1.IO/ReadWrite/read_xls2.R` | 读取xls或xlsx文件 |
| readAllTables, error | `ZGXCode/1.IO/ReadWrite/readAllTables.R` | 读取指定的所有文件 |
| writeTable | `ZGXCode/1.IO/ReadWrite/writeTable.R` | 写出表格 |
## ZGXCode/2.Bioinformatics
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| drug_sensitivity_chemo | `ZGXCode/2.Bioinformatics/Analysis_Drug_Sensitivity/drug_sensitivity_chemo.R` | 预测药物敏感性基于pRRophetic(2017 last update) |
| clusterProfiler_enrich | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/clusterProfiler_enrich.R` | 功能富集（GO, KEGG, GSEA） |
| GAT, filterChrom, lengthFilter | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/GAT.R` | 区间富集(GAT，需要部分Xteam程序，需要重写) |
| giggleIndex | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/Giggle/giggleIndex.R` | 区间富集Giggle index构建函数，构建特定区间集合的Giggle index (详见总结区间富集方法) |
| gigglePlot | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/Giggle/gigglePlot.R` | 区间富集Giggle结果可视化函数，基于Giggle结果进行热图的绘制 (详见总结区间富集方法) |
| giggleQueryFile | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/Giggle/giggleQueryFIle.R` | 区间富集Giggle..... |
| giggleSearch | `ZGXCode/2.Bioinformatics/Analysis_Enrichment/Giggle/giggleSearch.R` | 区间富集Giggle核心函数(速度远快于GAT)，基于Giggle index对输入区间进行区间富集的显著性检验 (详见总结区间富集方法) |
| CoreAlg, res, doPerm, CIBERSORT | `ZGXCode/2.Bioinformatics/Analysis_Microenvironment/CIBERSORT/CIBERSORT.R` |  |
| run_CIBERSORT | `ZGXCode/2.Bioinformatics/Analysis_Microenvironment/CIBERSORT/run_CIBERSORT.R` | 基于表达谱，使用CIBERSORT方法，推断免疫浸润比例 |
| Immune_score | `ZGXCode/2.Bioinformatics/Analysis_Microenvironment/Immune_score_function.R` | 利用表达谱矩阵计算免疫浸润 by IOBR |
| motif2meme | `ZGXCode/2.Bioinformatics/Analysis_Motifs/homer2meme.R` | 转换HOMER motif PWM矩阵为MEME格式 |
| motifAnalysis | `ZGXCode/2.Bioinformatics/Analysis_Motifs/motifAnalysis.R` | 对基因组区间进行motif分析 |
| cell_anno_marker_auc | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_anno/cell_anno_marker_auc.R` | 基于AUC方法识别每个细胞亚群的marker name |
| cell_anno_SingleR | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_anno/cell_anno_SingleR.R` | 基于SingleR对单细胞数据的细胞分群进行注释 |
| use_AUCell | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_anno/use_AUCell.R` | 基于AUCell包，评估细胞AUC，统计处于激活状态的细胞数目 |
| cluster_purity_ROGUE | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/cluster_purity_ROGUE.R` | 利用ROGUE评估细胞亚群的纯度 |
|  | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/harmony_cluster_core.R` | 基于harmony对细胞进行分群，并输出分群结果。请使用seurat_cluster.R |
| seurat_cluster_core | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/seurat_cluster_core.R` | 基于Seurat对细胞进行分群，并输出分群结果。请使用seurat_cluster.R |
| seurat_cluster_feature_plot | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/seurat_cluster_feature_plot.R` | feature plot，即基于UMAP等可视化方法，输出感兴趣基因或特征在每一个细胞中的表达 |
| seurat_cluster | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/seurat_cluster.R` | 基于Seurat对细胞进行分群，并输出分群结果 |
| top_clust_markers | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_cluster/top_clust_markers.R` | 提取每个cluster独有的显著上调的基因 |
| cci_cellchat_core | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_interaction/cci_cellchat_core.R` | 基于cellphonedb识别细胞互作 |
| cci_cellphonedb_core | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_interaction/cci_cellphonedb_core.R` | 基于cellphonedb识别细胞互作 |
| cell_communication | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_interaction/cell_communication.R` | 基于cellphonedb计算细胞间通讯 |
| cellchat_network_plot | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_interaction/cellchat_network_plot.R` | 基于cellphonedb识别细胞互作 |
| cellchat_patterns_plot | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_interaction/cellchat_patterns_plot.R` | 基于cellphonedb识别细胞互作 |
| run_velocyto_10X | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/run_velocyto_10X.R` | 基于Monocle2输出轨迹推断图 |
| trajectory_monocle2_plot | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/trajectory_monocle2_plot.R` | 基于Monocle2输出轨迹推断图 |
| trajectory_monocle2 | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/trajectory_monocle2.R` | 基于Monocle2和Seurat对象，对单细胞数据进行轨迹推断 |
| trajectory_monocle3_dynamic_modules | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/trajectory_monocle3_dynamic_modules.R` | 基于Monocle3和Seurat对象，对单细胞数据进行轨迹推断 |
| trajectory_monocle3 | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/trajectory_monocle3.R` | 基于Monocle3和Seurat对象，对单细胞数据进行轨迹推断 |
| trajectory_velocity | `ZGXCode/2.Bioinformatics/Analysis_SCT/cell_trajectory/trajectory_velocity.R` | 基于velocyto输出轨迹推断图 |
| correct_batch_harmony | `ZGXCode/2.Bioinformatics/Analysis_SCT/correct_batch_harmony.R` | 基于harmony对单细胞数据进行批次校正 |
| doubletfinder_core | `ZGXCode/2.Bioinformatics/Analysis_SCT/doublet_ident/doubletfinder_core.R` | 利用DoubletFinder计算评估单细胞数据doublets |
| doublet_threshold, doublet_scrublet | `ZGXCode/2.Bioinformatics/Analysis_SCT/doublet_ident/scrublet_core.R` |  |
| seurat_create | `ZGXCode/2.Bioinformatics/Analysis_SCT/seurat_basic/seurat_create.R` | 读取10X Genomics数据，构建Seurat对象 |
| seurat_filter | `ZGXCode/2.Bioinformatics/Analysis_SCT/seurat_basic/seurat_filter.R` | 对读取到的单细胞数据进行质量控制 |
| seurat_normalize | `ZGXCode/2.Bioinformatics/Analysis_SCT/seurat_basic/seurat_normalize.R` | Seurat 标准化 + 高变基因 + ScaleData + PCA (+ 可选 JackStraw) + UMAP/TSNE。 |
| seurat_qc | `ZGXCode/2.Bioinformatics/Analysis_SCT/seurat_basic/seurat_qc.R` | 计算并输出基础统计信息 |
| seurat_summary_10x | `ZGXCode/2.Bioinformatics/Analysis_SCT/seurat_basic/seurat_summary_10x.R` | 读取10X Genomics数据，构建Seurat对象，并输出基础统计信息 |
| arrange_surv_plots | `ZGXCode/2.Bioinformatics/Analysis_Survival/arrange_surv_plots.R` | 排版ggsurvplots对象，并输出 |
| cox_regression | `ZGXCode/2.Bioinformatics/Analysis_Survival/cox_regression.R` | 进行单多因素COX分析 |
| cox_table_plot, sub_inf | `ZGXCode/2.Bioinformatics/Analysis_Survival/cox_table_plot.R` | 可视化单多因素COX分析(cox_regression.R)的结果 |
| Cox.function, univariate.cox, multivariate.cox | `ZGXCode/2.Bioinformatics/Analysis_Survival/Cox.function.R` | 对临床变量进行单多因素COX分析，以表格形式输出结果 |
| forestPlotFunction, customForestPlot | `ZGXCode/2.Bioinformatics/Analysis_Survival/forestPlotFunction.R` | 对临床变量的单多因素COX分析结果，画森林图展示 |
| hazard_ratios | `ZGXCode/2.Bioinformatics/Analysis_Survival/hazard_ratios.R` | 单因素Cox回归计算HR |
| model_evaluation | `ZGXCode/2.Bioinformatics/Analysis_Survival/model_evaluation.R` | 模型效能评估：KM、单因素cox、多因素cox、C-index、RMSTratio、ROC |
| multiVar_nomogram | `ZGXCode/2.Bioinformatics/Analysis_Survival/multiCox_nomogram.R` | 构建多因素Cox回归模型结果并绘制列线图(Nomogram) |
| separatePatient | `ZGXCode/2.Bioinformatics/Analysis_Survival/separatePatient.R` | 根据一个连续型向量对样本分类 |
|  | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvAnalysis_multi.R` | 二元Cox回归并输出KM曲线 |
| SurvAnalysis_timeROC | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvAnalysis_timeROC.R` | 生存分析(多元cox) |
| SurvAnalysis_univar | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvAnalysis_univar.R` | 单因素Cox回归并输出KM曲线 |
| grouping.bymutation.singleMarker, grouping.bymutation.twoMarkers, plot.surv | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvivalAnalysis_xlw/KM.curve.and.logrank.test.R` | 依据单个基因是否突变对样本进行分类 |
| patientSeparateContiVariable | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvivalAnalysis_xlw/patientSeparateContiVariable.R` |  |
| plot.survfit.xiao, pct, dostep, drawmark | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvivalAnalysis_xlw/plotSurv.R` |  |
| grouping.median.singleMarkers, grouping.median.twoMarkers, grouping.cluster.multipleMarkers, grouping.kmean.multipleMarkers, SurvivalAnalysis | `ZGXCode/2.Bioinformatics/Analysis_Survival/SurvivalAnalysis_xlw/survival.R` |  |
|  | `ZGXCode/2.Bioinformatics/Annotation_System/extract_ExonLength.R` | 根据输入的gtf文件 提取gene_id gene_name 以及每个基因的非重叠exon长度 |
| getCancerHallmark | `ZGXCode/2.Bioinformatics/Annotation_System/getCancerHallmark.R` | 提取Cancer Hallmark基因集合，并分类 |
| getGencodeAnno | `ZGXCode/2.Bioinformatics/Annotation_System/getGencodeAnno.R` | 基于 GENCODE gtf注释文件，提取基因的注释信息 |
| id_convert, exprs_matrix_rowname2gene | `ZGXCode/2.Bioinformatics/Annotation_System/id_convert.R` | 基因ID转换 |
| probes2gene_microarray | `ZGXCode/2.Bioinformatics/Annotation_System/probes2gene_microarray.R` | 芯片表达谱探针-基因SYMBOL转换 |
| bam2bed | `ZGXCode/2.Bioinformatics/BasicTools_Bedtools/bam2bed.R` | 转换bam为bed文件，并压缩 |
| bed2bam | `ZGXCode/2.Bioinformatics/BasicTools_Bedtools/bed2bam.R` | 批量处理bed成bam |
| split_genome2bins | `ZGXCode/2.Bioinformatics/BasicTools_Bedtools/split_genome2bins.R` | 将全基因拆分为windowSize个基因组区间或特定大小的区间 |
| bamCompare, bamCompare2 | `ZGXCode/2.Bioinformatics/BasicTools_DeepTools/bamCompare.R` | 利用 DeepTools 计算 treatment/control 信号强度，并输出bigwig文件（需要再看，，，，） |
| bamCoverage | `ZGXCode/2.Bioinformatics/BasicTools_DeepTools/bamCoverage.R` | 利用 DeepTools 计算给定 bam 信号强度，并输出bigwig文件 |
| computeMatrix.referencePoint | `ZGXCode/2.Bioinformatics/BasicTools_DeepTools/computeMatrix.referencePoint.R` | 利用 DeepTools 计算特定区间的信号模式 |
|  | `ZGXCode/2.Bioinformatics/BasicTools_DeepTools/getRegions.RPKM.R` | 利用 DeepTools 计算给定区间的信号强度，并输出在这些样本中的相关性 |
| plotHeatmap.refPoint | `ZGXCode/2.Bioinformatics/BasicTools_DeepTools/plotHeatmap.refPoint.R` | 利用 DeepTools 绘制特定区间的信号模式热图 |
| convertSRA2FASTQ | `ZGXCode/2.Bioinformatics/BasicTools_fastq/0.sra2fastq/convertSRA2FASTQ.R` |  |
| parallel_fastq_dump | `ZGXCode/2.Bioinformatics/BasicTools_fastq/0.sra2fastq/parallel_fastq_dump.R` | sra文件转换为fastq文件 |
| fastqc | `ZGXCode/2.Bioinformatics/BasicTools_fastq/1.fastqc_trim/fastqc.R` | 质量控制-fastqc |
| trimGalore | `ZGXCode/2.Bioinformatics/BasicTools_fastq/1.fastqc_trim/trimGalore.R` | 质量控制-trim galore |
| chirp.pipeline | `ZGXCode/2.Bioinformatics/BasicTools_MACS/chirp.pipeline.R` | 基于 Howard Y. Chang lab 提供的 ChIRP pipeline，识别lncRNA结合位点 |
| getInterPeaks | `ZGXCode/2.Bioinformatics/BasicTools_MACS/getInterPeaks.MACS2.R` | 提取两个peaks文件中交集的部分 |
| peaksCalling2 | `ZGXCode/2.Bioinformatics/BasicTools_MACS/peakCalling2.R` | peaks calling by MACS 2 |
| extractReads_MQ | `ZGXCode/2.Bioinformatics/BasicTools_Samtools/extractReads_MQ.R` | 对BAM文件中的reads进行质量控制 |
| sam2bam | `ZGXCode/2.Bioinformatics/BasicTools_Samtools/sam2bam.R` | 使用samtools进行sam-bam文件转换 |
| getTotalReads | `ZGXCode/2.Bioinformatics/BasicTools_Samtools/statBAM.R` | 统计BAM文件中的total_reads, mapped_reads, unmapped_reads |
| subsampleReads | `ZGXCode/2.Bioinformatics/BasicTools_Samtools/subsampling.R` | 对比对后的bam文件进行向下抽样，以获得不同total reads数的bam文件 |
| liftOver | `ZGXCode/2.Bioinformatics/BasicTools_UCSC/liftOver.R` | 基于liftOver进行坐标转换 |
| Reverse_complementary_DNA | `ZGXCode/2.Bioinformatics/Bulk_Genomics/Reverse_complementary_DNA.R` | 获取DNA的反向互补序列 |
|  | `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/2_metab_preprocessing.R` |  |
|  | `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/3_metab_reducedim.R` |  |
|  | `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/4_metab_diff.R` |  |
|  | `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/5_matab_mapping.R` |  |
|  | `ZGXCode/2.Bioinformatics/Bulk_Metabolomics/metab_liwang/6_metab_enrichment.R` |  |
| bowtie2, bowtie2_core | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/2.align2genome/bowtie2.R` | bowtie2转换fastq文件到bam，注意每次只能处理一个样本 |
| hisat2_core | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/2.align2genome/hisat2_core.R` | hisat2比对fastq文件到bam |
| quantify_kallisto, make.index, ks.quantitation, transcript2gene.quant_kallisto | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/3.Quantification/quantify_kallisto.R` | 转录组定量表达-kallisto/salmon |
| quantify_salmon, salmon.index, salmon.quant, transcript2gene.quant | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/3.Quantification/quantify_salmon.R` | 使用salmon对RNA-seq进行定量 |
| quantify_stringtie | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/3.Quantification/quantify_stringtie.R` | 使用stringtie量化转录组数据 |
| read_count | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/3.Quantification/read_count.R` | 计算read counts |
| tximportDESeq2Diff | `ZGXCode/2.Bioinformatics/Bulk_Transcriptome/3.Quantification/tximportDESeq2Diff.R` |  |
| get_Phylo_Tree_bin | `ZGXCode/2.Bioinformatics/Genomics_Clone_Structure/get_Phylo_Tree_bin.R` | 基于突变的0-1矩阵，构建系统发生树 |
|  | `ZGXCode/2.Bioinformatics/Genomics_Conservation/getCons.R` | 计算输入的基因组区间的保守性 |
| get_mut_inter_fisher | `ZGXCode/2.Bioinformatics/Genomics_Mutation_Interactions/get_mut_inter_fisher.R` | 利用列联表检验识别突变共发生和互斥 |
| funLogLikelihood, funGradient, funEstimate, funAdd1, funMaxS, funMaxSSimu, funGlobalTest, funAdd1RealData, funDrop1RealData, funSelect, tempFun, funPrintMEGS, funPlotMutationMat, funPlotMEGS, funMEGSA | `ZGXCode/2.Bioinformatics/Genomics_Mutation_Interactions/MEGSA.R` | 计算突变互斥共发生 |
| plink_filter | `ZGXCode/2.Bioinformatics/GWAS_MR/GWAS_analysis/plink_filter.R` | 使用plinkv1.9对plink数据的格式进行质控（包括缺失率，性别，最小等位基因频率及哈温质控） |
| plink_format_change | `ZGXCode/2.Bioinformatics/GWAS_MR/GWAS_analysis/plink_format_change.R` | 使用plink2将bgen和sample文件转换为可分析的fam，bim，bed文件 |
| plink_het_remove | `ZGXCode/2.Bioinformatics/GWAS_MR/GWAS_analysis/plink_het_remove.R` | 使用plinkv1.9对plink数据的格式进行杂合率检验并过滤样本 |
| Correct_MR_result | `ZGXCode/2.Bioinformatics/GWAS_MR/Mendelian_randomization/Correct_MR_result.R` | 对TwosampleMR产生的MR结果进行检验和校正 |
| TwosampleMR | `ZGXCode/2.Bioinformatics/GWAS_MR/Mendelian_randomization/TwosampleMR.R` | 进行五种方法（MR-egger,IVW,Weight median,Simple mode, Weighted mode）的两样本孟德尔随机研究(使用该函数必须在联网状态) |
| Visualize_MR_result | `ZGXCode/2.Bioinformatics/GWAS_MR/Mendelian_randomization/Visualize_MR_result.R` | 对TwosampleMR产生的MR结果画出散点图和森林图 |
| snp_gene_convert | `ZGXCode/2.Bioinformatics/GWAS_MR/snp_gene_convert.R` | biomaRt 将SNP的rs编号映射到基因上 |
| checkOutChrRange | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/filterChrom.R` | 检查区间是否超出染色体范围（该函数被重复定义多次，需要重写以及去除冗余定义） |
| getRelativeDist | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/getRelativeDist.R` | 计算一个集合内的区间相对距离（可能有问题，使用的时候需要再查一下有没有好用的package） |
| getSummit_Extend, getSummit | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/getSummit_Extend.R` | 获取区间的中点 (summit) |
| IDR | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/IDR.R` | 评价两个区间集合的一致性 |
| mergeRegions | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/mergeRegions.R` | 调用bedtools进行区间合并 |
| overlapRegion | `ZGXCode/2.Bioinformatics/Suite_GenomicRegions/overlapRegion.R` | 计算两个区间集合的overlap |
| FunctionCombat | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/BatchCorrection/FunctionComBat.R` | 批次矫正-ComBat是基于经典贝叶斯的分析方法，运用已知的批次信息对高通量数据进行批次校正 |
| ChIPCompDiff | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Diff_Exprs/ChIPComp.R` | 计算全基因组差异的peaks，基于ChIPCompDiff包(需要重写) |
| diff_DESeq2 | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Diff_Exprs/diff_DESeq2.R` | 计算样本间差异--DESeq2 (测序数据) |
| diff_edgeR | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Diff_Exprs/diff_edgeR.R` | 计算样本间差异--edgeR (测序数据)（未整理） |
| diff_limma | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Diff_Exprs/diff_limma.R` | 计算样本间差异--limma(芯片/数据服从正态分布) |
| convert_normalized_read_counts, scale_read_count | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Normalization/convert_normalized_read_counts.R` | 标准化表达谱数据，raw read counts以及各种标准化方法的互相转换（正在处理） |
| count2TPM, count2TPM_core | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Normalization/count2TPM.R` | 将RNA-seq raw count matrix转换为TPM |
| extract_ExonLength_hs, get_map | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Normalization/extract_ExonLength_hs.R` | 根据输入的gtf文件 提取gene_id gene_name gene_type 以及每个基因的非重叠exon长度（适用于Homo_sapiens） |
| extract_ExonLength_mm, get_map | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/Normalization/extract_ExonLength_mm.R` | 根据输入的gtf文件 提取gene_id gene_name gene_type 以及每个基因的非重叠exon长度(适用于mouse) |
|  | `ZGXCode/2.Bioinformatics/Suite_Signal_Processing/queryBW.R` | 基于bigwig文件，计算给定区间对的信号 |
## ZGXCode/3.DataScience
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| classify_1D | `ZGXCode/3.DataScience/Clustering/classify_1D.R` | 一维聚类（寻找cutoff） |
| get_nmf_res | `ZGXCode/3.DataScience/Clustering/get_nmf_res.R` | 进行非负矩阵分解 |
| getConsensusCluster | `ZGXCode/3.DataScience/Clustering/getConsensusCluster.R` | 一致性聚类 |
| inflectionPoint | `ZGXCode/3.DataScience/Clustering/inflectionPoint.R` | 求曲线拐点 |
| opt_cluster_num | `ZGXCode/3.DataScience/Clustering/opt_cluster_num.R` | 基于NbClust中计算的30种指标，确定最佳的聚类数(Optimal number of clusters, k) |
| visual_cc_res | `ZGXCode/3.DataScience/Clustering/visual_cc_res.R` | 针对一致性聚类(getConsensusCluster.R)的结果进行可视化 |
| cor_asymmetry | `ZGXCode/3.DataScience/Correlation/cor_asymmetry.R` | 计算两个矩阵中特征的相关性 |
| filter_arr | `ZGXCode/3.DataScience/DataCleaning/filter_arr.R` | 对矩阵进行过滤 |
| normalize | `ZGXCode/3.DataScience/DataCleaning/normalize.R` | 数值型矩阵标准化 |
| handle_outlier | `ZGXCode/3.DataScience/DataCleaning/Outlier/handle_outlier.R` | 识别并处理离群值 |
| noise.filter | `ZGXCode/3.DataScience/DataCleaning/Outlier/noise.filter.R` | 利用DBSCAN算法删除噪声点。 |
| preprocess_missing_val, preprocess_vector | `ZGXCode/3.DataScience/DataCleaning/preprocess_missing_val.R` | 处理缺失值NA |
| Filter2DataFrame | `ZGXCode/3.DataScience/DataManipulation/BasicOperation_xlw/Filter2DataFrame.R` |  |
| list2dataFrame | `ZGXCode/3.DataScience/DataManipulation/BasicOperation_xlw/list2dataFrame.R` |  |
| tapplyMeanbarplot | `ZGXCode/3.DataScience/DataManipulation/BasicOperation_xlw/tapplyMeanbarplot.R` |  |
| convArrType | `ZGXCode/3.DataScience/DataManipulation/convArrType.R` | 矩阵类型转换，将矩阵在long和wide之间进行转换 (dataframe2ggplot, 由此函数升级而来) |
| merge2df | `ZGXCode/3.DataScience/DataManipulation/merge2df.R` | 转换不同长度的list为矩阵 |
| splitVector | `ZGXCode/3.DataScience/DataManipulation/splitVector.R` | 将数值型向量分割成近似或相等长度的list |
| summary_data | `ZGXCode/3.DataScience/DataManipulation/summary_data.R` | 对数据进行总体统计 |
| compute_tsne | `ZGXCode/3.DataScience/DimensionalityReduction/compute_tsne.R` | 根据基因表达谱，计算tsne坐标 |
| FunctionPCA | `ZGXCode/3.DataScience/DimensionalityReduction/FunctionPCA.R` |  |
| processEXP_ICA, ICnumber, performICA | `ZGXCode/3.DataScience/DimensionalityReduction/performICA.R` |  |
| umap.plot | `ZGXCode/3.DataScience/DimensionalityReduction/umap.plot.R` | 根据getSubpopulation得到的结果进行UMAP降维可视化 |
| test_normality | `ZGXCode/3.DataScience/Distribution/test_normality.R` | 计算分布的偏态性 |
| dataExplore_cons | `ZGXCode/3.DataScience/Explore/dataExplore_cons.R` | 探索数值型特征的数据分布 |
| ensemble_model_predict | `ZGXCode/3.DataScience/MachineLearning/ensemble_model_predict.R` | 利用ensemble model进行预测，并评估AUC |
| machine_learning_cv | `ZGXCode/3.DataScience/MachineLearning/machine_learning_cv.R` | 构建机器学习模型并进行交叉证实 |
| machine_learning | `ZGXCode/3.DataScience/MachineLearning/machine_learning.R` | 构建机器学习模型 |
| ROC | `ZGXCode/3.DataScience/MachineLearning/PredictorsRocSummary.R` | ROC曲线-绘制预测子的ROC曲线 |
|  | `ZGXCode/3.DataScience/MachineLearning/reg_core.R` | 构建机器学习模型 -- lasso回归 |
| reg_lasso | `ZGXCode/3.DataScience/MachineLearning/reg_lasso.R` | 构建机器学习模型 -- lasso回归 |
| split_matrix_cv | `ZGXCode/3.DataScience/MachineLearning/split_matrix_cv.R` | 构建交叉证实数据list |
| summary_AUC | `ZGXCode/3.DataScience/MachineLearning/summary_AUC.R` | 计算AUC并输出ROC曲线 |
| getSignatureScore, rowMedians | `ZGXCode/3.DataScience/Scoring/getSignatureScore.R` | 生成signature score矩阵 |
| gsva_score | `ZGXCode/3.DataScience/Scoring/gsva_score.R` | 利用表达谱矩阵计算单样本的功能分数(gsva, ssGSEA, .etc ) |
| continuous_compare_predictor | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/ContinuousPredictorResponseTest.R` |  |
| discrete_compare | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/DiscretePredictorResponseTest.R` | 离散型变量与应答变量构建列联表进行相关性检验 |
| Extract_CI_OR_glm | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/Extract_CI_OR_glm.R` |  |
| glm_function, univariate.glm, multivariate.glm | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/GlmFunction.R` | 对临床变量进行单多因素logistic分析，以表格形式输出结果 |
| ORR_Compute | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/ObjectiveResponseRate_ComputeTest.R` |  |
| penalized.logistic | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/penalized.logistic.R` |  |
| model.compare, predictor.impact | `ZGXCode/3.DataScience/StatisticTest/BioStat_xlw/predictors.model.compare.R` |  |
| getChisqTest, thFreq | `ZGXCode/3.DataScience/StatisticTest/getChisqTest.R` | 列联表检验 |
| getHyperTest | `ZGXCode/3.DataScience/StatisticTest/getHyperTest.R` | 超几何检验 |
| MutClassChisq | `ZGXCode/3.DataScience/StatisticTest/MutClassChisq.R` | 使用卡方检验计算突变与分类变量的关联显著性 |
## ZGXCode/4.Plotting
| 函数 / 对象 | 文件 | 说明 |
|---|---|---|
| getBarplot | `ZGXCode/4.Plotting/BasicGraphics/barplot/getBarplot.R` |  |
| getBarplotMulti | `ZGXCode/4.Plotting/BasicGraphics/barplot/getBarplotMulti.R` |  |
| getBiBarplot | `ZGXCode/4.Plotting/BasicGraphics/barplot/getBiBarplot.R` |  |
| getStackBarplot_markdown | `ZGXCode/4.Plotting/BasicGraphics/barplot/getStackBarplot_markdown.R` |  |
| getStackBarplot | `ZGXCode/4.Plotting/BasicGraphics/barplot/getStackBarplot.R` |  |
| getBoxplot_markdown | `ZGXCode/4.Plotting/BasicGraphics/getBoxplot/getBoxplot_markdown.R` |  |
| getBoxplot | `ZGXCode/4.Plotting/BasicGraphics/getBoxplot/getBoxplot.R` |  |
| getBinHeatmap | `ZGXCode/4.Plotting/BasicGraphics/heatmap/getBinHeatmap.R` |  |
| getHeatmap | `ZGXCode/4.Plotting/BasicGraphics/heatmap/getHeatmap.R` |  |
| heatmap0 | `ZGXCode/4.Plotting/BasicGraphics/heatmap/heatmap0.R` |  |
| basicDensityPlot | `ZGXCode/4.Plotting/BasicGraphics/lines/basicDensityPlot.R` |  |
| densityLines.xiao | `ZGXCode/4.Plotting/BasicGraphics/lines/densityLines.xiao.R` |  |
| getDensityPlot | `ZGXCode/4.Plotting/BasicGraphics/lines/getDensityPlot.R` | 画密度图，在每条density的最大位置处，添加了一条垂线，并注明该垂线所在位置的x值 |
| pieChart | `ZGXCode/4.Plotting/BasicGraphics/pieChart.R` | 饼图 |
| simpleSatter | `ZGXCode/4.Plotting/BasicGraphics/scatterplot/scatterplot.R` | 简单散点图 |
| VennPlot | `ZGXCode/4.Plotting/BasicGraphics/VennPlot.R` | 韦恩图（Venn） |
| correlation.heatmap | `ZGXCode/4.Plotting/BioPlot_xlw/correlation.heatmap.R` |  |
| correlation.pointplot | `ZGXCode/4.Plotting/BioPlot_xlw/correlation.pointplot.R` |  |
| Foresplot | `ZGXCode/4.Plotting/BioPlot_xlw/ForestPlot.R` |  |
| ggplot_bar1, ggplot_bar2 | `ZGXCode/4.Plotting/BioPlot_xlw/ggplot_bar.R` |  |
| ggplot_boxplot_scatter | `ZGXCode/4.Plotting/BioPlot_xlw/ggplot_box.R` |  |
| ggplot_ScatterPlot1, ggplot_bubble1, ggplot_bubble2 | `ZGXCode/4.Plotting/BioPlot_xlw/ggplot_ScatterPlot.R` |  |
| heatmapRearrange | `ZGXCode/4.Plotting/BioPlot_xlw/heatmapRearrange.R` |  |
| HR_P_boxplot | `ZGXCode/4.Plotting/BioPlot_xlw/HR_P_boxplot.R` |  |
| Order_ggplot | `ZGXCode/4.Plotting/BioPlot_xlw/Order_ggplot.R` |  |
| SignaficanceMatrixScatterPlot | `ZGXCode/4.Plotting/BioPlot_xlw/SignaficanceMatrixScatterPlot.R` |  |
| f.ideogram.conf, f.ideogram.position.conf, f.ideogram.label.conf, f.bands.conf, f.ticks.conf | `ZGXCode/4.Plotting/Circos/chromosome.R` |  |
| circosPlot.ser, creat.circos.plot.data.ser, creat.circos.links.ser, create.circos.zooms.ser | `ZGXCode/4.Plotting/Circos/circos_ser.R` | Circos |
| creat.circos.plot.data, creat.circos.links, create.circos.zooms, f.circos.conf, plot.data.track, plot.links, plot.zooms | `ZGXCode/4.Plotting/Circos/circos.conf.R` |  |
| conv2circosFormat | `ZGXCode/4.Plotting/Circos/conv2circosFormat.R` | 将区间数据转换为 circos 支持的格式 |
| getCircosData | `ZGXCode/4.Plotting/Circos/getCircosData.R` |  |
| creat.ideogram.data, circos | `ZGXCode/4.Plotting/Circos/global.R` |  |
| tempdir.xiao | `ZGXCode/4.Plotting/Circos/IO.R` |  |
|  | `ZGXCode/4.Plotting/Circos/possibleCols_Circos.R` |  |
| getColor_palette | `ZGXCode/4.Plotting/Colors/getColor_palette.R` | 提取颜色函数 |
| gradientColors | `ZGXCode/4.Plotting/Colors/gradientColors.R` | 取渐变色 |
| anatogram_ggplot | `ZGXCode/4.Plotting/ggplot2/anatogram_ggplot.R` | 利用ggplot输出人体解剖图 |
| barplot_ggplot | `ZGXCode/4.Plotting/ggplot2/barplot_ggplot.R` | 利用ggplot输出barplot |
| boxplot_ggpaired | `ZGXCode/4.Plotting/ggplot2/boxplot_ggpaired.R` | 利用ggplot输出boxplot_ggpaired |
| boxplot_ggplot2_ggarrange | `ZGXCode/4.Plotting/ggplot2/boxplot_ggplot2_ggarrange.R` | 利用ggplot输出boxplot |
| boxplot_ggplot2 | `ZGXCode/4.Plotting/ggplot2/boxplot_ggplot2.R` | 利用ggplot输出boxplot |
| densityPlot_ggplot | `ZGXCode/4.Plotting/ggplot2/densityPlot_ggplot.R` | 利用ggplot输出密度图 |
| dot_matrix_ggplot2 | `ZGXCode/4.Plotting/ggplot2/dot_matrix_ggplot2.R` | 利用ggplot2输出点阵图（连续型点图) |
| heatmap_flag, add.flag, repelled.y, strip.npc | `ZGXCode/4.Plotting/ggplot2/heatmap_flag.R` |  |
|  | `ZGXCode/4.Plotting/ggplot2/heatmap_ggplot.R` | 利用ggplot输出简单热图 |
| line_ggplot | `ZGXCode/4.Plotting/ggplot2/line_ggplot.R` | 利用ggplot输出线图 |
| multiplot_ggarrange | `ZGXCode/4.Plotting/ggplot2/multiplot_ggarrange.R` | 将多个ggplot绘制在同一个画板中(ggarrange) |
| multiplot_grid | `ZGXCode/4.Plotting/ggplot2/multiplot_grid.R` | 将多个ggplot绘制在同一个画板中(grid) |
| oddratio_ggplot | `ZGXCode/4.Plotting/ggplot2/oddratio_ggplot.R` | 利用ggplot输出oddratio dotplot |
| pie_ggplot | `ZGXCode/4.Plotting/ggplot2/pie_ggplot.R` | 利用ggplot输出饼图 |
| pie_matrix_ggplot2 | `ZGXCode/4.Plotting/ggplot2/pie_matrix_ggplot2.R` | 利用ggplot输出pie matrix |
| point_disc_ggplot | `ZGXCode/4.Plotting/ggplot2/point_disc_ggplot.R` | 利用ggplot输出point plot（离散型点图) |
| Sankey_Plot | `ZGXCode/4.Plotting/ggplot2/Sankey_Plot.R` | 绘制桑基图(Sankey Plot) |
| scatter_ggplot | `ZGXCode/4.Plotting/ggplot2/scatter_ggplot.R` | 利用ggplot输出散点图 |
| sunburst_ggplot | `ZGXCode/4.Plotting/ggplot2/sunburst_ggplot.R` | 生成sunburst (ggsunburst) |
| sunburst_plotly | `ZGXCode/4.Plotting/ggplot2/sunburst_plotly.R` | 生成sunburst (plotly) |
| upsetPlot | `ZGXCode/4.Plotting/ggplot2/upsetPlot.R` | 绘制upset plot |
| violin_ggplot2 | `ZGXCode/4.Plotting/ggplot2/violin_ggplot2.R` | 利用ggplot输出boxplot |
| volcano_plot | `ZGXCode/4.Plotting/ggplot2/volcano_plot.R` | 绘制火山图 |
| getComplexHeatmap | `ZGXCode/4.Plotting/Heatmap_Adv/ComplexHeatmap/getComplexHeatmap.R` | 绘制ComplexHeatmap |
| getData_ComplexHeatmap | `ZGXCode/4.Plotting/Heatmap_Adv/ComplexHeatmap/getData_ComplexHeatmap.R` | 构建complexHeatmap函数需要的数据list |
| EnrichedHeatmap.convArr2normalizeToMatrix | `ZGXCode/4.Plotting/Heatmap_Adv/EnrichedHeatmap/EnrichedHeatmap.convArr2normalizeToMatrix.R` | 转换数据矩阵到 EnrichedHeatmap 格式 |
| getEnrichedHeatmap | `ZGXCode/4.Plotting/Heatmap_Adv/EnrichedHeatmap/getEnrichedHeatmap.R` | 绘制EnrichedHeatmap |
| getSplitArrFromDeepTools | `ZGXCode/4.Plotting/Heatmap_Adv/EnrichedHeatmap/getSplitArrFromDeepTools.R` | 分割 DeepTools 矩阵到 complexHeatmap 格式 |
| getCircleHeatmap | `ZGXCode/4.Plotting/Heatmap_Adv/getCircleHeatmap.R` | 输出corrplot |
| KEGG_plot | `ZGXCode/4.Plotting/KEGG.plot/KEGG_plot.R` | 绘制KEGG通路图 |
| getData_OncoPrint | `ZGXCode/4.Plotting/Oncoprint/getData_OncoPrint.R` | 转换数据到oncoprint格式 |
| getOncoPrint, alter_fun_my, background, HOMDEL, AMP, MUT | `ZGXCode/4.Plotting/Oncoprint/getOncoPrint.R` | 突变landscape (ComplexHeatmap::oncoPrint) |
| plot_cn_freq | `ZGXCode/4.Plotting/plot_genomic_data/plot_cn_freq.R` | 绘制copy number frequency plot |
| drugProfile, CorrectDrugName.TCGA, preprocess.drug, plotDrugProfile, unit.drugName | `ZGXCode/4.Plotting/Timeline/drug_timeline.R` | 绘制TCGA的患者药物使用图谱 |
|  | `ZGXCode/4.Plotting/Timeline/gantt_chart.R` | 输出甘特图 (gantt-charts) |
