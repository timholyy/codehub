#' @TODO 功能富集（GO, KEGG, GSEA）
#' @param inputgenes 输入基因，
# 对于GO和KEGG富集来说，必须是ENTREZ ID
# > head(inputgenes)
# [1] "4312"  "8318"  "10874" "55143" "55388" "991"
# 对于GSEA来说，必须是名字为ENTREZ ID的数值向量，该数值代表基因的foldchange
# > head(inputgenes)
#     4312     8318    10874    55143    55388      991 
# 4.572613 4.514594 -4.418218 4.144075 -3.876258 3.677857 
#' @param min_size 判断显著富集时，要求最少overlap多少基因
#' @param cutoff 显著性阈值
#' @param adjustMethod 多重检验校正的方法
#' @param enrich_type 富集分析类型，支持GO, KEGG, GSEA，默认GO富集
#' @param simplify 对于GO 富集，是否进行去冗余
# To simplify enriched GO result, we can use slim version of GO and use enricher function to analyze.
# Another strategy is to use GOSemSim to calculate similarity of GO terms and remove those highly similar terms by keeping one representative term. 
# To make this feature available to clusterProfiler users, I develop a simplify method to reduce redundant GO terms from output of enrichGO function.
#
# 以下参数只有在enrich_type="GSEA"时，才有效
#' @param TERM2GENE_set 进行GSEA富集分析的基因集合，必须是两列矩阵，且列名必须为c("ont", "gene")，第一列为set name，第二列为ENTREZ ID
# > head(TERM2GENE_set)
#                                ont gene
# 1 HALLMARK_TNFA_SIGNALING_VIA_NFKB 3726
# 2 HALLMARK_TNFA_SIGNALING_VIA_NFKB 2920
# 3 HALLMARK_TNFA_SIGNALING_VIA_NFKB  467
# 4 HALLMARK_TNFA_SIGNALING_VIA_NFKB 4792
# 5 HALLMARK_TNFA_SIGNALING_VIA_NFKB 7128
# 6 HALLMARK_TNFA_SIGNALING_VIA_NFKB 5743
#
#' @param GSEA_set 当TERM2GENE_set=NULL时有效，从MsigDB上下载的一些基因集合
#' @param MsigDB_Gene_Set_Home GSEA_set指定基因集合文件的存储目录
#
#' @returnType clusterProfiler enrichResult (GO, KEGG) 或 gseaResult (GSEA) object
#' @return 
#
#' @author ZGX
#
clusterProfiler_enrich <- function(inputgenes=NULL, min_size=5, cutoff=0.05, adjustMethod=c("BH", "fdr", "none"), enrich_type=c("GO", "KEGG", "GSEA"), simplify=FALSE,
  TERM2GENE_set=NULL, org_db="human", GSEA_gmtfile="~/Documents/Data/Gene_Set/MsigDB/h.all.v7.0.entrez.gmt", nPerm=1000){
  # All gene sets 	
      # Current MSigDB gene sets, gene symbols 	msigdb.v7.1.symbols.gmt
      # Current MSigDB gene sets, NCBI (Entrez) Gene IDs 	msigdb.v7.1.entrez.gmt
      # Current MSigDB xml file 	msigdb_v7.1.xml
  #
  # h: hallmark gene sets 	
      # hallmark gene sets, gene symbols 	h.all.v7.1.symbols.gmt
      # hallmark gene sets, NCBI (Entrez) Gene IDs 	h.all.v7.1.entrez.gmt
  #
  # c1: positional gene sets 	
      # positional gene sets, gene symbols 	c1.all.v7.1.symbols.gmt
      # positional gene sets, NCBI (Entrez) Gene IDs 	c1.all.v7.1.entrez.gmt
  #
  # c2: curated gene sets 	
      # all curated gene sets, gene symbols 	c2.all.v7.1.symbols.gmt
      # all curated gene sets, NCBI (Entrez) Gene IDs 	c2.all.v7.1.entrez.gmt
      # chemical and genetic perturbations, gene symbols 	c2.cgp.v7.1.symbols.gmt
      # chemical and genetic perturbations, NCBI (Entrez) Gene IDs 	c2.cgp.v7.1.entrez.gmt
      # all canonical pathways, gene symbols 	c2.cp.v7.1.symbols.gmt
      # all canonical pathways, NCBI (Entrez) Gene IDs 	c2.cp.v7.1.entrez.gmt
      # BioCarta gene sets, gene symbols 	c2.cp.biocarta.v7.1.symbols.gmt
      # BioCarta gene sets, NCBI (Entrez) Gene IDs 	c2.cp.biocarta.v7.1.entrez.gmt
      # KEGG gene sets, gene symbols 	c2.cp.kegg.v7.1.symbols.gmt
      # KEGG gene sets, NCBI (Entrez) Gene IDs 	c2.cp.kegg.v7.1.entrez.gmt
      # PID gene sets, gene symbols 	c2.cp.pid.v7.1.symbols.gmt
      # PID gene sets, NCBI (Entrez) Gene IDs 	c2.cp.pid.v7.1.entrez.gmt
      # Reactome gene sets, gene symbols 	c2.cp.reactome.v7.1.symbols.gmt
      # Reactome gene sets, NCBI (Entrez) Gene IDs 	c2.cp.reactome.v7.1.entrez.gmt
  #
  # c3: regulatory target gene sets 	
      # all regulatory target gene sets, gene symbols 	c3.all.v7.1.symbols.gmt
      # all regulatory target gene sets, NCBI (Entrez) Gene IDs 	c3.all.v7.1.entrez.gmt
      # All microRNA targets, gene symbols 	c3.mir.v7.1.symbols.gmt
      # All microRNA targets, NCBI (Entrez) Gene IDs 	c3.mir.v7.1.entrez.gmt
      # MIRDB targets, gene symbols 	c3.mir.mirdb.v7.1.symbols.gmt
      # MIRDB targets, NCBI (Entrez) Gene IDs 	c3.mir.mirdb.v7.1.entrez.gmt
      # Legacy microRNA targets, gene symbols 	c3.mir.mir_legacy.v7.1.symbols.gmt
      # Legacy microRNA targets, NCBI (Entrez) Gene IDs 	c3.mir.mir_legacy.v7.1.entrez.gmt
      # All transcription factor targets, gene symbols 	c3.tft.v7.1.symbols.gmt
      # All transcription factor targets, NCBI (Entrez) Gene IDs 	c3.tft.v7.1.entrez.gmt
      # GTRD targets, gene symbols 	c3.tft.gtrd.v7.1.symbols.gmt
      # GTRD targets, NCBI (Entrez) Gene IDs 	c3.tft.gtrd.v7.1.entrez.gmt
      # Legacy transcription factor targets, gene symbols 	c3.tft.tft_legacy.v7.1.symbols.gmt
      # Legacy transcription factor targets, NCBI (Entrez) Gene IDs 	c3.tft.tft_legacy.v7.1.entrez.gmt
  #
  # c4: computational gene sets 	
      # all computational gene sets, gene symbols 	c4.all.v7.1.symbols.gmt
      # all computational gene sets, NCBI (Entrez) Gene IDs 	c4.all.v7.1.entrez.gmt
      # cancer gene neighborhoods, gene symbols 	c4.cgn.v7.1.symbols.gmt
      # cancer gene neighborhoods, NCBI (Entrez) Gene IDs 	c4.cgn.v7.1.entrez.gmt
      # cancer modules, gene symbols 	c4.cm.v7.1.symbols.gmt
      # cancer modules, NCBI (Entrez) Gene IDs 	c4.cm.v7.1.entrez.gmt
  #
  # c5: gene ontology (GO) gene sets 	
      # all GO gene sets, gene symbols 	c5.all.v7.1.symbols.gmt
      # all GO gene sets, NCBI (Entrez) Gene IDs 	c5.all.v7.1.entrez.gmt
      # GO biological processes, gene symbols 	c5.bp.v7.1.symbols.gmt
      # GO biological processes, NCBI (Entrez) Gene IDs 	c5.bp.v7.1.entrez.gmt
      # GO cellular components, gene symbols 	c5.cc.v7.1.symbols.gmt
      # GO cellular components, NCBI (Entrez) Gene IDs 	c5.cc.v7.1.entrez.gmt
      # GO molecular functions, gene symbols 	c5.mf.v7.1.symbols.gmt
      # GO molecular functions, NCBI (Entrez) Gene IDs 	c5.mf.v7.1.entrez.gmt
  #
  # c6: oncogenic signatures gene sets 	
      # all oncogenic signatures gene sets, gene symbols 	c6.all.v7.1.symbols.gmt
      # all oncogenic signatures gene sets, NCBI (Entrez) Gene IDs 	c6.all.v7.1.entrez.gmt
  #
  # c7: immunologic signatures gene sets 	
      # all immunologic signatures gene sets, gene symbols 	c7.all.v7.1.symbols.gmt
      # all immunologic signatures gene sets, NCBI (Entrez) Gene IDs 	c7.all.v7.1.entrez.gmt
  # MsigDB_Gene_Set_Home="~/Documents/Data/Gene_Set/MsigDB/"){
  library(clusterProfiler)
  res <- NA
  if(enrich_type[1]=="GO"){
    if(org_db=="human"){
      org_db="org.Hs.eg.db"
    }else{
      org_db="org.Mm.eg.db"
    }
    res <- enrichGO(inputgenes, minGSSize=min_size, pvalueCutoff=cutoff, qvalueCutoff=cutoff, pAdjustMethod=adjustMethod[1], keyType="ENTREZID", ont="BP", OrgDb=org_db)
    if(simplify)
      res <- simplify(res, cutoff=0.7, by="p.adjust", select_fun=min, measure="Wang", semData=NULL)
  }
  if(enrich_type[1]=="KEGG"){
    if(org_db=="human"){
      org_db="hsa"
    }else{
      org_db="mmu"
    }
    res <- enrichKEGG(gene=inputgenes, minGSSize=min_size, pvalueCutoff=cutoff, qvalueCutoff=cutoff, pAdjustMethod=adjustMethod[1], keyType="ncbi-geneid", organism=org_db)
  }
  if(enrich_type[1]=="GSEA"){
    # 是否提供TERM2GENE_set，如果没有提供，则使用从MSigDB上下载的基因集合
    if(is.null(TERM2GENE_set)){
      # 提取用于GSEA的基因集合
      gmtfile <- GSEA_gmtfile
      # if(GSEA_set[1]=="hallmark_sets")
      #   gmtfile <- paste0(MsigDB_Gene_Set_Home, "h.all.v7.0.entrez.gmt")
      # if(GSEA_set[1]=="curated_sets")
      #   gmtfile <- paste0(MsigDB_Gene_Set_Home, "c2.all.v7.0.entrez.gmt")
      # if(GSEA_set[1]=="immunologic_signatures")
      #   gmtfile <- paste0(MsigDB_Gene_Set_Home, "c7.all.v7.0.entrez.gmt")
      # if(GSEA_set[1]=="GO_BP")
      #   gmtfile <- paste0(MsigDB_Gene_Set_Home, "c5.all.v7.0.entrez.gmt")  
      TERM2GENE_set <- read.gmt(gmtfile)
      colnames(TERM2GENE_set) <- c("ont", "gene")
      # TERM2GENE_set <- split(TERM2GENE_set, f=TERM2GENE_set[,"term"])
    }
    # gmtfile <- system.file("extdata", "c5.cc.v5.0.entrez.gmt", package="clusterProfiler")
    # c5 <- read.gmt(gmtfile)#前面俩行大概就是来选择GSEA的数据库用的，c5.cc.v5.0.entrez.gmt这里他事例用的是GO的cc数据库，这个可以调整的，参考GSEA的网站来选择
    # res <- enricher(gene1, TERM2GENE=c5)
    res <- GSEA(inputgenes, exponent=1, nPerm=nPerm, minGSSize=min_size, pvalueCutoff=cutoff, pAdjustMethod=adjustMethod[1], TERM2GENE=TERM2GENE_set, seed=FALSE, by="fgsea")
    # if(simplify)
    #   res <- simplify(res, cutoff=0.7, by="p.adjust", select_fun=min, measure="Wang", semData=NULL)
  }
  return(res)
}


# if(emap_plot){
#     pdf(outfile)
#     if(enrich_type!="GSEA"){
# emapplot(x, showCategory = 30, color = "p.adjust", layout = "kk", ...)
# clusterProfiler_plot <- function(input=NULL, outprefix=NULL){
#   # viewKEGG(obj, pathwayID, foldChange, color.low="blue", color.high="red", kegg.native=TRUE, out.suffix="clusterProfiler")
#   #       emapplot(res)
#   #       dotplot(ego, showCategory=30)
#   #       enrichMap(ego, vertex.label.cex=1.2, layout=igraph::layout.kamada.kawai)
#   #       plotGOgraph(ego)
#   #       gseaplot(gsecc, geneSetID="GO:0000779")
#   # viewKEGG  
#   #     }else{
#   #       gseaplot(res, by = "all", title = gse$Description[1], geneSetID = 1)
#   #     }
      
#   #     dev.off()
#   #   }


#   # GSEA
#   # https://mp.weixin.qq.com/s/rBNeXnU2C9mLQB3D8YIwUQ
#   # library(topGO)
#   # library(enrichplot)
#   # library(ggplot2)
#   # library(org.Hs.eg.db)#人类基因组注释相关的包
#   # library(DO.db)
#   # library(clusterProfiler)


# }



