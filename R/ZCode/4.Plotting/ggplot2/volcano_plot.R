#' @TODO 绘制火山图
#' @param  input  输入数据，数值型矩阵，
# 必须具有行名（用于genes_highlight），必须包含logFC, P.Value, adj.P.Val
# 其中P.Value, adj.P.Val可以只有一个
# 例如：
# > head(input)
#           logFC AveExpr      t   P.Value adj.P.Val       B 
# HBB     0.41429   3.426  4.883 3.534e-05    0.7132 2.27346        
# JAM3   -0.11883   2.269 -4.483 1.068e-04    0.8959 1.28299        
# TRIM25  0.07971   2.984  4.403 1.332e-04    0.8959 1.08527        
# CILP2  -0.30285   2.751 -4.171 2.521e-04    0.9994 0.51354        
# YWHAH   0.13084   2.177  4.133 2.799e-04    0.9994 0.42017        
# ELMOD3  0.06628   2.888  3.988 4.151e-04    0.9994 0.06729        
#' @param  output  输出文件路径
#' @param  log2fc_cutoff  log2fc的阈值，abs(ogFC)>log2fc_cutoff的认为是差异基因
#' @param  pval_cutoff  显著性水平阈值，小于该值的认为是显著差异基因
#' @param  padj_cutoff  显著性水平阈值，小于该值的认为是显著差异基因
# padj_cutoff=NULL时，将会使用pval_cutoff，且y轴将会是"-log10(P-value)"，否则为"-log10(adj.P.Val)"
#' @param  genes_highlight 需要在图中标记的基因名，需要与input的行名一致
# > head(genes_highlight)
# [1] "RP11-368I23.2" "RP11-742D12.2" "RAB4B"         "AP000892.6"   
# [5] "C12orf5"       "RNF44" 
#' @param  color_map  颜色对应，将会结合log2fc_cutoff和pval_cutoff（或者padj_cutoff）进行对应颜色的标记
#' @param  width  输出pdf的宽度(inches)
#' @param  height  输出pdf的高度(inches)
#' @returnType  data.frame
#' @return  显著差异的基因矩阵
#'
#' @author  ZGX
#
volcano_plot <- function(input=NULL, output=NULL, log2fc_cutoff=1.5, pval_cutoff=0.05, title=NULL,
    padj_cutoff=0.05, genes_highlight=NULL, color_map=c(Down="blue", Not="grey", Up="red"), 
    width=7, height=7, dpi=300, device="pdf"){
    library(ggplot2)
    library(ggrepel)
    # library(ggthemes)
    library(grid)
    # 设定标签
    diff_label <- rep("Not", dim(input)[1])
    # 基于Pvalue和adjusted Pvalue阈值，提取显著差异的索引
    
    ylab_str <- "-log10(P-value)"
    sig_idx <- NA
    if(!is.null(padj_cutoff)){
        sig_idx <- which(input$adj.P.Val<padj_cutoff)
        ylab_str <- "-log10(adj.P.Val)"
    }else{
        sig_idx <- which(input$P.Value<pval_cutoff)
    }
    # 基于fold change阈值，提取上调和下调
    up_idx <- intersect(sig_idx, which(input$logFC>log2fc_cutoff))
    down_idx <- intersect(sig_idx, which(input$logFC<(-log2fc_cutoff)))
    if(length(up_idx)>0)
        diff_label[up_idx] <- "Up"
    if(length(down_idx)>0)
        diff_label[down_idx] <- "Down"
    # 合并标签
    diff_gene_arr <- data.frame(input, diff_label=diff_label)
    print(head(diff_gene_arr))
    # 构建火山图对象
    volcano_ggobj <- NA
    if(!is.null(padj_cutoff)){
        volcano_ggobj <- ggplot(data=diff_gene_arr, aes(x=logFC, y=-log10(adj.P.Val), color=diff_label, fill=diff_label))
    }else{
        volcano_ggobj <- ggplot(data=diff_gene_arr, aes(x=logFC, y=-log10(P.Value), color=diff_label, fill=diff_label))
    }
    volcano_ggobj <- volcano_ggobj + 
        scale_color_manual(breaks=names(color_map), values=color_map) +
        geom_point(alpha=0.4, size=1.2) +
        # xlim(c(-4, 4)) +
        # ylim(c(0, 7.5)) +
        theme_bw(base_size = 12) +
        geom_vline(xintercept=c(-log2fc_cutoff, log2fc_cutoff), lty=4, col="grey", lwd=0.6) +
        geom_hline(yintercept= -log10(0.05), lty=4, col="grey", lwd=0.6) +
        theme(legend.position="right",
            panel.grid=element_blank(),
            legend.title = element_blank(),
            legend.text= element_text(face="bold", color="black",family = "Times", size=8),
            plot.title = element_text(hjust = 0.5),
            axis.text.x = element_text(face="bold", color="black", size=12),
            axis.text.y = element_text(face="bold", color="black", size=12),
            axis.title.x = element_text(face="bold", color="black", size=12),
            axis.title.y = element_text(face="bold",color="black", size=12)) +
        labs(x="log2(Fold Change)", y=ylab_str, title=title)

    if(!is.null(genes_highlight)){
        # 添加关注的点的基因名
        input2 <- data.frame(diff_gene_arr, gene=rownames(diff_gene_arr))
        input_text_repel <- input2[which(input2[, "gene"] %in% genes_highlight), , drop=FALSE]
        input_text_repel[, "gene"] <- as.factor(input_text_repel[, "gene"])
        if(is.null(padj_cutoff)){
            volcano_ggobj <- volcano_ggobj + geom_text_repel(data = input_text_repel,
                mapping=aes(x=logFC, y=-log10(P.Value), label = gene), 
                min.segment.length = 0)
        }else{
            volcano_ggobj <- volcano_ggobj + geom_text_repel(data = input_text_repel,
                mapping=aes(x=logFC, y=-log10(adj.P.Val), label = gene), 
                min.segment.length = 0)
        }
        
            # ,
            # size = 3, segment.color = "black")
            # segment.size = 0.5, segment.alpha = NULL, min.segment.length = 0)
            # , size = 3, segment.color = "black", show.legend = FALSE,
            # segment.size = 0.5, segment.alpha = NULL, min.segment.length = 0) 
    }
    # 输出图片
    ggsave(filename=output, plot = volcano_ggobj, device = device, width=width, height=height, dpi = dpi)
    # pdf(output, width=width, height=height)
    # grid.draw(volcano_ggobj)
    # dev.off()
    # 构建返回值矩阵
    sig_change_idx <- which(diff_label!="Not")
    if(length(sig_change_idx)>0){
        return(diff_gene_arr[sig_change_idx,])
    }else{
        return(NA)
    }
}