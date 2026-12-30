#' @TODO 读取cBioPortal中下载的TCGA pancancer数据(SNA & CNA)
#' @param file_snv 输入SNV文件路径
#' @param file_cnv 输入CNV文件路径
#' @param out_dir 输出目录
#' @param mut_type_list 突变list，如果没有输入，则默认使用以下list
    # mut_type_list_default <- list(Missense_Mutation="missense_variant",
    #     Frameshift_Mutation="frameshift_variant",
    #     In_Frame_INDEL=c("inframe_insertion", "inframe_deletion"),
    #     Splice_Site=c("splice_acceptor_variant", "splice_donor_variant"),
    #     Stop_Mutation=c("stop_gained", "stop_lost"))
#' @returnType NULL
#' @return NULL
#'
#' @author ZGX
#
read_mut_cbioportal <- function(file_snv=NULL, file_cnv=NULL, out_dir=NULL, mut_type_list=NULL){
    checkDir(out_dir)
    # ====================================================================================================================================
    # 处理数据  -- SNV突变数据
    # ====================================================================================================================================
    # 读取数据
    data_SNV <- read.csv(file_snv, sep="\t", header=TRUE, check.names=FALSE)
    # 提取通过过滤的SNV
    data_SNV <- unique(data_SNV[which(data_SNV[,"FILTER"]=="PASS"), c("Tumor_Sample_Barcode", "Hugo_Symbol", "Consequence")])
    # 提取剩余全部的SNV consequence type
    consequence_type <- as.character(data_SNV[,"Consequence"])
    print("All consequence type in this data included:")
    print(table(consequence_type))
    # 参考以下标准进行SNV提取
    # vc_nonSyn: NULL. Provide manual list of variant classifications to be
    #       considered as non-synonymous. Rest will be considered as
    #       silent variants. Default uses Variant Classifications with
    #       High/Moderate variant consequences.
    #       http://asia.ensembl.org/Help/Glossary?id=535:
    #       "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
    #       "Translation_Start_Site","Nonsense_Mutation",
    #       "Nonstop_Mutation", "In_Frame_Del","In_Frame_Ins",
    #       "Missense_Mutation"
    mut_type_list_default <- list(Missense_Mutation="missense_variant",
        Frameshift_Mutation="frameshift_variant",
        In_Frame_INDEL=c("inframe_insertion", "inframe_deletion"),
        Splice_Site=c("splice_acceptor_variant", "splice_donor_variant"),
        Stop_Mutation=c("stop_gained", "stop_lost"))
    if(is.null(mut_type_list))
        mut_type_list <- mut_type_list_default
    # 根据mut_type_list提取突变数据
    cons_type_arr <- as.data.frame(matrix(NA, nrow=dim(data_SNV)[1], ncol=length(mut_type_list)))
    colnames(cons_type_arr) <- names(mut_type_list)
    for(mut_type in names(mut_type_list)){
        mut_idx <- unique(unlist(lapply(mut_type_list[[mut_type]], function(x){
            grep(x, consequence_type)
        })))
        cons_type_arr[mut_idx, mut_type] <- mut_type
    }
    # 合并consequence type
    cons_type_merge <- apply(cons_type_arr, 1, paste, collapse=";")
    cons_type_merge <- gsub("NA;", "", gsub(";NA", "", cons_type_merge))
    if(sum(cons_type_merge=="NA")>0)
        cons_type_merge[which(cons_type_merge=="NA")] <- NA
    # 替换数据
    data_SNV[,"Consequence"] <- cons_type_merge
    # 去除consequence type为NA的
    data_SNV <- unique(data_SNV[which(!is.na(cons_type_merge)), ])
    save(data_SNV, file=paste0(out_dir, "data_SNV.RData"))

    # ====================================================================================================================================
    # 处理数据  -- CNV突变数据
    # ====================================================================================================================================
    # 读取数据
    data_CNA <- read.csv(file_cnv, sep="\t", header=TRUE, check.names=FALSE)
    # 去除重复的基因
    duplicated_genes <- as.character(data_CNA[which(duplicated(data_CNA[, "Hugo_Symbol"])), "Hugo_Symbol"])
    if(length(duplicated_genes)>0){
        data_CNA <- data_CNA[-which(data_CNA[, "Hugo_Symbol"] %in% duplicated_genes),]
    }
    rownames(data_CNA) <- as.character(data_CNA[,"Hugo_Symbol"])
    # 替换数字为AMP和HOMDEL
    data_CNA <- data_CNA[, -c(1:2)]
    data_CNA <- as.matrix(data_CNA)
    mode(data_CNA) <- "character"
    data_CNA[which(data_CNA=="1")] <- NA
    data_CNA[which(data_CNA=="-1")] <- NA
    data_CNA[which(data_CNA=="0")] <- NA
    data_CNA[which(data_CNA=="2")] <- "AMP"
    data_CNA[which(data_CNA=="-2")] <- "HOMDEL"
    # 转换数据矩阵为长型
    data_CNA <- data.frame(Hugo_Symbol=rownames(data_CNA), data_CNA, check.names=FALSE)
    data_CNA_long <- convArrType(inputArr=data_CNA, keyCols="Hugo_Symbol", valueCols=colnames(data_CNA)[-1], wide2long=TRUE)
    data_CNA_long <- data_CNA_long[which(!is.na(data_CNA_long[,"value"])),]
    colnames(data_CNA_long) <- c("Hugo_Symbol", "Tumor_Sample_Barcode", "Consequence")
    data_CNA <- unique(data_CNA_long[, c("Tumor_Sample_Barcode", "Hugo_Symbol", "Consequence")])
    save(data_CNA, file=paste0(out_dir, "data_CNA.RData"))

    # ====================================================================================================================================
    # 合并SNV和CNV数据
    # ====================================================================================================================================
    idx_data_SNV <- paste(as.character(data_SNV[,"Hugo_Symbol"]), as.character(data_SNV[, "Tumor_Sample_Barcode"]), sep="_gene2pat_")
    idx_data_CNV <- paste(as.character(data_CNA[,"Hugo_Symbol"]), as.character(data_CNA[, "Tumor_Sample_Barcode"]), sep="_gene2pat_")
    data_CNA <- data.frame(data_CNA, idx=idx_data_CNV)
    data_SNV <- data.frame(data_SNV, idx=idx_data_SNV)
    data_merge <- unique(merge(data_SNV, data_CNA, by="idx", all=TRUE))
    consequence_merge <- paste(as.character(data_merge[, "Consequence.x"]), as.character(data_merge[, "Consequence.y"]), sep=";")
    consequence_merge <- gsub(";NA$", "", gsub("^NA;", "", gsub("^NA;NA$", "", consequence_merge)))
    # 填补NA数据
    na_idx <- which(is.na(data_merge[,"Tumor_Sample_Barcode.x"]))
    Tumor_Sample_Barcode <- as.character(data_merge[, "Tumor_Sample_Barcode.x"])
    Tumor_Sample_Barcode[na_idx] <- as.character(data_merge[na_idx, "Tumor_Sample_Barcode.y"])
    Hugo_Symbol <- as.character(data_merge[, "Hugo_Symbol.x"])
    Hugo_Symbol[na_idx] <- as.character(data_merge[na_idx, "Hugo_Symbol.y"])
    # 构建合并数据矩阵
    data_mut <- data.frame(Tumor_Sample_Barcode=Tumor_Sample_Barcode, Hugo_Symbol=Hugo_Symbol, Consequence=consequence_merge)
    # 需要删除的空列
    rm_idx <- unique(c(which(is.na(data_mut[,"Tumor_Sample_Barcode"])),
        which(is.na(data_mut[,"Hugo_Symbol"])),
        which(data_mut[,"Consequence"]==""),
        which(is.na(data_mut[,"Consequence"]))))
    if(length(rm_idx)>0)
        data_mut <- data_mut[-rm_idx, ]
    data_mut <- unique(data_mut)
    save(data_mut, file=paste0(out_dir, "data_mut.RData"))

    # ====================================================================================================================================
    # 合并SNV和CNV数据 - cBioPortal Style
    # ====================================================================================================================================
    # idx_data_SNV <- paste(as.character(data_SNV[,"Hugo_Symbol"]), as.character(data_SNV[, "Tumor_Sample_Barcode"]), sep="_gene2pat_")
    # idx_data_CNV <- paste(as.character(data_CNA[,"Hugo_Symbol"]), as.character(data_CNA[, "Tumor_Sample_Barcode"]), sep="_gene2pat_")
    # data_CNA <- data.frame(data_CNA, idx=idx_data_CNV)
    # data_SNV <- data.frame(data_SNV, idx=idx_data_SNV)
    data_SNV[, "Consequence"] <- "MUT"
    data_merge <- unique(merge(data_SNV, data_CNA, by="idx", all=TRUE))
    consequence_merge <- paste(as.character(data_merge[, "Consequence.x"]), as.character(data_merge[, "Consequence.y"]), sep=";")
    consequence_merge <- gsub(";NA$", "", gsub("^NA;", "", gsub("^NA;NA$", "", consequence_merge)))
    # 填补NA数据
    na_idx <- which(is.na(data_merge[,"Tumor_Sample_Barcode.x"]))
    Tumor_Sample_Barcode <- as.character(data_merge[, "Tumor_Sample_Barcode.x"])
    Tumor_Sample_Barcode[na_idx] <- as.character(data_merge[na_idx, "Tumor_Sample_Barcode.y"])
    Hugo_Symbol <- as.character(data_merge[, "Hugo_Symbol.x"])
    Hugo_Symbol[na_idx] <- as.character(data_merge[na_idx, "Hugo_Symbol.y"])
    # 构建合并数据矩阵
    data_mut_cbio <- data.frame(Tumor_Sample_Barcode=Tumor_Sample_Barcode, Hugo_Symbol=Hugo_Symbol, Consequence=consequence_merge)
    # 需要删除的空列
    rm_idx <- unique(c(which(is.na(data_mut_cbio[,"Tumor_Sample_Barcode"])),
        which(is.na(data_mut_cbio[,"Hugo_Symbol"])),
        which(data_mut_cbio[,"Consequence"]==""),
        which(is.na(data_mut_cbio[,"Consequence"]))))
    if(length(rm_idx)>0)
        data_mut_cbio <- data_mut_cbio[-rm_idx, ]
    data_mut_cbio <- unique(data_mut_cbio)
    save(data_mut_cbio, file=paste0(out_dir, "data_mut_cbio.RData"))
}
