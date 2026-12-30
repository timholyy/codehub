suppressWarnings(suppressMessages(library(circlize)))
suppressWarnings(suppressMessages(library(rjson)))
suppressWarnings(suppressMessages(library(rsvg)))
suppressWarnings(suppressMessages(library(stringr)))
suppressWarnings(suppressMessages(library(RColorBrewer)))
suppressWarnings(suppressMessages(library(phyloseq)))

color.ls <- list(
    "Classic" = c("#FF6A00","#FFD11A","#99A7FF","#5FC6FF","#ABDF67","#56D6B6","#80B3FF","#C06CEB","#FF6262","#815293","#FFCA80","#FF9933","#FF964A","#FFCC00","#A2AFFF","#6CCBFF","#ACEC58","#49F7CC","#A9CAFB","#DB94FF","#FF7F7F","#AF67CA","#FFB958","#FF9831"),
    "Vitality" = c("#2E8AE6","#36aee4","#17D8E6","#3DCC9C","#8ADD7A","#C0E673","#FEDF66","#FEB266","#FA7D64","#e7688f","#b45fbb","#717cdc","#5CA3EA","#7ACEF3","#79EEF6","#63DDB4","#A6EC99","#D2EC9D","#FCEBA7","#F9CA9B","#FCA08D","#F085A6","#C880CE","#939BDE"),
    "Retro" = c("#187679","#E6382E","#FFD119","#C27F35","#FE685F","#887A81","#CC525C","#FA9A4B","#44BBA4","#A7A09F","#5C9966","#86BF8B","#418E91","#E7716A","#F3D455","#C78E4F","#FE685F","#A8959F","#CC666E","#FAB276","#5BBDAA","#BDB3B1","#6DB97A","#A0D6A5"),
    "Summer" = c("#FF735A","#5BCCB6","#4782B3","#EB7BC0","#FFAA33","#FED840","#AB80F5","#EACC93","#5C9966","#A0C896","#EB8D8E","#CEAFAF","#FF9B89","#89DACB","#6FA1CA","#EC9DCE","#FFC26D","#FEE376","#C3A4F8","#F0DAB2","#77C785","#BBD8B4","#F1ADAE","#DCC6C6"),
    "Funny" = c("#7C54FF","#FED840","#2D928F","#69DFDC","#FFA367","#BDB6E4","#5AA4C9","#98D9AD","#5490DE","#C574D5","#FF5C5C","#9777FF","#FEE067","#58A8A6","#86E3E1","#FFB686","#CAC5E9","#7CB6D4","#8BE5A8","#77A7E5","#D190DD","#FF7D7D","#89D7E1"),
    "Refresh" = c("#F3C625","#439A60","#6DBDF2","#4670C2","#FF9139","#BDB6E4","#F35F25","#ECBA82","#8F6DD0","#C24664","#CF8395","#A69374","#F5D151","#69AE80","#8ACAF5","#6B8DCE","#FFA761","#CAC5E9","#F57F51","#F0C89B","#A58AD9","#CE6B83","#D99CAA","#B8A990"),
    "Mystery" = c("#3369FF","#36D2B8","#7258F3","#DB8D76","#47B359","#8545E6","#E0B18B","#0095FF","#52CC8F","#6675FF","#CC516E","#5CA9E6","#5C87FF","#5EDBC6","#8E79F5","#E2A491","#6CC27A","#9D6AEB","#E6C1A2","#33AAFF","#75D6A5","#8591FF","#D6748B","#7DBAEB"),
    "Spring" = c("#0F8299","#12B3B3","#6CD99F","#ACE673","#FFDB4D","#4C993D","#91B362","#40886A","#84C2B7","#278C78","#35CF80","#99B3CC","#3EA4B8","#57C8C8","#82DBAC","#B9EA8A","#FDDA54","#71B963","#B8D78E","#63B794","#98E2D5","#4EAC99","#78DCA9","#96B8D9"),
	"Science" =c ("#3A4892", "#ED0000", "#008B45", "#631879", "#00817F", "#BA0020", "#5F549A", "#A10055", "#7F807F", "#A93B52", "#9F6D25", "#545A62", "#50557D", "#8A5C4E", "#9A3C5D", "#883A77", "#96546A", "#626489", "#7E4372", "#C85113", "#407354", "#5C3B7B", "#657167", "#AC293F", "#774989", "#9D3860", "#727285", "#CC2C31", "#6E7E35", "#5E3F6D", "#3C6C7E", "#A54137", "#83497B", "#962866", "#8D6B75", "#51568D", "#666D92", "#ED7777", "#468B68", "#6E4979", "#418180", "#BA5D6D", "#7D779A", "#A1517B", "#808080", "#A9727D", "#9F8662", "#5B5E62", "#67697D", "#8A736C"),
    "NPG" = c("#E54B34", "#4CBAD4", "#009F86", "#3B5387", "#F29A7F", "#8491B3", "#91D1C1", "#DC0000", "#7E6047", "#CCCCCC", "#BC8B83", "#33ADAD", "#347988", "#9F7685", "#C1969A", "#8BB0BB", "#CE8662", "#B04929", "#A59487", "#E3907E", "#D46F5B", "#41B4C1", "#278C87", "#726486", "#DA988C", "#88A0B7", "#B9AC91", "#C63517", "#927A66", "#DBAEA4", "#97A4AB", "#21A69A", "#3A6688", "#C98882", "#A593A7", "#8EC0BE", "#D85935", "#985738", "#B9AFA9", "#E67059", "#E5BFB9", "#B2CED4", "#779F99", "#747A87", "#F2DCD5", "#A7ABB3", "#C1D1CD", "#DCA5A5", "#7E7770", "#CCCCCC"),
    "Lancet" = c("#00468B", "#EC0000", "#41B43F", "#0099B3", "#925E9F", "#FDAE91", "#AC002A", "#ACB6B6", "#9E3B4F", "#B2811E", "#40A67D", "#6B7EA9", "#C98599", "#D7675A", "#B86E6B", "#6A7BA1", "#6E4D6D", "#D1793E", "#5EAD73", "#6694AE", "#AE80A1", "#EAA392", "#B46264", "#949CAB", "#C65356", "#8D9D4B", "#4D9F9B", "#8A7CA4", "#E3ABA9", "#C26161", "#B69C9A", "#596D96", "#46688B", "#EC7676", "#7BB47A", "#5AA6B3", "#997F9F", "#FDD6C7", "#AC566B", "#B1B6B6", "#9E6D76", "#B29A68", "#73A692", "#8A93A9", "#C9A7B1", "#D79F99", "#B89392", "#868EA1", "#6E5E6E", "#D1A588"),
    "NEJM" = c("#BB3B28", "#0072B4", "#E08626", "#1F854D", "#7876B1", "#6E99AC", "#DC91FF", "#ED4C97", "#905B6E", "#A07C74", "#928A3C", "#587F7F", "#7487AF", "#A897D5", "#E970C9", "#D6435F", "#A86463", "#7C7E95", "#BA9554", "#52826E", "#858BB0", "#99A2C1", "#E39AE4", "#E26E95", "#747291", "#C2916E", "#6E8856", "#758298", "#8198AE", "#CCAAEA", "#EC82BF", "#C96265", "#BB7B72", "#5A93B4", "#E0B383", "#528569", "#9494B1", "#8DA3AC", "#EEC8FF", "#ED9DC2", "#90767F", "#A08E8A", "#928E67", "#6C7F7F", "#929BAF", "#BFB6D5", "#E9ACD9", "#D68D9B", "#A88686", "#898A95"),
    "JAMA" = c("#374D54", "#DF8E44", "#00A0D4", "#B24645", "#79AE97", "#6A6599", "#7F796B", "#8E6E4F", "#A7988E", "#91778A", "#A07F6C", "#748998", "#776E82", "#5C6360", "#655E52", "#C6946A", "#6F8CAF", "#AB6558", "#779C98", "#71698D", "#6E6D65", "#B67E4A", "#7B9DB1", "#A56167", "#919781", "#6F7798", "#7C7376", "#49585A", "#465154", "#DFB792", "#6ABAD4", "#B27C7B", "#93AEA3", "#827F99", "#7F7C75", "#8E7E6F", "#A7A09B", "#91848E", "#A09086", "#869198", "#7D7882", "#606362", "#65625C", "#C6AD98", "#8F9EAF", "#AB8882", "#8A9C9A", "#7F7B8D", "#6E6E6A", "#B69A80"),
    "Report1" = c("#BF5A17", "#F0017F", "#386CB0", "#FDBF85", "#BEADD3", "#7FC97F", "#FA7F72", "#666666", "#B4B1B1", "#D8434F", "#A95597", "#AA949D", "#E1B6AD", "#A2BCAA", "#C7A978", "#B1746C", "#8C8A8A", "#C28665", "#CC5036", "#CE3F8A", "#7B7FA7", "#EFBB9A", "#B1B5BF", "#A7BA7B", "#D67A6F", "#787878", "#BE9B8A", "#E42F67", "#7D63A3", "#D4A992", "#D0B2C1", "#92C394", "#E29675", "#8C6D69", "#A09D9D", "#C27140", "#BF8C6B", "#F079B7", "#748EB0", "#FDDEC1", "#C9C0D3", "#A4C9A4", "#FABCB6", "#666666", "#B4B3B3", "#D88D93", "#A97FA0", "#AA9FA3", "#E1CCC7", "#AFBCB3"),
    "Report2" = c("#FF6600", "#FFFF66", "#009966", "#FF6666", "#666600", "#CCFFCC", "#669933", "#339966", "#FFB637", "#9ACB68", "#A78A65", "#B26B39", "#9BAF69", "#99CA7E", "#52984E", "#B0893E", "#FFAC57", "#D3E587", "#7A9371", "#D88671", "#83894D", "#BEE4B4", "#6C9857", "#849262", "#FFE47A", "#77B27A", "#D49281", "#8C723C", "#BDD6A8", "#8BB16F", "#5A986A", "#D99353", "#FFB380", "#FFFFB3", "#4D9980", "#FFB3B3", "#666633", "#E6FFE6", "#809966", "#669980", "#FFDB9B", "#B3CB9A", "#A79986", "#B28F76", "#A5AF8C", "#B2CAA4", "#759873", "#B09C77", "#FFD6AB", "#DCE5B6")
)

# 根据主题色名称和需要的颜色数目获取配色方案通用方法
get_color <- function(color_theme, num){
  if ( color_theme %in% names(color.ls) ){
    color_value <- rep(color.ls[[color_theme]], len=num)
  }else{
    color_value <- colorRampPalette(rev(brewer.pal(n = 7, name = color_theme)))(num)
  }
  return(color_value)
}

draw_Circos <- function(
    abd_data = NULL,
    map_data = NULL,
    topN = 10,
    normal = TRUE,
    delUnanno = TRUE,
    show_others = FALSE,
    process = "None",
    sample_color = "Vitality",
    tax_color = "Classic",
    gap = 5,
    link_sort = "none",
    link_opacity = 0.7,
    link_directional = 2,
    direction_type = "diffHeight",
    show_axis = TRUE,
    show_percent_axis = TRUE,
    axis_fontsize = 8,
    show_tax_label = TRUE,
    label_fontcolor = "#000000",
    label_fontsize = 13,
    label_facing = "clockwise",
    output_dir = "./"
  ){
    # 提供根据link值大小对link显示顺序进行排序
    switch(link_sort, 
        "none" = {
            link_sort <- FALSE
            link_decreasing <- FALSE
        },
        "dec" = {
            link_sort <- TRUE
            link_decreasing <- TRUE
        },
        "asc" = {
            link_sort <- TRUE
            link_decreasing <- FALSE
        }
    )

    # 数据处理
    rownames(abd_data) <- abd_data[, 1]
    # 物种组成需要去除最后一列taxonomy信息，功能组成不需要
    if(is.numeric(abd_data[, ncol(abd_data)])){
        abd_data <- abd_data[-1]
    }else{
        abd_data <- abd_data[-c(1, ncol(abd_data))]
    }
    new_sample_name = map_data[which(map_data[, 1] %in% colnames(abd_data)), 2]
    abd_data = abd_data[, which(colnames(abd_data) %in% map_data[, 1]), drop=FALSE]
    colnames(abd_data) = new_sample_name
    raw_data <- abd_data

    # 去除未注释
    if(delUnanno){
        abd_data=abd_data[!grepl("[Uu]nclassified|[Oo]ther|[Uu]nidentified|[Uu]ncultured|[Uu]ncultivated|[Ii]ncertae",gsub(".*__","",rownames(as.matrix(abd_data)))), , drop = FALSE]
    }

    # 归一化
    # if(normal && nrow(abd_data) > 1){
    if(normal){
        normFun <- function(x){
            # nx <- (x - min(x))/(max(x) - min(x))
            nx <- x / sum(x)
        }
        if(nrow(abd_data) > 1){
            abd_data <- apply(abd_data, 2, FUN = normFun)
            abd_data <- apply(abd_data, 2, FUN = function(x) {
                ifelse(is.nan(x), 0, x)
            })
        }else{
            abd_names <- rownames(abd_data)
            
            abd_data <- as.data.frame(t(apply(abd_data, 2, FUN = normFun)))
            abd_data <- as.data.frame(t(apply(abd_data, 2, FUN = function(x) {
                ifelse(is.nan(x), 0, x)
            })))
            rownames(abd_data) = abd_names
        }
    }

    # 数据处理 None不处理，Sepr_Avg组内求均值，Oa_Avg按组求总体均值
    if(process != "None"){
        group=as.character(unique(map_data[,3]))
        data_group=list()
        data_group=abd_data[,map_data[which(map_data[,3]==group[1]), 2], drop = FALSE]
        data_g=data.frame(rowMeans(as.data.frame(data_group)))
        colnames(data_g)=group[1]
        if(length(group) > 1){
            for (i in 2:length(group)){
                data_group=abd_data[,map_data[which(map_data[,3]==group[i]),2]]
                data_tmp=data.frame(rowMeans(as.data.frame(data_group)))
                colnames(data_tmp)=group[i]
                data_g=cbind(data_g,data_tmp)
            }
        }
        if(process == "Sepr_Avg"){
            # 组内求均值
            processed_data = data.frame(data_g)
        }else{
            # 按组求总体均值
            data_g=data.frame(rowSums(data_g)/length(group))
            colnames(data_g)="Overall"
            processed_data = data_g
        }
    }else{
        # 数据不处理,
        processed_data = abd_data
    }
    processed_data1 <- processed_data
    
    # 筛选topN的物种
    rowSums_data <- sort(rowSums(processed_data), decreasing=TRUE)
    rowSums_data = as.data.frame(rowSums_data)
    topN = ifelse(topN <= nrow(rowSums_data), topN, nrow(rowSums_data))
    top_tax <- rownames(rowSums_data)[1:topN]
    # 获取topn的数据
    processed_data = processed_data[which(rownames(processed_data) %in% top_tax), , drop = FALSE]
    # 除去top的归到others中
    others_table <- processed_data1[-which(rownames(processed_data1) %in% top_tax), , drop = FALSE]
    others_otu <- rownames(others_table)
    others <- colSums(others_table)
    if(show_others){
        if(length(others_otu) > 0){
            processed_data <- rbind(processed_data, others)
            rownames(processed_data)[nrow(processed_data)] <- "others"
        }else{
            show_others <- FALSE
        }
        processed_data_abs <- colSums(as.data.frame(rowSums(processed_data)))
    }else{
        # 去除others时，为了保证相对丰度百分比与去除前一致，要调整刻度显示，这里需要算去除后的丰度百分比
        processed_data_abs <- colSums(as.data.frame(rowSums(processed_data)))
        if(length(others_otu) > 0){
            processed_data_sum = colSums(processed_data)
            processed_data_all <- rbind(processed_data_sum, others)
            rownames(processed_data_all)[nrow(processed_data_all)] <- "others"
#            processed_data_all = apply(processed_data_all, 1, function(x){x/colSums(processed_data_all)})
            processed_data_all = t(processed_data_all/colSums(processed_data_all))
        }else{
            processed_data_all <- data.frame()
        }
        if(is.null(rownames(processed_data_all))){
            # 如果数据处理为按组求总体均值，需要将组名命名和画图组名一致，都为Overall
            processed_data_all = as.data.frame(processed_data_all)
            colnames(processed_data_all) = "Overall"
            processed_data_all = as.data.frame(t(processed_data_all))
        }
    }
    groups <- NULL

    tax_colors <- get_color(tax_color, length(unique(rownames(processed_data))))
    sample_colors <- get_color(sample_color, length(unique(colnames(processed_data))))
    colors <- structure(c(tax_colors, sample_colors), names = c(unique(rownames(processed_data)), unique(colnames(processed_data))))
    
    # 绘图
    circos.par(clock.wise = FALSE, start.degree = 90, "points.overflow.warning" = FALSE)
    sector_num <- length(rownames(processed_data))+length(colnames(processed_data))
    angle <- floor(360/sector_num)
    gap <- ifelse(gap >= angle, angle, gap)    # 扇形最大间隙根据扇形个数确定，超过最大间隙只取最大值
    processed_data = as.matrix(processed_data)
    # 数据库文件topN超过10时会画不出来，都转成长数据再画图
    df = data.frame(from = rep(rownames(processed_data), times = ncol(processed_data)),
        to = rep(colnames(processed_data), each = nrow(processed_data)),
        value = as.vector(processed_data),
        stringsAsFactors = FALSE)
    chordDiagram(df, group = groups, grid.col = colors, grid.border = NA, big.gap = gap, transparency = link_opacity, directional = link_directional, 
        annotationTrack = c("grid"), annotationTrackHeight = mm_h(c(10, 10)), diffHeight = mm_h(4), target.prop.height = mm_h(5), preAllocateTracks = 2, direction.type = direction_type, link.sort = link_sort, link.decreasing = link_decreasing)

    # 画相对丰度百分比刻度
    if(show_percent_axis){
        # 画刻度虚线
        circos.track(
            track.index = 3, bg.border = NA,
            panel.fun = function(x, y) {
                xlim = get.cell.meta.data('xlim')
                ylim = get.cell.meta.data('ylim')
                xplot = get.cell.meta.data('xplot')
                by = ifelse(abs(xplot[2] - xplot[1]) > 30, 0.25, 1)
                if(!show_others && length(others_otu) > 0){
                    if(CELL_META$sector.index %in% rownames(processed_data)){
                        temp_data <- rowSums(processed_data[CELL_META$sector.index, , drop=FALSE])
                        temp_data_percent <- as.numeric(temp_data)/as.numeric(processed_data_abs)
                        if(round(temp_data_percent*by*100) > 0){
                            for (p in unique(c(by, seq(by, 1, by = by)))){
                                circos.text(p*(xlim[2] - xlim[1]) + xlim[1], max(ylim)+0.6, paste0(round(temp_data_percent*p*100), '%'), cex = axis_fontsize*0.1, adj = c(0.5, 0), facing = "clockwise", niceFacing = TRUE)
                            }
                        }
                    }else{
                        temp_data <- processed_data_all[CELL_META$sector.index, 1]
                        if(round(temp_data*by*100) > 0){
                            for (p in unique(c(by, seq(by, 1, by = by)))){
                                circos.text(p*(xlim[2] - xlim[1]) + xlim[1], max(ylim)+0.6, paste0(round(temp_data*p*100), '%'), cex = axis_fontsize*0.1, adj = c(0.5, 0), facing = "clockwise", niceFacing = TRUE)
                            }
                        }
                    }
                }else{
                    if(CELL_META$sector.index %in% rownames(processed_data)){
                        temp_data <- rowSums(processed_data[CELL_META$sector.index, , drop=FALSE])
                        temp_data_percent <- as.numeric(temp_data)/as.numeric(processed_data_abs)
                        if(round(temp_data_percent*by*100) > 0){
                            for (p in unique(c(by, seq(by, 1, by = by)))){
                                circos.text(p*(xlim[2] - xlim[1]) + xlim[1], max(ylim)+0.6, paste0(round(temp_data_percent*p*100), '%'), cex = axis_fontsize*0.1, adj = c(0.5, 0), facing = "clockwise", niceFacing = TRUE)
                            }
                        }
                    }else{
                        if(by*100 > 0){
                            for (p in unique(c(by, seq(by, 1, by = by)))){
                                circos.text(p*(xlim[2] - xlim[1]) + xlim[1], max(ylim)+0.6, paste0(p*100, '%'), cex = axis_fontsize*0.1, adj = c(0.5, 0), facing = "clockwise", niceFacing = TRUE)
                            }
                        }
                    }
                }
                circos.lines(xlim, c(max(ylim), max(ylim)), lty = 3, lwd = 2)
            })
    }
    
    # 画样本名物种名标签
    if(show_tax_label){
        circos.track(track.index = 3, panel.fun = function(x, y) {
            ylim <- get.cell.meta.data('ylim')
            xlim <- get.cell.meta.data('xlim')
            text_adj <- ifelse(label_facing == "clockwise", c(0, strwidth(CELL_META$sector.index, cex = label_fontsize*0.1)*0.5), par("adj"))
            circos.text(mean(xlim), max(ylim)+2, CELL_META$sector.index, 
                facing = label_facing, col = label_fontcolor, cex = label_fontsize*0.1, niceFacing = TRUE, adj = text_adj)
        }, bg.border = NA)
    }

    ### 绘制完成后清除circos参数
    circos.clear()
  }

main <- function(conf){
    if (conf != "") {
        source(conf)
    } else {
        mapdir <- indir
    }
  for(abundance in abundance_a){
    input = paste0("taxa_table_species_",abundance,".tsv")
    abd_data = read.table(file = paste0(indir, "/",input), 
        header = TRUE, 
        sep = "\t",
        comment.char = "",
        check.names = FALSE,
        fileEncoding = "UTF-8",
        encoding = 'UTF-8',
        stringsAsFactors = F,
        quote = "")

    map_data = read.table(file = paste0(mapdir,"/",map), 
        header = TRUE, 
        sep = "\t",
        comment.char = "",
        check.names = FALSE,
        fileEncoding = "UTF-8",
        encoding = 'UTF-8',
        stringsAsFactors = F,
        quote = "",
        colClasses = 'character')
    tryCatch(
        {
            pdf(paste0(outdir,"/Circos_",abundance,".pdf"),width= 15, height= 15)      #建立pdf图片文件
            pdf_dev <- dev.cur()           #记录pdf device
            svg(paste0(outdir,"/Circos_",abundance,".svg"),width= 15, height= 15)      #建立svg图片文件
            svg_dev <- dev.cur()           #记录svg device
            dev.control('enable')    #打开图形设备控制
            Circos_plot <- draw_Circos(
                abd_data = abd_data,
                map_data = map_data,
                topN = topN,
                normal = normal,
                delUnanno = delUnanno,
                show_others = show_others,
                process = process,
                sample_color = sample_color,
                tax_color = tax_color,
                gap = gap,
                link_sort = link_sort,
                link_opacity = link_opacity,
                link_directional = link_directional,
                direction_type = direction_type,
                show_axis = show_axis,
                show_percent_axis = show_percent_axis,
                axis_fontsize = axis_fontsize,
                show_tax_label = show_tax_label,
                label_fontcolor = label_fontcolor,
                label_fontsize = label_fontsize,
                label_facing = label_facing,
                output_dir = outdir
            )
            dev.copy(which = pdf_dev)                          # 复制svg的图形给pdf
            dev.set(svg_dev)
            dev.off()                                    # 保存svg
            dev.set(pdf_dev)
            dev.off()                                    # 保存pdf
            rsvg_png(paste0(outdir,"/Circos_",abundance,".svg"), paste0(outdir,"/Circos_",abundance,".png"))   # svg转png
        },
        error = function(e){
            dev.set(svg_dev)
            dev.off()                                    # 保存svg
            dev.set(pdf_dev)
            dev.off()                                    # 保存pdf
            circos.clear()
            file.remove(paste0(outdir,"/Circos_",abundance,".pdf"))
            file.remove(paste0(outdir,"/Circos_",abundance,".svg"))
            stop(e)
        },
        finally = function(e){
            print("Rscript 2.1.3_taxCircos.R End")
        }
    )
  }
}

argv <- commandArgs(TRUE)
if (length(argv) == 1) {
    main(argv[1])
}
