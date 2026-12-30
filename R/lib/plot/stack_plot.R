#' @TODO 堆积图统计与绘制
#' @title 堆积图统计与绘制
#' @param data 数据框
#' @param output 结果输出路径
#' @param groups 统计两组的名称向量
#' @param xlab 堆积图 x轴title
#' @param legend_lab 
#' @param palette 调色板
#' @param w stack plot width
#' @param h stack plot height
#' @examples
#' @author *CY*
#'
chisq_test <- function(data,groups)
{
    library(latex2exp)
    stat <- data %>% tidyr::drop_na() %>% 
        dplyr::select(all_of(groups)) %>%
        table() %>%
        chisq.test() 
        stat$p.value
    if (stat$p.value < 0.001) {
        p.value <- "p.value < 0.001"
    } else {
        p.value <- paste0("p.value = ", formatC(stat$p.value, format = 'f', digits = 3))
    }
    x2=formatC(stat$statistic, format = 'f', digits = 3)
    return(TeX(str_glue('$\\chi^2 = {x2}, {p.value}$')))
}

#FisherTest test
fisher_test <- function(data,groups)
{
    str(p.value)
    p.value <- data %>% tidyr::drop_na() %>% 
        dplyr::select(all_of(groups)) %>%
        table() %>%
        fisher.test(simulate.p.value = T) %>%
        .$p.value %>%
        format.pval(., digits = 2, eps = .001)
    if (str_detect(string = p.value, pattern = "<")) {
        p.value <- paste0("Fisher Pvalue ", p.value)
    } else {
        p.value <- paste0("Fisher Pvalue = ", p.value)
    }
    return(p.value)
}

#v_StackPlot_stat
stack_plot_stat  <- function(data,groups,output=NULL)
{
    temp = data %>% tidyr::drop_na() %>% 
    dplyr::select(all_of(groups)) %>%
    dplyr::group_by(!!sym(groups[1]),!!sym(groups[2])) %>%
    dplyr::summarise(n = n()) %>%
    dplyr::mutate(Percent = n / sum(n) * 100) %>%
    dplyr::mutate(txt = str_c(sprintf("%.2f", Percent)))
    if(!is.null(output)){
        fwrite(temp,file=str_glue("{output}SupplementaryTable_TIDE_stackplot_stat_{groups[1]}_{groups[2]}.txt"),sep='\t')
    }
    return(temp)
}

#stack plot
stack_plot <- function(
    data,
    groups,
    xlab="",
    title="",
    legend_lab="",
    output=NULL,
    w=5,
    h=5,
    palette=c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666"))
{
    #FisherTest test
    data %<>%
        dplyr::select(all_of(groups)) %>% 
        tidyr::drop_na()
    data[,]
    stat <- chisq_test(data,groups)
    #plot stat
    temp <- stack_plot_stat(data,groups)
    frq <- data %>% group_by(!!sym(groups[1])) %>% dplyr::summarise(n = n())
    xlabel <- map2_chr(pull(frq,1),pull(frq,2),function(x,y){
        str_glue("{x}\n(n={y})")
    })
    #stack plot
    p <- ggplot(data = temp, aes(x=get(groups[1]), y=Percent, fill = get(groups[2]))) +
        geom_col(width = 0.9) +
        geom_text(aes(label = txt), position = position_stack(vjust = 0.5), size = 8, color = "black") +
        scale_fill_manual(values = palette) +
        theme_test(13) +
        labs(fill = legend_lab, y = "Percent(%)",x=xlab, subtitle=stat,title=title) +
        scale_x_discrete(labels = xlabel) +
        theme(
            text=element_text(size = 20),
            axis.ticks.x = element_blank(),
            legend.position = "top"
            ,axis.text.x = element_text(size = 20),
            ,axis.text.y = element_text(size = 20),
            plot.subtitle=element_text(size=25,hjust=0.5),
            plot.title=element_text(size=30,hjust=0.5),
            legend.key.size = unit(0.8, 'cm'),
            legend.title=element_blank(),
            legend.text = element_text(size = 18)
            #,axis.title.x.bottom = element_blank()
        )
        if(!is.null(output)){
            ggsave(plot=p,filename=stringr::str_glue("{output}/Figure_stackplot_{groups[1]}_{groups[2]}.pdf"),width = w,height = h)
        }
    return(p)
}
