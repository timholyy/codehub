#' @TODO 基于免疫治疗队列进行相关分析
#' @title 基于免疫治疗队列进行相关分析
#' @param signature_coef 模型的signature以及对应的系数 coef
#' @param outdir 结果输出路径
#' @param exp 包含signature的矩阵，signature在行样本在列
#' @param clin 样本临床信息，包含sample列并且sample列与exp列名是一致的
#' @param best_cut 是否最优分组，默认FALSE
#' @param dataset 数据集名称
#' @param timecol 生存时间对应的列名
#' @param statuscol 生存状态对应的列名
#' @param color_fun 样本高低分组的颜色
#' >color_fun1
#' "#377EB8" "#E41A1C" "#4DAF4A" "#FF7F00" "#984EA3" "#F781BF" "#A65628"
#' @param immunotherapy.responsecol 字符串向量，免疫治疗相应分组列名
#' @param km_xlab 字符串，生存曲线x轴坐标，默认为"days"
#' @examples
#' @author *CY*
#'
immunotherapy <- function(signature_coef = NULL, outdir = getwd(), exp = NULL, clin = NULL, best_cut = FALSE,
                          dataset = NULL, timecol = "time", statuscol = "status", color_fun = color_fun1,
                          immunotherapy.responsecol = c("Immunotherapy.Response", "Immunotherapy.Response.Group"),
                          km_xlab = "days", SinglePlotWidth = 3.5, SinglePlotHigh = 3.8) {
    if (!dir.exists(outdir)) {
        dir.create(outdir)
    }
    signature_coef <- as.data.frame(signature_coef)

    index_tmp <- map_lgl(1:ncol(signature_coef), function(x) {
        a <- signature_coef[, x]
        is.numeric(a)
    })

    colnames(signature_coef)[which(index_tmp)] <- "coef"
    colnames(signature_coef)[which(!index_tmp)] <- "signature"

    ##########
    # 覆盖原来的time status列，确保之后的分析中，time与status都是timecol与statuscol转换而来的
    if (any(colnames(clin) %in% "status")) {
        colnames(clin)[colnames(clin) == "status"] <- "raw_status"
    }
    if (any(colnames(clin) %in% "time")) {
        colnames(clin)[colnames(clin) == "time"] <- "raw_time"
    }
    ##########

    library(tidyverse)
    library(survival)
    library(survminer)
    library(ggpubr)
    # 样本取交集
    common_sample <- intersect(clin$sample, colnames(exp))
    if (length(common_sample) > 10) {
        message(dataset)
        exp <- exp %>%
            as.data.frame() %>%
            dplyr::select(any_of(common_sample))
        clin <- clin %>% filter(sample %in% common_sample)
        # 判断signature是否存在，如果不存在，设置为0
        exists_sign <- intersect(signature_coef$signature, rownames(exp))
        message(sprintf(
            "input signature name is %s,exists signature name is %s",
            crayon::bold(length(signature_coef$signature)),
            crayon::bold(length(exists_sign))
        ))
        if (length(exists_sign) > 0) {
            if (length(setdiff(signature_coef$signature, exists_sign)) > 0) {
                exp <- exp %>% as.data.frame()
                for (i in setdiff(signature_coef$signature, exists_sign)) {
                    exp[i, ] <- 0
                }
            }
            sigdata <- as.matrix(subset(exp %>% t() %>% as.data.frame(), select = signature_coef$signature))
            Score <- sigdata %*% signature_coef$coef
            colnames(Score) <- "Score"
            write.table(Score, file = paste0(outdir, "/SupplementaryTable_", dataset, "_Score.txt"), quote = FALSE, sep = "\t", col.names = TRUE, row.names = T)
        }
        # 不同响应的得分分布
        res <- lapply(immunotherapy.responsecol, function(x) {
            # x <- immunotherapy.responsecol[1]
            if (any(colnames(clin) %in% x)) {
                if (length(unique(clin[, x])) > 1) {
                    # 不考虑样本是否包含生存信息
                    use_clin <- clin %>%
                        mutate(`response.col` = .[, x]) %>%
                        dplyr::filter(!is.na(`response.col`)) %>%
                        merge(., Score %>% as.data.frame() %>% rownames_to_column(., "sample")) %>%
                        arrange(`response.col`)
                    table(use_clin$response.col)
                    p_all_sample_boxplot <- ggboxplot(data = use_clin, x = "response.col", y = "Score", fill = "response.col") +
                        stat_compare_means(na.rm = TRUE) +
                        xlab("Response") + ylab("Score") + theme_bw() +
                        theme(
                            panel.grid = element_blank(), legend.title = element_blank(), legend.position = "top",
                            axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
                            axis.title.x.bottom = element_blank()
                        ) + scale_fill_manual(values = color_fun[-c(1, 2)])

                    export(
                        outdir = outdir, name = str_glue("{dataset}_{x}_all_sample_boxplot"),
                        w = SinglePlotWidth, h = SinglePlotHigh, p = p_all_sample_boxplot, plot_tif = FALSE
                    )
                    # 如果样本包含了生存信息，则考虑使用既有反应信息又有生存信息的样本
                    if (any(colnames(clin) %in% timecol) & any(colnames(clin) %in% statuscol)) {
                        # 过滤生存信息不全的样本
                        colnames(use_clin)[colnames(use_clin) == timecol] <- "time"
                        colnames(use_clin)[colnames(use_clin) == statuscol] <- "status"
                        infor <- use_clin %>%
                            mutate(time = as.numeric(time), status = as.numeric(status)) %>%
                            filter(time > 0 & status != "" & status != "NA")
                        rownames(infor) <- infor$sample
                        dat <- cbind.data.frame(sample = infor$sample, time = infor$time, status = infor$status, Score = infor$Score)
                        # 分组
                        if (best_cut) {
                            sur.cut <- surv_cutpoint(data = dat, time = "time", event = "status", variables = "Score")
                            cut <- summary(sur.cut)$cutpoint
                        } else {
                            cut <- median(dat$Score)
                        }
                        Group <- factor(ifelse(dat$Score > cut, "High", "Low"), levels = c("Low", "High")) %>% as.data.frame()
                        # 样本大于一组并且每组样本数目大于5个
                        if (length(unique(Group[, 1])) > 1 & (sum(summary(Group[, 1]) > 5) == length(unique(Group[, 1])))) {
                            colnames(Group) <- "Group"
                            rownames(Group) <- infor$sample
                            write.table(Group,
                                file = paste0(outdir, "/SupplementaryTable_", dataset, "_sample_in_", x, "_Group.txt"),
                                quote = FALSE, sep = "\t", col.names = TRUE, row.names = T
                            )
                            dat <- cbind.data.frame(time = infor$time, status = infor$status, Score = Group$Group)
                            data_plot <- survfit(Surv(time, status) ~ Score, data = dat)
                            data_survdiff <- survdiff(Surv(time, status) ~ Score, data = dat)
                            pvalue <- 1 - pchisq(data_survdiff$chisq, length(data_survdiff$n) - 1)
                            HR <- (data_survdiff$obs[2] / data_survdiff$exp[2]) / (data_survdiff$obs[1] / data_survdiff$exp[1])
                            lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                            upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                            # 生存曲线中的标签
                            if (pvalue < 0.001) {
                                pval <- paste0("p < 0.001", "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                            } else {
                                pval <- paste0("p = ", round(pvalue, 4), "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                            }
                            res <- ggsurvplot(data_plot,
                                data = dat, conf.int = FALSE, pval = pval, conf.int.style = "step", legend = "top",
                                legend.title = dataset, surv.median.line = "hv",
                                risk.table = "absolute", palette = color_fun, pval.size = 5,
                                risk.table.y.text = FALSE, ncensor.plot = FALSE, xlab = km_xlab
                            )

                            # p <- ggarrange(res$plot + labs(x = "") + theme(plot.margin = unit(c(0.2, .2, -.23, 0.2), "cm")),
                            #     res$table + theme(plot.margin = unit(c(-.23, 0.2, 0.2, 0.2), "cm")), ,
                            #     ncol = 1, align = "v", heights = c(0.75, 0.3)
                            # )
                            p_group_km <- ggarrange(res$plot + theme(axis.title.x.bottom = element_blank()),
                                res$table,
                                ncol = 1, align = "v", heights = c(0.7, 0.3)
                            )

                            export(
                                p = p_group_km, outdir = outdir, name = str_glue("{dataset}_sample_in_{x}_group_km"),
                                w = SinglePlotWidth + 0.7, h = SinglePlotHigh + 0.5, plot_tif = FALSE
                            )
                            # export(p = p, outdir = outdir, name = sprintf("_%s_group_km", dataset), w = 4.5, h = 4.5)
                            #
                            # stat_infor <- data.frame(
                            #     dataset = dataset, exists_sign_num = length(exists_sign), km_pval = pvalue, HR = HR,
                            #     best_cut = best_cut, cut_value = cut
                            # )
                            # return(list(Score = Score, Group = Group, infor = stat_infor))
                            # 有生存信息样本的箱线图
                            table(infor$response.col)
                            p_boxplot <- ggboxplot(data = infor, x = "response.col", y = "Score", fill = "response.col") +
                                stat_compare_means(na.rm = TRUE) +
                                xlab("Response") + ylab("Score") + theme_bw() +
                                theme(
                                    panel.grid = element_blank(), legend.title = element_blank(),
                                    legend.position = "top",
                                    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
                                    axis.title.x.bottom = element_blank()
                                ) + scale_fill_manual(values = color_fun[-c(1, 2)])
                            export(
                                outdir = outdir, name = str_glue("{dataset}_sample_in_{statuscol}_{x}_boxplot"),
                                w = SinglePlotWidth, h = SinglePlotHigh, p = p_boxplot, plot_tif = FALSE
                            )

                            # 样本分布堆积图
                            use_data <- Group %>%
                                rownames_to_column("sample") %>%
                                merge(., infor) %>%
                                select(sample, Group, response.col)
                            # 计算fisher分布检验
                            p.value <- use_data %>%
                                select(Group, response.col) %>%
                                table() %>%
                                fisher.test(simulate.p.value = TRUE) %>%
                                .$p.value %>%
                                format.pval(., digits = 2, eps = .001)
                            if (str_detect(string = p.value, pattern = "<")) {
                                p.value <- paste0("Fisher.p ", p.value)
                            } else {
                                p.value <- paste0("Fisher.p = ", p.value)
                            }
                            # p <- ggplot(data = use_data, aes(x = response.col , fill =  Group)) +
                            #     geom_bar(position = "fill", stat = "count", width = 0.7) +
                            #     annotate("text", label = p.value, color = "black", y = 1.04, x = 1.15, size = 3) +
                            #     labs(y = "Percent", x = x) +
                            #     egg::theme_article(base_size = 13.5) +
                            #     theme(legend.position = "top") + # , legend.title = element_blank()
                            #     theme(plot.background = element_rect(fill = "white", color = "white")) +
                            #     theme(
                            #         axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5),
                            #         axis.text.x.bottom = element_text(color = "black")
                            #     ) +
                            #     scale_fill_manual(values = color_fun) +
                            #     theme(legend.margin = margin(.1, .1, -.3, .2, "cm"))

                            data1 <- Group %>%
                                rownames_to_column("sample") %>%
                                merge(., infor) %>%
                                select(sample, response.col, Group) %>%
                                group_by(Group, response.col) %>%
                                summarise(n = n()) %>%
                                mutate(Percent = n / sum(n) * 100) %>%
                                mutate(txt = str_c(sprintf("%.2f", Percent)))

                            p_sample_percentage <- ggplot(data = data1, aes(Group, Percent, fill = response.col)) +
                                geom_col(width = .7) +
                                geom_text(aes(label = txt), position = position_stack(vjust = 0.5), size = 4, color = "white") +
                                scale_fill_manual(values = color_fun[-c(1:2)]) +
                                annotate("text",
                                    label = p.value,
                                    color = "black", y = 104, x = 1.15, size = 3.7
                                ) +
                                theme_test(13) +
                                theme(legend.position = "top") +
                                # guides(fill = guide_legend(nrow = 2))+
                                labs(fill = "", y = "Percent(%)") +
                                # scale_x_discrete(labels = c("High Score", "Low Score")) +
                                theme(
                                    axis.text.x.bottom = element_text(size = 11),
                                    axis.title.x.bottom = element_blank()
                                )

                            export(
                                outdir = outdir, name = str_glue("{dataset}_{statuscol}_{x}_sample_percentage"),
                                w = SinglePlotWidth, h = SinglePlotHigh, p = p_sample_percentage, plot_tif = FALSE
                            )


                            data2 <- Group %>%
                                rownames_to_column("sample") %>%
                                merge(., infor) %>%
                                select(sample, response.col, Group) %>%
                                group_by(response.col, Group) %>%
                                summarise(n = n()) %>%
                                mutate(Percent = n / sum(n) * 100) %>%
                                mutate(txt = str_c(sprintf("%.2f", Percent)))

                            p_sample_percentage2 <- ggplot(data = data2, aes(response.col, Percent, fill = Group)) +
                                geom_col(width = .7) +
                                geom_text(aes(label = txt), position = position_stack(vjust = 0.5), size = 4, color = "white") +
                                scale_fill_manual(values = color_fun) +
                                annotate("text",
                                    label = p.value,
                                    color = "black", y = 104, x = 1.15, size = 3.7
                                ) +
                                theme_test(13) +
                                theme(legend.position = "top") +
                                # guides(fill = guide_legend(nrow = 2))+
                                labs(fill = "", y = "Percent(%)") +
                                # scale_x_discrete(labels = c("High Score", "Low Score")) +
                                theme(
                                    axis.text.x.bottom = element_text(size = 11),
                                    axis.title.x.bottom = element_blank()
                                )

                            export(
                                outdir = outdir, name = str_glue("{dataset}_{statuscol}_{x}_sample_percentage2"),
                                w = SinglePlotWidth, h = SinglePlotHigh, p = p_sample_percentage2, plot_tif = FALSE
                            )
                        } else {
                            return(NULL)
                        }
                    } else {
                        return(NULL)
                    }
                } else {
                    return(NULL)
                }
            }
            projects_chara <- c("p_group_km", "p_all_sample_boxplot", "p_boxplot", "p_sample_percentage")

            index <- map_lgl(projects_chara, function(y) {
                exists(x = y)
            })
            projects_chara_exits <- projects_chara[which(index)]
            projects_chara_exits_project <- map(projects_chara_exits, function(x) {
                get0(x)
            })

            names(projects_chara_exits_project) <- projects_chara_exits

            return(projects_chara_exits_project)
        })
        # 生存分析
        if (any(colnames(clin) %in% timecol) & any(colnames(clin) %in% statuscol)) {
            # 过滤生存信息不全的样本
            colnames(clin)[colnames(clin) == timecol] <- "time"
            colnames(clin)[colnames(clin) == statuscol] <- "status"
            clin <- clin %>%
                mutate(time = as.numeric(time), status = as.numeric(status)) %>%
                filter(time > 0 & status != "" & status != "NA")
            library(survival)
            library(survminer)
            infor <- Score %>%
                as.data.frame() %>%
                rownames_to_column(., "sample") %>%
                merge(., clin, by = "sample")
            rownames(infor) <- infor$sample
            dat <- cbind.data.frame(sample = infor$sample, time = infor$time, status = infor$status, Score = infor$Score)
            # 分组
            if (best_cut) {
                sur.cut <- surv_cutpoint(data = dat, time = "time", event = "status", variables = "Score")
                cut <- summary(sur.cut)$cutpoint
            } else {
                cut <- median(dat$Score)
            }
            Group <- factor(ifelse(dat$Score > cut, "High", "Low"), levels = c("Low", "High")) %>% as.data.frame()
            # 样本大于一组并且每组样本数目大于5个
            if (length(unique(Group[, 1])) > 1 & (sum(summary(Group[, 1]) > 5) == length(unique(Group[, 1])))) {
                colnames(Group) <- "Group"
                rownames(Group) <- infor$sample
                write.table(Group, file = paste0(outdir, "/SupplementaryTable_", dataset, "all_sample_Group.txt"), quote = FALSE, sep = "\t", col.names = TRUE, row.names = T)
                dat <- cbind.data.frame(time = infor$time, status = infor$status, Score = Group$Group)
                data_plot <- survfit(Surv(time, status) ~ Score, data = dat)
                data_survdiff <- survdiff(Surv(time, status) ~ Score, data = dat)
                pvalue <- 1 - pchisq(data_survdiff$chisq, length(data_survdiff$n) - 1)
                HR <- (data_survdiff$obs[2] / data_survdiff$exp[2]) / (data_survdiff$obs[1] / data_survdiff$exp[1])
                lower95 <- exp(log(HR) - qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                upper95 <- exp(log(HR) + qnorm(0.975) * sqrt(1 / data_survdiff$exp[1] + 1 / data_survdiff$exp[2]))
                # 生存曲线中的标签
                if (pvalue < 0.001) {
                    pval <- paste0("p < 0.001", "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                } else {
                    pval <- paste0("p = ", round(pvalue, 4), "\n", "HR = ", round(HR, 2), "\n", "95%CI (", round(lower95, 2), "-", round(upper95, 2), ")")
                }
                res <- ggsurvplot(data_plot,
                    data = dat, conf.int = FALSE, pval = pval, conf.int.style = "step", legend = "top", legend.title = dataset,
                    risk.table = "absolute", palette = color_fun, pval.size = 5, surv.median.line = "hv",
                    risk.table.y.text = FALSE, ncensor.plot = FALSE, xlab = km_xlab
                )
                p_all_sample_group_km <- ggarrange(res$plot + theme(axis.title.x.bottom = element_blank()),
                    res$table,
                    ncol = 1, align = "v", heights = c(0.7, 0.3)
                )
                export(
                    p = p_all_sample_group_km, outdir = outdir, name = str_glue("{dataset}_all_sample_group_km"),
                    w = SinglePlotWidth + 0.7, h = SinglePlotHigh + 0.5, plot_tif = FALSE
                )
                # export(p = p, outdir = outdir, name = sprintf("_%s_group_km", dataset), w = 4.5, h = 4.5)
                #
                # stat_infor <- data.frame(
                #     dataset = dataset, exists_sign_num = length(exists_sign), km_pval = pvalue, HR = HR,
                #     best_cut = best_cut, cut_value = cut
                # )
                # return(list(Score = Score, Group = Group, infor = stat_infor))
            } else {
                return(NULL)
            }
        }
    } else {
        message(str_glue("{crayon::bold('WARNING:') } 表达谱中与临床信息表中样本交集小于10.分析跳过."))
    }
}
