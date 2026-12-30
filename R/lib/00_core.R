# ============================================================================
# 00_core.R —— 团队代码库公共基础函数（唯一来源）
# 由原 Victor/file.R + Victor/export.R + Victor/swr.R + Victor/transid.R +
#    Victor/unique_exprs.R + CuiyeCode/color_fun.R 合并而来（2026-12-31）
# 其他文件（含 characteristics_plot_by_group、modelscore_km_roc 等）都依赖这里的
#   mkdir() / check_dir() / export() / plotout / color_fun1~3 / swr() 等。
# ============================================================================

#' @TODO 新建目录
#' @title 新建目录（已存在时不报错）
#' @param path 目录路径
#' @param parents 是否递归创建父目录，默认 TRUE
#' @param exists_ok 目录已存在时是否保持安静，默认 TRUE
#' @return 逻辑值（invisible），TRUE 表示目录存在/创建成功
#' @author *CY*
mkdir <- function(path, parents = TRUE, exists_ok = TRUE) {
    base::dir.create(path = path, showWarnings = !exists_ok, recursive = parents)
    invisible(dir.exists(path))
}

#' @TODO 检查/创建目录（SimbaCode 时代沿用的别名，等价于 mkdir）
#' @param path 目录路径
#' @return 同 mkdir()
check_dir <- function(path) {
    mkdir(path)
}

#' @TODO 生成pdf图
#' @title ### 给定ggplot绘图对象p，生成pdf图
#' @description 注意：只输出 PDF（原 @TODO 写的是 pdf+png，实际只写了 pdf）
#' @param outdir 图片输出路径
#' @param name 图片名称（生成文件名 Fig{name}.pdf）
#' @param w 图片宽度，默认6
#' @param h 图片高度，默认6
#' @param p 图片存储对象
#' @return NULL
#' @examples export(p = p, name = "TCGA", outdir = "out_home")
#' @author *CY*
export <- function(p = NULL, outdir = NULL, name = NULL, w = 6, h = 6) {
    base::dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    grDevices::pdf(file = base::file.path(outdir, base::paste0("Fig", name, ".pdf")), width = w, height = h)
    invisible(print(p))
    dev.off()
}
# 兼容旧名字：plotout(p, od=, num=) 的旧接口已废弃，请统一用 export(p, outdir=, name=)
plotout <- export

#' @TODO 自定义颜色集
#' @title ### 自定义颜色集
#' @return NULL
#' @author : *CY*
color_fun1 <- c("#377EB8", "#E41A1C", "#4DAF4A", "#FF7F00", "#984EA3", "#F781BF", "#A65628", "#FFFF33")
color_fun2 <- c("#E41A1C", "#377EB8", "#FF7F00", "#4DAF4A", "#F781BF", "#984EA3", "#FFFF33", "#A65628")
# color_fun3 <- jjAnno::useMyCol('stallion', n = 20)
color_fun3 <- c("#D51F26", "#272E6A", "#208A42", "#89288F", "#F47D2B", "#FEE500", "#8A9FD1", "#C06CAB", "#E6C2DC", "#90D5E4", "#89C75F", "#F37B7D", "#9983BD", "#D24B27", "#3BBCA8", "#6E4B9E", "#0C727C", "#7E1416", "#D8A767", "#3D3D3D")
# scales::show_col(jjAnno::useMyCol('stallion', n =20))

#' @TODO 字符串加换行符
#' @title 给定字符串，根据长度添加换行符
#' @author *CY*
swr <- function(string, nwrap = 40) {
    paste(strwrap(string, width = nwrap), collapse = "\n")
}
swr <- Vectorize(swr)

#' @TODO 探针ID转换为基因名（重复基因取表达量靠前的那个）
#' @param probe2symbol 探针对照表，含 ProbeID、Feature 两列
#' @param probe_exprs 表达谱，含 ProbeID 列
#' @param method 保留方法（当前实现固定用 median 排序）
#' @author *CY*
transid <- function(probe2symbol, probe_exprs, method = "median") {
    probe2symbol$ProbeID %<>% as.character()
    probe_exprs$ProbeID %<>% as.character()
    ex <- probe_exprs %>%
        dplyr::inner_join(probe2symbol, by = "ProbeID") %>% # 合并探针的信息
        dplyr::select(-ProbeID) %>% # 去掉多余信息
        dplyr::select(Feature, everything()) %>% # 重新排列，
        dplyr::mutate(ref = apply(across(where(is.numeric)), 1, "median")) %>%
        dplyr::arrange(desc(ref)) %>% # 把表达量的平均值按从大到小排序
        dplyr::select(-ref) %>% # 反向选择去除rowMean这一列
        dplyr::distinct(Feature, .keep_all = T)
    return(ex)
}

#' @TODO 表达谱重复基因去重（按行均值保留最大的那个）
#' @param exprs_df 表达谱，第一列 Feature
#' @param method 汇总函数名，默认 "median"
#' @author *CY*
unique_exprs <- function(exprs_df, method = "median") {
    exprs_df %>%
        dplyr::mutate(Ref = apply(across(where(is.numeric)), 1, method)) %>%
        dplyr::arrange(desc(Ref)) %>% # 把表达量的平均值按从大到小排序
        dplyr::select(-Ref) %>% # 反向选择去除rowMean这一列
        dplyr::distinct(Feature, .keep_all = TRUE)
}
