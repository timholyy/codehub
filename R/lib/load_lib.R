# ============================================================================
# load_lib.R —— 一键加载团队代码库（R/lib 下的全部函数）
#
# 用法（任意位置）：
#   source("/Users/tim/Downloads/CODEHUB/R/lib/load_lib.R")
#
# 会先加载 00_config.R（路径变量）和 00_core.R（mkdir/export/color_fun/swr 等），
# 再加载各主题子目录（survival/ bulk/ wgcna/ immune/ clinic/ ml/ scrna/ plot/ io/）里
# 的 *函数* 文件。CLI 脚本放在 R/scripts/，不会被自动加载。
# ============================================================================
local({
    lib_dir <- NULL
    for (i in rev(seq_len(sys.nframe()))) {
        of <- sys.frame(i)$ofile
        if (!is.null(of)) {
            lib_dir <- dirname(normalizePath(of))
            break
        }
    }
    if (is.null(lib_dir)) lib_dir <- getwd()

    files <- list.files(lib_dir, pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
    files <- setdiff(files, file.path(lib_dir, "load_lib.R"))
    # 00_config.R / 00_core.R 排在最前
    files <- files[order(!grepl("/00_[^/]*\\.R$", files))]

    for (f in files) sys.source(f, envir = globalenv())
    message(sprintf("[CODEHUB] 已加载 %d 个函数文件，来自 %s", length(files), lib_dir))
    invisible(files)
})
