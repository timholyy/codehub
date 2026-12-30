# ============================================================================
# 00_config.R —— 全局路径配置
#
# 原 CuiyeCode / Victor / Jot 各函数里散落依赖的路径全局变量（Code_Center、DATAHUB、
# Data_Center）和写死的 /Pub/... 绝对路径，统一在这里定义。
# 默认值基于本机 CODEHUB 根目录，可用环境变量覆盖：
#   CODEHUB_HOME          CODEHUB 根目录
#   CODEHUB_CODE_CENTER   代码中心根目录（R/）
#   CODEHUB_DATAHUB       数据根目录（下辖 Drug/、Gene_Sets/ 等）
#   CODEHUB_DATA_CENTER   数据中心目录（下辖 idata.xlsx、GEO/、TCGA/ 等）
# ============================================================================

CODEHUB_HOME <- Sys.getenv("CODEHUB_HOME", unset = "/Users/tim/Downloads/CODEHUB")

# 代码中心（R/ 目录）：与原代码里 Code_Center 的含义一致
CODE_CENTER <- Sys.getenv("CODEHUB_CODE_CENTER", unset = file.path(CODEHUB_HOME, "R"))
# 库内数据目录（previous_name.RData 等）
CODE_DATA <- file.path(CODE_CENTER, "data")
# 数据根目录（原 DATAHUB：{DATAHUB}/Drug/、{DATAHUB}/Gene_Sets/）
DATAHUB <- Sys.getenv("CODEHUB_DATAHUB", unset = file.path(CODEHUB_HOME, "data"))
# 数据中心（原 Data_Center：{Data_Center}/idata.xlsx、{Data_Center}/GEO/、{Data_Center}/TCGA/）
Data_Center <- Sys.getenv("CODEHUB_DATA_CENTER", unset = file.path(DATAHUB, "Data_Center"))
