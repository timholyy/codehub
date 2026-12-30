# RCodes
## Useful functions for bioinformatics and data science


Get a brief description for all functions by running myLib() in "0.LibData/myLib.R".
Install all required R packages by running check_package_support() in "0.LibData/check_package_support.R"
The functions whose description start with "#' TODO" were consolidated.

The names of consolidated functions are consistent with the file names.

Detial annotation and help could be found in the matched file (.R).

---

2026-12-31 整理说明：
- 在 `ZGXCode/` 下运行 `myLib()` / `check_package_support()` 即可，默认根目录已改为当前工作目录（不再写死 `/home/zgx/RCodes/CodeLib`）；`out_html=NULL` 时 `myLib()` 只返回 data.frame。
- `model_evaluation.R` 已移到 `2.Bioinformatics/Analysis_Survival/`（去掉了外部 `source(/Pub/Users/fuxj/.../vis_roc_time.R)`，改用 `timeROC`）；`use_AUCell.R` 已移到 `2.Bioinformatics/Analysis_SCT/cell_anno/`。
- 删除了 `3.DataScience/StatisticTest/MutClassChisq .R` 文件名的空格；`transcript2gene.quant_kallisto()`（原 `transcript2gene.quant`）已改名避免与 salmon 版冲突。
- 全库函数速查见上级目录 `R/INDEX.md`。
