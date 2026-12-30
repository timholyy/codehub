::分组名写在folder.txt中

for /f  "delims=*" %%i in (folders1.txt) do (

Rscript E:\commoncodes\03.Non-targeted\volcano_plot.R E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Volcano-neg\

Rscript E:\commoncodes\03.Non-targeted\volcano_plot.R E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Volcano-pos\
)

pause