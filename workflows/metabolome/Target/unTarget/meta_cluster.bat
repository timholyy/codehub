::分组名写在folder.txt中 调用R的需要绝对路径 不需要R的可以直接用相对路径

for /f  "delims=*" %%i in (folders.txt) do (

Rscript "E:\commoncodes\03.Non-targeted\Normlization.R" E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Cluster-neg\

Rscript E:\commoncodes\03.Non-targeted\cluster-meta.R E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Cluster-neg\

Rscript "E:\commoncodes\03.Non-targeted\Normlization.R" E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Cluster-pos\

Rscript E:\commoncodes\03.Non-targeted\cluster-meta.R E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\Cluster-pos\
)

pause