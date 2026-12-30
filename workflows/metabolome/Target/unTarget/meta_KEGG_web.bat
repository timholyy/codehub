::分组名写在folder.txt中

for /f  "delims=*" %%i in (folders.txt) do (

perl E:\Commoncodes\03.Non-targeted\KEGG\extract_cpd.pl %%i\KEGG\

perl E:\Commoncodes\03.Non-targeted\KEGG\query2map.pl query.cpd query2map.txt mapid.list %%i\KEGG\ hsa

perl E:\Commoncodes\03.Non-targeted\KEGG\map2query_meta.pl mapid.list query2map.txt map2query.txt query.cpd %%i\KEGG\

Rscript E:\Commoncodes\03.Non-targeted\KEGG\kegg_html_meta.R E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\KEGG\

perl E:\Commoncodes\03.Non-targeted\KEGG\creat_kegg_meta.pl E:\03.05-P17849青岛农业大学苹果非靶向代谢组学分析（张玉刚）\%%i\KEGG\ 1
)

pause