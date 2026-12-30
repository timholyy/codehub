# specaccum
## 操作命令
```
python 2.2.3_specaccum.py 2.2.3_specaccum_analysis.conf 2.2.3_specaccum_analysis.R output/specaccum_data.json
```
## 输入文件为"taxa_table_species_RC.tsv"，来自1.5.2_TaxonAbdByGenes/input/

### specaccum_data.json文件,包含以下三个部分
```
"line_data": [
"arange_data": [
"boxplot_data": [
```

## R中返回的结果

```
Sites       1.000    2.000    3.000    4.000    5.000    6.000    7.000
Richness 1201.970 2201.950 3115.310 3952.060 4745.570 5506.960 6190.370
sd        322.868  437.706  491.415  515.027  504.955  522.769  565.942
                                                                       
Sites       8.000    9.000   10.000   11.000   12.000   13.00    14.000
Richness 6851.440 7509.280 8111.930 8727.450 9324.890 9889.55 10432.960
sd        605.612  609.748  568.484  585.112  569.999  587.75   567.409
                                                                              
Sites       15.000    16.000    17.000    18.000    19.000    20.000    21.000
Richness 10954.880 11513.080 12014.990 12515.480 13015.330 13458.660 13896.550
sd         586.066   545.829   511.436   545.866   519.202   543.882   513.973
                                                                             
Sites       22.000    23.000    24.00    25.000    26.000    27.000    28.000
Richness 14346.650 14815.410 15241.42 15683.030 16135.020 16548.170 16974.230
sd         492.109   462.632   412.61   373.592   339.532   328.189   292.271
                                            
Sites       29.000    30.000    31.000    32
Richness 17396.860 17809.040 18218.660 18601
sd         245.425   208.276   144.745     0
```

**Sites为横坐标，Richness为纵坐标，sd为阴影的标准差**
```
 1 sites        2 sites        3 sites        4 sites        5 sites       
 Min.   : 470   Min.   : 893   Min.   :1640   Min.   :2632   Min.   :3421  
 1st Qu.: 876   1st Qu.:1899   1st Qu.:2869   1st Qu.:3607   1st Qu.:4206  
 Median :1288   Median :2171   Median :3148   Median :3962   Median :4726  
 Mean   :1192   Mean   :2158   Mean   :3107   Mean   :3901   Mean   :4658  
 3rd Qu.:1441   3rd Qu.:2573   3rd Qu.:3411   3rd Qu.:4226   3rd Qu.:5058  
 Max.   :1712   Max.   :2934   Max.   :4032   Max.   :4876   Max.   :5855  
 6 sites        7 sites        8 sites        9 sites        10 sites      
 Min.   :3931   Min.   :4211   Min.   :4912   Min.   :5996   Min.   :6622  
 1st Qu.:5084   1st Qu.:5776   1st Qu.:6462   1st Qu.:7052   1st Qu.:7706  
 Median :5475   Median :6146   Median :6830   Median :7498   Median :8068  
 Mean   :5408   Mean   :6112   Mean   :6814   Mean   :7454   Mean   :8078  
 3rd Qu.:5759   3rd Qu.:6533   3rd Qu.:7197   3rd Qu.:7866   3rd Qu.:8440  
 Max.   :6652   Max.   :7401   Max.   :8298   Max.   :8716   Max.   :9601  
 11 sites        12 sites        13 sites        14 sites       
 Min.   : 6971   Min.   : 7530   Min.   : 8258   Min.   : 8689  
 1st Qu.: 8205   1st Qu.: 8823   1st Qu.: 9335   1st Qu.: 9954  
 Median : 8610   Median : 9266   Median : 9766   Median :10332  
 Mean   : 8646   Mean   : 9243   Mean   : 9763   Mean   :10322  
 3rd Qu.: 9107   3rd Qu.: 9662   3rd Qu.:10223   3rd Qu.:10728  
 Max.   :10298   Max.   :10739   Max.   :11360   Max.   :11980  
 15 sites        16 sites        17 sites        18 sites       
 Min.   : 9441   Min.   : 9838   Min.   :10443   Min.   :11029  
 1st Qu.:10490   1st Qu.:11005   1st Qu.:11474   1st Qu.:11994  
 Median :10916   Median :11426   Median :11919   Median :12448  
 Mean   :10908   Mean   :11417   Mean   :11916   Mean   :12432  
 3rd Qu.:11340   3rd Qu.:11803   3rd Qu.:12267   3rd Qu.:12921  
 Max.   :12350   Max.   :12969   Max.   :13180   Max.   :13450  
 19 sites        20 sites        21 sites        22 sites       
 Min.   :11443   Min.   :11893   Min.   :12593   Min.   :13311  
 1st Qu.:12580   1st Qu.:13068   1st Qu.:13623   1st Qu.:14062  
 Median :12970   Median :13420   Median :13942   Median :14344  
 Mean   :12903   Mean   :13405   Mean   :13913   Mean   :14370  
 3rd Qu.:13259   3rd Qu.:13762   3rd Qu.:14204   3rd Qu.:14708  
 Max.   :13751   Max.   :14361   Max.   :14889   Max.   :15473  
 23 sites        24 sites        25 sites        26 sites       
 Min.   :13796   Min.   :14452   Min.   :15026   Min.   :15540  
 1st Qu.:14486   1st Qu.:14876   1st Qu.:15388   1st Qu.:15866  
 Median :14848   Median :15254   Median :15701   Median :16144  
 Mean   :14821   Mean   :15262   Mean   :15704   Mean   :16165  
 3rd Qu.:15140   3rd Qu.:15571   3rd Qu.:16019   3rd Qu.:16400  
 Max.   :15773   Max.   :16315   Max.   :16573   Max.   :17086  
 27 sites        28 sites        29 sites        30 sites       
 Min.   :16004   Min.   :16483   Min.   :16937   Min.   :17393  
 1st Qu.:16338   1st Qu.:16778   1st Qu.:17249   1st Qu.:17624  
 Median :16564   Median :17034   Median :17419   Median :17862  
 Mean   :16608   Mean   :17037   Mean   :17426   Mean   :17828  
 3rd Qu.:16843   3rd Qu.:17234   3rd Qu.:17607   3rd Qu.:17973  
 Max.   :17625   Max.   :17743   Max.   :18140   Max.   :18331  
 31 sites        32 sites       
 Min.   :17954   Min.   :18601  
 1st Qu.:18069   1st Qu.:18601  
 Median :18152   Median :18601  
 Mean   :18211   Mean   :18601  
 3rd Qu.:18370   3rd Qu.:18601  
 Max.   :18484   Max.   :18601  
```
```
Min：            最小值
1st Qu：         上四分位
Median：         中位数
Mean：           均值
3rd Qu：         下四分位
Max：            最大值
```
