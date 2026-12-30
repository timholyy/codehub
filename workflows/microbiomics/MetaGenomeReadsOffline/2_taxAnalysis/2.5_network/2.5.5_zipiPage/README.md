# network zipi

## 程序输入
```
python 2.5.5_zipiPage.py 2.5.5_zipiPage.conf 2.5.5_zipiPage.R
```
## 输入文件
```
输入文件来源于2.5.1_createNet/output/data.bin
```

## 参数
```
indir <- "input"
outdir <- "output"
input <- "data.txt"
top <- 5
level <- "phylum"
```
| 字段      | 字段      | 默认值          | 取值范围                                                |
| --------- | --------- | --------------- | ------------------------------------------------------- |
| 输入文件  | input     | data.txt        | 2.5.1输出文件                                         |
| 输入文件  | top       | 5               | [1, 10] & integer                                       |
| 输入文件  | level     | "phylum"        | "phylum", "class", "order", "family", "genus", "species"|

## 输出
Pi&emsp;................&emsp;横坐标  
Zi&emsp;................&emsp;纵坐标  
color&emsp;...........&emsp;点颜色分组  
p.size&emsp;..........&emsp;点相对大小  
其余列可以作为交互图点的信息  
```
id	Zi	Pi	module	color	p.size	size	role	lineage
05e10c0f203ce8a089f022ef62e9a1a3	1.83387	0.164617	module_2	Others	11.7443	1974	Peripherals	d__Bacteria; p__Bacteroidetes; c__Bacteroidia; o__Bacteroidales; f__Bacteroidetes_vadinHA17; g__Bacteroidetes_vadinHA17; s__unclassified_Bacteroidetes_vadinHA17
9a0d05c4608a2909bc33cc75cfd0618e	-0.182998	0.5	module_18	Betaproteobacteriales	11.4173	1835	Peripherals	d__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Betaproteobacteriales; f__Burkholderiaceae; g__unclassified_Burkholderiaceae; s__unclassified_Burkholderiaceae
54a72fb55ebc3802d87d38041fe46ccf	2.10565	0.722718	module_18	Others	11.0712	1341	Connectors	d__Bacteria; p__Actinobacteria; c__Thermoleophilia; o__Gaiellales; f__uncultured; g__uncultured; s__uncultured_Conexibacteraceae
70b62b15c8b779945e85c16e654ca7bd	-0.509947	0.375	module_18	Betaproteobacteriales	11.0909	1417	Peripherals	d__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Betaproteobacteriales; f__Nitrosomonadaceae; g__GOUTA6; s__uncultured_bacterium
...
```
