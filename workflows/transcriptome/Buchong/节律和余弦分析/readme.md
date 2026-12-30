# 节律分析和余弦分析
## 节律基因分析（JTK方法）
说明：使用R包MetaCycle 安装:install.packages("MetaCycle")提供的数据表需要转置一下
```bash
## 去除多余的空格
sed -i 's/ //g' raw.txt
## 节律基因是单个组分析；将数据拆分成H组和L组；输入数据的列需要按相同时间不同重复排序；如A1_1 A2_1 A3_1 .. A1_2 A2_2 A3_2..
csvtk cut -t -F -f "ID,A*_1,A*_2,A*_3,A*_4,A*_5,A*_6" raw.txt > H.raw.txt
csvtk cut -t -F -f "ID,B*_1,B*_2,B*_3,A*_4,B*_5,B*_6" raw.txt > L.raw.txt
```
```r
## timepoints 参数和样品的时间对应；下面的在R中运行
library(MetaCycle)
meta2d(infile = "L.raw.txt",
       filestyle = "txt",
       outdir = "./",
       outIntegration = "onlyIntegration",
       timepoints=rep(seq(0,20,4),each=10),
       cycMethod = "JTK")
##输出结果：会在outdir参数指定的目录下 meta2d_L.raw.txt;前几列分别是p值，校正q值，周期，调整相位，振幅；后面是meta2d计算的一些中间值
```
## 余弦分析
参考：[https://www.jianshu.com/p/27cb5a9893c6](https://www.jianshu.com/p/27cb5a9893c6)
```bash

# 分析 每个细胞因子或基因准备一个输入文件
# 总的数据文件见raw_cosinor.txt 单个的在infile目录下
for i in `cat gene.list`;do csvtk  cut -t -f "$i,group,time" raw_cosinor.txt |sed "1s/$i/value/" > infile/$i.txt;Rscript circ_compare.R infile/$i.txt result/$i ;done
# summary
for i in `cat gene.list`;do sed -n 2p result/$i.summary.txt|sed "s/^/$i\t/";done |cat result_head - > all_summary.txt
```
```r
arguments=commandArgs(TRUE)

in_file <- arguments[1]
prefix <- arguments[2]

# 使用R包circacompare
library(circacompare)
library(ggplot2)

# 读取数据
df <- read.table(in_file,sep = "\t",header = T,quote = "")

# 分析 
out <- circacompare(x = df, col_time = "time", col_group = "group",col_outcome = "value",alpha_threshold = 1,period = 24)

# 返回结果是一个list；第一个是图片对象；
out[[1]]+xlim(c(0, 20))
ggsave(paste(prefix,".png",sep=""))
ggsave(paste(prefix,".pdf",sep=""))

# 输出结果 
write.table(t(out[[2]]),paste(prefix,".summary.txt",sep=""),sep="\t",quote = F,row.names = F,col.names = F)

```
