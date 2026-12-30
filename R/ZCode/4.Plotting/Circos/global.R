# TODO: Add comment
# 
# Author: xiaoyun
###############################################################################
#1）修改etc/housekeeping.conf文件中的max_points_per_track 以及max_links增加显示的上限点
#
# TODO: Add comment
# 
# Author: apple
###############################################################################
	# source('/pub5/xiaoyun/Programs/R/BasicOperation/IO/IO.R')
	# source('/pub5/xiaoyun/Programs/Bioc/BioPlot/Genome/circos/chromosome.r')
	# source('/pub5/xiaoyun/Programs/Bioc/BioPlot/Genome/circos/circos.conf.r')



#source('/root/workspace/circos_plot/IO.R')
#source('/root/workspace/circos_plot/chromosome.r')
#source('/root/workspace/circos_plot/circos.conf.r')
##########Step 1############
##Des: 全局参数设置
############################

#单位定义：
#1）U：表示1百万
#2）r：不同场景定义不同 
#a）绘制染色体或者数据轨道时，代表画板的半径
#b）绘制数据轨道内部图形时，代表轨道宽度
#

##选择显示的染色体或者其区段
#与karyotype_file的ID要对应
#hs1;hs2:0-200;hs3  表示hs2染色体选择了0-200M的区间进行显示
# chromosomes <- NULL

# is.ideogram <- TRUE;
# is.ticks <- TRUE;
# is.plot.data <- TRUE

#########修改###设置函数，可以修改全局参数
#染色体全局变量参数设置
creat.ideogram.data <- function(
		radius=0.90, 
		thickness=100, #染色体宽度
		stroke_thickness= 2, #线宽
		stroke_color="black",
		#标签的配置
		show_label="yes",#是否显示标签yes/no
		label_radius="+0.075", #标签半径
		label_size=36,
		#条带参数
		show_bands="yes",# yes/no
		fill_bands="yes",#yes/no
		#tick
		show_ticks="yes",#yes/no
		show_tick_labels="yes"    #yes/no
)
{
return(list(   radius=sprintf("%sr",radius), 
		thickness=sprintf("%sp",thickness),
		stroke_thickness= stroke_thickness, 
		stroke_color=stroke_color,
		show_label=show_label,
		label_radius=sprintf("dims(ideogram,radius)%sr",label_radius),
		label_size=label_size,
		show_bands=show_bands,
		fill_bands=fill_bands,
		show_ticks=show_ticks,
		show_tick_labels=show_tick_labels
))
}
#################################
#可修改

circos<-function(circos_path,perl_path,circos_out_path,t.dir=circos.temp.path){
#print(sprintf("cd %s/;perl %s/bin/circos -conf %s/circos.conf",circos_out_path,circos_path,t.dir));
system(sprintf("cd %s/;%s/bin/perl %s/bin/circos -conf %s/circos.conf",circos_out_path,perl_path,circos_path,t.dir));
}
#/pub5/xiaoyun/BioSoftware/perl-5.22.0
#t1.data <- read.table("/pub5/xiaoyun/Temp/example/text.genes.znf.txt", header=FALSE, sep=" ", stringsAsFactors=FALSE)
#t1 <- creat.circos.plot.data("text", data=t1.data, 0.3,0.4, "red")
#t2.data <- read.table("/pub5/xiaoyun/Temp/example/assembly.tile.txt", header=FALSE, sep=" ", stringsAsFactors=FALSE)
#t2 <- creat.circos.plot.data("tile", data=t2.data, 0.7,0.8, "red")

#file.links <- file.path(t.dir, "file.links.txt")
#t3.data <- read.table("/pub5/xiaoyun/Temp/example/segdup.link.txt", header=FALSE, sep=" ", stringsAsFactors=FALSE)
#t3 <- creat.circos.links(t3.data[1:100,], 0.8, ribbon="yes")


#f.circos.conf(circos.conf, circos.data.list=list(t1, t2),circos.links=t3, is.zooms=FALSE, t.dir)


###test
#t1.data<-read.table("C:/test/data/text.genes.txt", header=FALSE, sep=" ", stringsAsFactors=FALSE)
#t1 <- creat.circos.plot.data("text", data=t1.data, 0.3,0.4, "red")
#f.circos.conf(circos.conf, circos.data.list=list(t1,t1), t.dir)
