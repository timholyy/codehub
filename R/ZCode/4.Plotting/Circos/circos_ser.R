#' @TODO Circos
#导入R代码：
	#source('/root/workspace/circos_plot/1/IO.R');
	#source('/root/workspace/circos_plot/1/chromosome.R');
	#source('/root/workspace/circos_plot/1/circos.conf.R');
	#source('/root/workspace/circos_plot/1/global.R');
	#source('/root/workspace/circos_plot/1/circos_ser.R');
#circos软件的路径：（更换平台时要更换次位置）
#circos_path<-"/root/workspace/circos-0.64";
circos_path<-"/pub5/xiaoyun/BioSoftware/circos-0.67";
#已配置好的perl目录：
perl_path  <- "/pub5/xiaoyun/BioSoftware/perl-5.22.0";
#############1 运行函数
circosPlot.ser <-function(
chromosomes=c(1:22,"X","Y"),
karyotype=c("hg19", "mm9"),
radius=0.90,
thickness=100,
stroke_thickness= 2,
stroke_color="black",
show_label="yes",
label_radius="+0.075",
label_size=36,
show_bands="yes",
fill_bands="yes",
band_transparency=2,
show_ticks="yes",
show_tick_labels="yes",

circos.data.list=NULL,
circos.links=NULL,
circos.zooms=NULL,
circos_out_path,
confQuater=TRUE){

circos.temp.path <- tempdir.xiao(TRUE)

ideogram.conf <- file.path(circos.temp.path, "ideogram.conf")
ideogram.position.conf <- file.path(circos.temp.path, "ideogram.position.conf")
ideogram.label.conf <- file.path(circos.temp.path, "ideogram.label.conf")
bands.conf <- file.path(circos.temp.path, "bands.conf")
ticks.conf <- file.path(circos.temp.path, "ticks.conf")

circos.conf <- file.path(circos.temp.path, "circos.conf")
#去除函数creat.ideogram.data；
#ideogram<-creat.ideogram.data();
ideogram<-list(radius=sprintf("%sr",radius),
		thickness=sprintf("%sp",thickness),
		stroke_thickness= stroke_thickness,
		stroke_color=stroke_color,
		show_label=show_label,
		label_radius=sprintf("dims(ideogram,radius)%sr",label_radius),
		label_size=label_size,
		show_bands=show_bands,
		fill_bands=fill_bands,
		band_transparency=band_transparency,
		show_ticks=show_ticks,
		show_tick_labels=show_tick_labels
)

f.ideogram.conf(ideogram.conf);
f.ideogram.position.conf(ideogram.position.conf,ideogram=ideogram)
f.ideogram.label.conf(ideogram.label.conf,ideogram=ideogram)
f.bands.conf(bands.conf,ideogram=ideogram)
f.ticks.conf(ticks.conf,ideogram=ideogram)
#确保输入的染色体名字都是大写
chromosomes <- toupper(chromosomes);
#print(chromosomes);
#f.circos.conf(circos.conf,t.dir=circos.temp.path,chromosomes=c(sprintf("hs%s",c(1:22)),"hsX","hsY",sprintf("mm%s",c(1:2))),circos.data.list=circos.data.list,circos.links=circos.links, circos.zooms=circos.zooms)
#f.circos.conf(circos.conf,t.dir=circos.temp.path,chromosomes=c("hsX","hsY",sprintf("hs%s",c(1:22))),circos.data.list=circos.data.list,circos.links=circos.links, circos.zooms=circos.zooms)
# substr(karyotype, 0, 2)
karyotypeTmp <- karyotype
# if(length(grep("^karyotype", karyotype))>0)
karyotypeTmp <- gsub("^hg", "hs", karyotypeTmp)
chromosomesTmp <- paste0(substr(karyotypeTmp[1], 0, 2), chromosomes)
f.circos.conf(circos.conf, t.dir=circos.temp.path, chromosomes=chromosomesTmp, circos.data.list=circos.data.list, circos.links=circos.links, circos.zooms=circos.zooms, quater=confQuater, karyotype=karyotype)

#circos(circos_path,circos_out_path)
circos(circos_path=circos_path,perl_path=perl_path,circos_out_path=circos_out_path,t.dir=circos.temp.path)
#unlink("", recursive=TRUE)

}

#############2 7种轨道数据及参数设置函数
creat.circos.plot.data.ser <- function(type,
data,
internal.radius,
external.radius,
color="black",
orientation="out",
stroke_thickness = 0.5,
stroke_color = "black",
scale_log_base = 3,
label_font = "normal",
label_size = 12,
text.padding = 2,
text.rpadding = 2,
stroke_type = "outline",
hist.max_gap = 1,
glyph = "circle",
glyph_size = 10,
layers = 8,
tile.thickness = 15,
title.padding = 10,
line.thickness = 2,
line.max_gap = 1,
line.fill_color = "black"){
	return(list(type=type,
		data=data,
		internal.radius=internal.radius,
		external.radius=external.radius,
		color=color,
		orientation=orientation,
		stroke_thickness = stroke_thickness,
		stroke_color = stroke_color,
		scale_log_base = scale_log_base,
		label_font=label_font,
		label_size=label_size,
		text.padding = text.padding,
		text.rpadding = text.rpadding,
		stroke_type = stroke_type,
		hist.max_gap = hist.max_gap,
		glyph = glyph,
		glyph_size = glyph_size,
		layers = layers,
		tile.thickness = tile.thickness,
		title.padding = title.padding,
		line.thickness = line.thickness,
		line.max_gap = line.max_gap,
		line.fill_color = line.fill_color
	))
}




#############3 连线数据及参数设置函数
creat.circos.links.ser <- function(
		data,
		radius,
		ribbon="no",
		flat="no",	#是否平滑显示条带，默认是no，若是yes，那么条带的两根线有交叉
		bezier_radius=0,#贝塞尔曲线第三点的半径
		color = "black" ,    #连线的颜色
		thickness = 2	#连线的宽度
)
{
	return(list(data=data,
			radius=radius,
			ribbon=ribbon,
			flat=flat,
			bezier_radius=bezier_radius,
			color = color,
			thickness = thickness
	))
}

#############4 比例数据及参数设置函数
create.circos.zooms.ser <- function(
		chr,
		start,
		end,
		scale = 0,
		smooth_distance = 0 ,
		smooth_steps = 0
)
{
	return(list(
			chr = chr,
			start = start,
			end = end,
			scale = scale,
			smooth_distance = smooth_distance,
			smooth_steps =  smooth_steps
	))
}
