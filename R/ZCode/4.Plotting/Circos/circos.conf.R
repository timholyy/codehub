####文本轨道
#格式：染色体 起始 终止 文字

####热图轨道
#格式：染色体 起始 终止 数值

#直方图轨道，用于显示多个类的数值
#格式：染色体 起始 终止 数值 数值 数值 ...

#散点图轨道
#格式：染色体 起始 终止 数值

#线图轨道
#格式：染色体 起始 终止 数值

#叠瓦图 (颜色可以不设置，也可以在配置文件中统一配置)
#格式:染色体 起始 终止 颜色

#突出显示线
#格式:染色体 起始 终止 (颜色，半径)
#      hs6 70433168 71269494

#连接器
#格式:染色体 内经位置 外径位置
#     hs22 14512756 14503370

#links
#格式：染色体 起始 终止 染色体 起始 终止

#所有的轨道每一行都可以添加额外属性，例如
#hs1 12813447 15004649 fill_color=chr8,z=63,r0=0.258064r,r1=0.308064r

################设置数据轨道
creat.circos.plot.data <- function(
	type,#数据轨道类型，支持text，heatmap，histogram，line，scatter，tile ，highlight，#########################connector
	data,
	internal.radius,
	external.radius,
	###heatmap，text,line,tile,使用color，表示具体颜色；
	##histogram，scatter，highlight，使用fill_color,填充颜色，若是使用no，则不填充，
	#都是使用color
	color="black",
	orientation="out",#默认是向外(out)，还可选择向里(in)，中间(center)
	#统一配置边框，除去line，text的线设置，
	stroke_thickness = 0.5,
	stroke_color     = "black",

	#1.heatmap
	#对数值取对数
	scale_log_base = 3,

	#2.text
	#字体格式：light, normal, default, bold（粗体）, italic（斜体）, bolditalic（粗斜体）
	label_font = "normal",
	label_size = 12,
	text.padding        = 2,
	text.rpadding       = 2,
	#3、histogram
	#边框的类型
	stroke_type = "outline",	#可选类型： outline | bin | both
	hist.max_gap = 1,
	#4、scatter
	#散点的形状形状，大小
	glyph = "circle",#选项：circle：形状为圆圈	triangle：三角形	rectangle：矩形
	glyph_size = 10,

	#5、tile
	#跌瓦图的层次数，宽度，
	layers      = 8,	#层次，就是层数
	tile.thickness   = 15,	#片瓦的宽度，
	title.padding     = 10,	#默认即可，圆里外的间隔，rpadding弧形间隔，
	margin = 0.02,	#未明机制，默认值为0.02u即可

	#6、line
	#线的宽度，最大空白间隔，线下填充颜色，
	line.thickness = 2,
	line.max_gap = 1,	#最大空白间隔
	line.fill_color = "black"

)
{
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
		margin = margin,
		line.thickness = line.thickness,
		line.max_gap = line.max_gap,
		line.fill_color = line.fill_color
	))
}

################################
###############################

creat.circos.links <- function(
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

create.circos.zooms <- function(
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



##############<circos.conf>的文件设置

f.circos.conf <- function(circos.conf, t.dir=circos.temp.path, chromosomes=NULL, circos.data.list=NULL, circos.links=NULL, circos.zooms=NULL,is.ticks=FALSE, quater=TRUE, karyotype=c("hg19", "mm9"))
{
	#基础配置代码
	write("<<include colors_fonts_patterns.conf>>", circos.conf)
	write("<<include etc/housekeeping.conf>>", circos.conf, append=TRUE)

	#图形设备配置，使用默认即可
	write("<image>", circos.conf, append=TRUE)
	write("<<include etc/image.conf>>", circos.conf, append=TRUE)
	#write("dir*= home/xin/workspace", circos.conf, append=TRUE)
	#
	write("</image>", circos.conf, append=TRUE)

	#是否提供染色体显示的配置
	#if(!is.ideogram){
	write("<<include ideogram.conf>>", circos.conf, append=TRUE)
	#}

	#是否提供刻度显示的配置
	#if(is.ticks){
	write("<<include ticks.conf>>", circos.conf, append=TRUE)
	#}

	#基因组染色体定位文件，包括染色体坐标信息与染色体条带信息，可以自行根据格式修改
	#######################+++++++++++++++++start+++++++++++++++++++++###########################
	#染色体长度文件格式如下：
	#chr - ID LABEL START END COLOR
	#chr - hs1 1 0 249250621 chr1
	#chr - hs2 2 0 243199373 chr2
	#染色体条带也在其中
	#band DOMAIN ID LABEL START END COLOR
	#band hs1 p36.6.33 p36.33 0 2300000 gneg
	#band hs1 p36.6.32 p36.32 2300000 5400000 gpos25
	#write("karyotype = data/karyotype/karyotype.human.hg19.txt", circos.conf, append=TRUE)
	if(quater){
		if(karyotype[1]=="hg19"){
			print("using 1/4 quater panel, by adding chr0")
			write("karyotype = data/karyotype/karyotype.human.hg19.txt.quater", circos.conf, append=TRUE)
		}
		if(karyotype[1]=="mm9"){
			print("using 1/4 quater panel, by adding chr0")
			write("karyotype = data/karyotype/karyotype.mouse.mm9.txt.quater", circos.conf, append=TRUE)
		}
	}else{
		if(karyotype[1]=="hg19"){
			print("using full circle panel")
			write("karyotype = data/karyotype/karyotype.human.hg19.txt", circos.conf, append=TRUE)
		}
		if(karyotype[1]=="mm9"){
			print("using 1/4 quater panel, by adding chr0")
			write("karyotype = data/karyotype/karyotype.mouse.mm9.txt", circos.conf, append=TRUE)
		}
	}
	#write("karyotype = data/karyotype/karyotype.mouse.mm10.txt", circos.conf, append=TRUE)
	#######################+++++++++++++++++end++++++++++++++++++++++++##########################




	##染色体的显示单位，默认1M
	write("chromosomes_units = 1000000", circos.conf, append=TRUE)

	#染色体的选择
	if(is.null(chromosomes)){
	#若染色体没有被设置，则把所有染色体都显示，
	  write("chromosomes_display_default = yes", circos.conf, append=TRUE);
	}else{
	#若染色体被自定义，则按自定义显示
	  write("chromosomes_display_default = no", circos.conf, append=TRUE);
	  write(sprintf("chromosomes = %s",  paste(chromosomes, collapse=";",sep="")), circos.conf, append=TRUE);
	}

	temp.files <- NULL;

	#########画不同的轨道
	#plot轨道
	if(!is.null(circos.data.list)){
		write("<plots>", circos.conf, append=TRUE)
		#返回的写入的文件的路径
		temp.files <- sapply(circos.data.list, function(circos.data){
					#随机定义生成data文件的路径及名字
					filePath <- file.path(t.dir,  paste("plot.data.", paste(sample(0:9,8,  replace=TRUE), collapse=""), ".txt", sep=""))
					#把配置参数写入配置文件<circos.conf>
					plot.data.track(circos.data, circos.conf, data.file=filePath);
					return(filePath)
				})

		write("</plots>", circos.conf, append=TRUE)
	}
	##############


	###连线轨道:
	if(!is.null(circos.links)){
		filePath <- file.path(t.dir, "links.txt");
		temp.files <- c(temp.files, filePath)
		plot.links(circos.links, circos.conf, filePath)
	}

	###变焦zooms
	if(!is.null(circos.zooms)){
		write("<zooms>", circos.conf, append=TRUE)
		sapply(circos.zooms, function(circos.data){
		plot.zooms(circos.data, circos.conf);
				})
		write("</zooms>", circos.conf, append=TRUE)
	}


	#########################circos.conf配置文件暂时配置完毕:
}

plot.data.track <- function(t.data.track, circos.conf, data.file)
{

	if(t.data.track$type == "heatmap"){
		write("<plot>", circos.conf, append=TRUE)

		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ",na="",quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = heatmap", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);
		write(sprintf("color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE)
		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE)
		write(sprintf("scale_log_base = %s", t.data.track$scale_log_base), circos.conf, append=TRUE)
		write(sprintf("stroke_thickness = %s", t.data.track$stroke_thickness), circos.conf, append=TRUE);
		write(sprintf("stroke_color = %s", t.data.track$stroke_color), circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}


	if(t.data.track$type == "text"){
		write("<plot>", circos.conf, append=TRUE)

		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ",na="", quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = text", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);

		write(sprintf("color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE)
		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE);

		write(sprintf("label_font = %s", t.data.track$label_font), circos.conf, append=TRUE);
		write(sprintf("label_size = %sp", t.data.track$label_size), circos.conf, append=TRUE);
		write(sprintf("padding = %sp", t.data.track$text.padding), circos.conf, append=TRUE);
		write(sprintf("rpadding = %sp", t.data.track$text.rpadding), circos.conf, append=TRUE);

		write("show_links = no", circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}



	if(t.data.track$type == "histogram"){
		write("<plot>", circos.conf, append=TRUE)
		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ", quote=FALSE, na="",row.names=FALSE, col.names=FALSE)

		write("type = histogram", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);

		write(sprintf("fill_color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE)
		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE)
		write(sprintf("stroke_type = %s", t.data.track$stroke_type), circos.conf, append=TRUE);
		write(sprintf("stroke_thickness = %s", t.data.track$stroke_thickness), circos.conf, append=TRUE);
		write(sprintf("stroke_color = %s", t.data.track$stroke_color), circos.conf, append=TRUE);
		write(sprintf("max_gap = %su", t.data.track$hist.max_gap), circos.conf, append=TRUE)

		write("</plot>", circos.conf, append=TRUE)
	}

	#散点图
	if(t.data.track$type == "scatter"){
		write("<plot>", circos.conf, append=TRUE)
		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ",na="", quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = scatter", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);

		write(sprintf("fill_color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE)

		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE);
		write(sprintf("glyph = %s", t.data.track$glyph), circos.conf, append=TRUE);
		write(sprintf("glyph_size = %s", t.data.track$glyph_size), circos.conf, append=TRUE);
		write(sprintf("stroke_thickness = %s", t.data.track$stroke_thickness), circos.conf, append=TRUE);
		write(sprintf("stroke_color = %s", t.data.track$stroke_color), circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}


	###叠瓦图的显示(6/4)
	if(t.data.track$type == "tile"){
		write("<plot>", circos.conf, append=TRUE)

		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ", na="",quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = tile", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);
		write(sprintf("color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE);
		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE);

		write(sprintf("margin = %su", t.data.track$margin), circos.conf, append=TRUE);
		write(sprintf("layers  = %s", t.data.track$layers), circos.conf, append=TRUE);
		write(sprintf("thickness = %s", t.data.track$tile.thickness), circos.conf, append=TRUE);
		write(sprintf("padding = %sp", t.data.track$title.padding), circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}

	#######线型图
	if(t.data.track$type == "line"){
		write("<plot>", circos.conf, append=TRUE)

		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ",na="", quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = line", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);
		write(sprintf("color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE);
		write(sprintf("thickness = %s", t.data.track$line.thickness), circos.conf, append=TRUE);
		write(sprintf("max_gap = %su", t.data.track$line.max_gap), circos.conf, append=TRUE);
		write(sprintf("fill_color = %s", t.data.track$line.fill_color), circos.conf, append=TRUE);
		write(sprintf("orientation = %s", t.data.track$orientation), circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}

	#####突出显示图
	if(t.data.track$type == "highlight"){
		write("<plot>", circos.conf, append=TRUE)

		#输出数据文件
		write.table(t.data.track$data, file=data.file, sep=" ",na="", quote=FALSE, row.names=FALSE, col.names=FALSE)

		write("type = highlight", circos.conf, append=TRUE);
		write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);
		write(sprintf("stroke_thickness = %s", t.data.track$stroke_thickness), circos.conf, append=TRUE);
		write(sprintf("stroke_color = %s", t.data.track$stroke_color), circos.conf, append=TRUE);

		write("</plot>", circos.conf, append=TRUE)
	}


	# ####8连接器
	# if(t.data.track$type == "connector"){
		# write("<plot>", circos.conf, append=TRUE)

		# #输出数据文件
		# write.table(t.data.track$data, file=data.file, sep=" ",na="",quote=FALSE, row.names=FALSE, col.names=FALSE)

		# write("type = connector", circos.conf, append=TRUE);
		# write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

		# #此时的半径一般靠近染色体:r0   = 0.8925r，r1   = 0.999r
		# write(sprintf("r0 = %sr", t.data.track$internal.radius), circos.conf, append=TRUE);
		# write(sprintf("r1 = %sr", t.data.track$external.radius), circos.conf, append=TRUE);

		# #轨道折线比例5个数:和为1，connector_dims=0.05,0.15,0.6,0.1,0.1
		# write(sprintf("connector_dims = %s", paste(t.data.track$connector_dims, collapse=",")), circos.conf, append=TRUE)
		# write(sprintf("color = %s", paste(t.data.track$color, collapse=",")), circos.conf, append=TRUE)
		# write("</plot>", circos.conf, append=TRUE)


	return(NULL)
}

plot.links <- function(links.data.track, circos.conf, data.file)
{
	write.table(links.data.track$data, file=data.file, sep=" ", quote=FALSE,na="", row.names=FALSE, col.names=FALSE)
	write("<links>", circos.conf, append=TRUE)
	write("<link>", circos.conf, append=TRUE)
	#输出数据文件
	write(sprintf("file = %s", data.file), circos.conf, append=TRUE);

	write(sprintf("radius        = %sr",links.data.track$radius), circos.conf, append=TRUE)
	write(sprintf("ribbon = %s",links.data.track$ribbon), circos.conf, append=TRUE)
	write(sprintf("flat = %s",links.data.track$flat), circos.conf, append=TRUE)
	write(sprintf("bezier_radius = %s",links.data.track$bezier_radius), circos.conf, append=TRUE)
	write(sprintf("color = %s", links.data.track$color), circos.conf, append=TRUE);
	write(sprintf("thickness = %s", links.data.track$thickness), circos.conf, append=TRUE);
	write("</link>", circos.conf, append=TRUE)
	write("</links>", circos.conf, append=TRUE)
	return(NULL)
}


plot.zooms <- function(zooms.data, circos.conf)
{
	write("<zoom>", circos.conf, append=TRUE)
	write(sprintf("chr = %s", zooms.data$chr), circos.conf, append=TRUE);
	write(sprintf("start = %su", zooms.data$start), circos.conf, append=TRUE);
	write(sprintf("end = %su", zooms.data$end), circos.conf, append=TRUE);
	write(sprintf("scale = %s", zooms.data$scale), circos.conf, append=TRUE);
	write(sprintf("smooth_distance= %sr", zooms.data$smooth_distance), circos.conf, append=TRUE);
	write(sprintf("smooth_steps= %s", zooms.data$smooth_steps), circos.conf, append=TRUE);
	write("</zoom>", circos.conf, append=TRUE)
}
