# TODO: Add comment
# 
# Author: apple
###############################################################################


#############<ideogram.conf>文件的配置
f.ideogram.conf <- function(ideogram.conf)
{
	write("<ideogram>", ideogram.conf)
	
	write("<spacing>", ideogram.conf, append=TRUE)
	#染色体之间的间隔
	write("default = 0.008r", ideogram.conf, append=TRUE)
	#染色体内部断裂间隔
	#write("break   = 0.05r", ideogram.conf, append=TRUE)
	#write("<<include breaks.conf>>", ideogram.conf, append=TRUE)
	write("</spacing>", ideogram.conf, append=TRUE)
	
	#调用其他文件
	write("<<include ideogram.position.conf>>", ideogram.conf, append=TRUE)
	write("<<include ideogram.label.conf>>", ideogram.conf, append=TRUE)
	write("<<include bands.conf>>", ideogram.conf, append=TRUE)
	
	write("</ideogram>", ideogram.conf, append=TRUE)
	#######<ideogram.conf>文件暂时配置成功:
	
}

f.ideogram.position.conf <- function(ideogram.position.conf,ideogram)
{
	#######<include ideogram.position.conf>文件的配置
	write(sprintf("radius= %s", ideogram$radius),ideogram.position.conf);
	
	write(sprintf("thickness= %s", ideogram$thickness),ideogram.position.conf, append=TRUE);
	
	write("fill= yes",ideogram.position.conf, append=TRUE);
	write("fill_color= black",ideogram.position.conf,append=TRUE);
	write(sprintf("stroke_thickness= %s", ideogram$stroke_thickness),ideogram.position.conf, append=TRUE);
	
	write(sprintf("stroke_color= %s", ideogram$stroke_color),ideogram.position.conf, append=TRUE);
	####<ideogram.position.conf>文件的配置完毕
	
}


f.ideogram.label.conf <- function(ideogram.label.conf,ideogram)
{
	####<ideogram.label.conf>文件的配置
	write(sprintf("show_label= %s", ideogram$show_label),ideogram.label.conf);
	write("label_font       = default",ideogram.label.conf, append=TRUE);
	
	write(sprintf("label_radius= %s", ideogram$label_radius),ideogram.label.conf, append=TRUE);
	write(sprintf("label_size= %s", ideogram$label_size),ideogram.label.conf, append=TRUE);
	
	#write("label_with_tag   = yes",ideogram.label.conf, append=TRUE);
	write("label_parallel   = yes",ideogram.label.conf, append=TRUE);
	
	write('label_format     = eval(sprintf("chr%s",var(label)))',ideogram.label.conf, append=TRUE);
	######<ideogram.label.conf>文件的配置完毕
	
}
				
f.bands.conf <- function(bands.conf,ideogram)
{
	######<bands.conf>文件的配置
	write(sprintf("show_bands = %s", ideogram$show_bands ),bands.conf);
	write(sprintf("fill_bands = %s", ideogram$fill_bands ),bands.conf, append=TRUE);
	
	write("band_stroke_thickness = 2",bands.conf, append=TRUE);
	write("band_stroke_color     = black",bands.conf, append=TRUE);
	write(sprintf("band_transparency= %s",ideogram$band_transparency),bands.conf, append=TRUE);
	######<bands.conf>文件的配置完毕
}


#######<break.conf>文件的配置(此配置不是甚重要)
#write("axis_break_at_edge = yes",break.conf, append=TRUE);
#write("axis_break         = yes",break.conf, append=TRUE);
#write(sprintf("axis_break_style = %s", ideogram$axis_break_style ),break.conf, append=TRUE);
##样式1
#write("<break_style 1>",break.conf, append=TRUE);
#write(sprintf("stroke_color = %s", ideogram$stroke_color ),break.conf, append=TRUE);
#write(sprintf("fill_color = %s", ideogram$fill_color ),break.conf, append=TRUE);
#write(sprintf("thickness = %s", ideogram$thickness ),break.conf, append=TRUE);
#write(sprintf("stroke_thickness = %s", ideogram$stroke_thickness ),break.conf, append=TRUE);
#write("</break_style>>",break.conf, append=TRUE);
##样式2
#write("<break_style 2>",break.conf, append=TRUE);
#write(sprintf("stroke_color = %s", ideogram$stroke_color ),break.conf, append=TRUE);
#write(sprintf("thickness = %s", ideogram$thickness ),break.conf, append=TRUE);
#write(sprintf("stroke_thickness = %s", ideogram$stroke_thickness ),break.conf, append=TRUE);
#write("</break_style>>",break.conf, append=TRUE);
#######<break.conf>文件的配置完毕

f.ticks.conf <- function(ticks.conf,ideogram)
{
	######<ticks.conf>文件的配置
	#print("f.ticks.conf running");
	write(sprintf("show_ticks = %s", ideogram$show_ticks ),ticks.conf);
	write(sprintf("show_tick_labels = %s", ideogram$show_tick_labels ),ticks.conf, append=TRUE);
	
	write("<ticks>",ticks.conf, append=TRUE);
	write("radius= dims(ideogram,radius_outer)",ticks.conf, append=TRUE);
	#两个临近的ticks至少需要多少间隔
	write("tick_separation  = 3p",ticks.conf, append=TRUE);
	#两个临近tick的标签至少需要多少的间隔
	write("label_separation = 8p",ticks.conf, append=TRUE);
	#染色体比例尺
	write("multiplier       = 1e-6",ticks.conf, append=TRUE);
	write("color            = black",ticks.conf, append=TRUE);
	write("thickness        = 4p",ticks.conf, append=TRUE);
	#长短
	write("size             = 15p",ticks.conf, append=TRUE);
	
	####添加多重刻度，达到不同的精细程度
	##每隔5u画
	write("<tick>",ticks.conf, append=TRUE);
	write("spacing        = 10u",ticks.conf, append=TRUE);
	write("show_label     = no",ticks.conf, append=TRUE);
	write("thickness      = 3p",ticks.conf, append=TRUE);
	write("color          = vdgrey",ticks.conf, append=TRUE);
	write("</tick>",ticks.conf, append=TRUE);
		
	##每隔10u画，并显示标签
	write("<tick>",ticks.conf, append=TRUE);
	#控制tick的间隔#######
	write("spacing        = 50u",ticks.conf, append=TRUE);
	write("show_label     = yes",ticks.conf, append=TRUE);
	write("label_size     = 20p",ticks.conf, append=TRUE);
	write("label_offset   = 10p",ticks.conf, append=TRUE);
	write("format         = %d",ticks.conf, append=TRUE);
	write("size           = 24p",ticks.conf, append=TRUE);
	write("</tick>",ticks.conf, append=TRUE);
	write("</ticks>",ticks.conf, append=TRUE);
	######<ticks.conf>文件的配置完毕
	#print("f.ticks.conf ok");
	#print(sprintf("cp -r %s /pub5/xiaoyun/Jobs/temp/xxzhang/circos/tmp/1",t.dir));
	#system(sprintf("cp -r %s /pub5/xiaoyun/Jobs/temp/xxzhang/circos/tmp/1",t.dir));
	
}

