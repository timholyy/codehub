#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os, sys
script_dir = os.path.dirname(os.path.abspath(__file__))
##定于函数，用于将表格/图片读入 html
#用于将表格写入 html
def table_write(table, out, id, head = True, rowname = True, indent = 3):
	div = f'''{indent*'    '}<div align="center" style="padding-bottom:15px">\n{(indent+1)*'    '}<table id="{id}">\n'''
	
	with open(table, 'r') as table:
		if head:
			line = table.readline().strip().split('\t')
			div += f'''{(indent+2)*'    '}<thead>\n{(indent+3)*'    '}<tr>'''
			for i in line:
				div += f'''<th>{i}</th>'''
			div += f'''</tr>\n{(indent+2)*'    '}</thead>\n'''
		div += f'''{(indent+2)*'    '}<tbody>\n'''
		
		if rowname:
			title = ''
			n = 0
			for line in table:
				line = line.strip().split('\t')
				if line[0] != title:
					if n != 0:
						tbody = f'''{(indent+3)*'    '}<tr><td align="center" rowspan="{n}" align="center" valign="middle" style="border-bottom:solid 1px">{tbody}'''
						div += tbody
					n = 1
					title = line[0]
					tbody = f'''{title}</td>'''
					del(line[0])
					for i in line:
						tbody += f'''<td align="center" style="border-top:solid 1px">{i}</td>'''
					tbody += '''</tr>\n'''	
				else:
					tbody += f'''{(indent+3)*'    '}<tr>'''
					del(line[0])
					n += 1
					for i in line:
						tbody += f'''<td align="center">{i}</td>'''
					tbody += '''</tr>\n'''
			tbody = f'''{(indent+3)*'    '}<tr><td align="center" rowspan="{n}" align="center" valign="middle" style="border-bottom:solid 1px">{tbody}'''
			div += f'''{tbody}{(indent+2)*'    '}</tbody>\n{(indent+1)*'    '}</table>\n{indent*'    '}</div>'''		
		else:
			for line in table:
				div += f'''{(indent+3)*'    '}<tr>'''
				line = line.strip().split('\t')
				for i in line:
					div += f'''<td align="center">{i}</td>'''
				div += '''</tr>\n'''
			div += f'''{(indent+2)*'    '}</tbody>\n{(indent+1)*'    '}</table>\n{indent*'    '}</div>'''
	
	print(div, file = out)

#用于将图片写入 html
def figure_write(figure, out, indent = 3):
	print(f'''{indent*'    '}<br><a href="{figure}" target="_blank"><center><img src="{figure}" height="80%" width="80%" /></center></a><br>''', file = out)

#用于读取纯文本
def text_read(text, sep = '；'):
	dict = {}
	text = open(text, 'r')
	for line in text:
		line = line.strip()
		if line and line[0] == '[':
			title = line.strip('[]')
			dict[title] = []
		elif line and line[0] != '#':
			dict[title].append(line)
	
	text.close()
	for key,value in dict.items():
		dict[key] = sep.join(value)
	return(dict)

##执行操作
#工作路径（默认当前路径，若有需要请自行修改）
work_dir = list(os.popen('pwd'))[0].strip()
os.chdir(work_dir)

#读取手动配置文件
project = open(sys.argv[1], 'r')

for line in project:
	line = line.strip()
	if line and line[0] != '#':
		var_name = line.split('=')[0].strip()
		var_value = line.split('=')[1].strip()
		exec(var_name + " = var_value")

project.close()

#移动报告模板、统计文件至工作路径
os.system('mkdir -p report')
if os.path.exists('report/src'):
	os.system(f'rm -rf report/src')
	os.system(f'cp -r {script_dir}/src ./report')
else:
	os.system(f'cp -r {script_dir}/src ./report')

if os.path.exists('report/report_stat'):
	os.system(f'rm -rf report/report_stat')
	os.system(f'cp -r {sys.argv[2]} ./report/report_stat')
else:
	os.system(f'cp -r {sys.argv[2]} ./report/report_stat')

if os.path.exists('report/report_stat/table0-all_summary.xls'):
	os.system('rm report/report_stat/table0-all_summary.xls')

#获取序列 id
seq_name = []
genome_summary = open('report_stat/table_genome_summary.xls', 'r')
genome_summary.readline()
for line in genome_summary:
	seq_name.append(line.split('\t')[1])

genome_summary.close()

#部分结果文字描述部分
text = text_read('report/report_stat/word-summary.txt', sep = '；')

#生成客户/公司信息
indent = 4
illumina = illumina.split('_')

title = f'''{indent*'    '}<tr><td align="center" colspan="4">项目信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目编号</td><td align="center" width="500px" colspan="3">{项目编号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">开题单号</td><td align="center" width="500px" colspan="3">{开题单号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目类型</td><td align="center" width="500px" colspan="3">{项目类型}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">样品个数</td><td align="center" width="500px" colspan="3">{样品个数}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">测序平台</td><td align="center" width="500px" colspan="3">Illumina {illumina[0]} / Pacbio {pacbio}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">分析类型</td><td align="center" width="500px" colspan="3">{分析类型}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">客户信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">单位名称</td><td align="center" width="500px" colspan="3">{单位名称}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目联系人</td><td align="center" width="100px" colspan="3">{项目联系人}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">派森诺联系人</td></tr>
	{indent*'    '}<tr><td align="center" width="200px" rowspan="2">技术支持</td><td align="center" width="100px">电话</td><td align="center" width="300px">021-80118168-8617</td></tr>
	{indent*'    '}<tr><td align="center" width="100px">邮箱</td><td align="center" width="300px">microsupport@personalbio.cn</td></tr>'''

#套用报告模板，添加内容
os.chdir('report')
report_test = open(f'{开题单号}.html', 'w')

plasmid_text1=f'''
		<p class="load_character">将组装的质粒序列与质粒数据库进行比对，对比对结果进行分析，total score值排前5的比对结果统计如下：</p>
            
	<br>
	<b class="tuming">表 样品质粒序列比对结果TOP5统计</b>
'''
plasmid_text2=f'''
            <p class="load_character biaozhu" style="text-indent:9em">Seq ID：序列ID；</p>
            <p class="load_character biaozhu" style="text-indent:9em">Qry_id：样品质粒ID；</p>
            <p class="load_character biaozhu" style="text-indent:9em">Sub_id：比对上的目标序列ID；</p>
            <p class="load_character biaozhu" style="text-indent:9em">identity：序列比对的一致性百分比；</p>
            <p class="load_character biaozhu" style="text-indent:9em">aln_len：比对上的长度；</p>
            <p class="load_character biaozhu" style="text-indent:9em">miss_num：未比对上的碱基数；</p>
            <p class="load_character biaozhu" style="text-indent:9em">gap_num：比对中的gap数；</p>
            <p class="load_character biaozhu" style="text-indent:9em">query_st：样品质粒比对起始位置；</p>
            <p class="load_character biaozhu" style="text-indent:9em">qyery_ed：样品质粒比对终止位置；</p>
            <p class="load_character biaozhu" style="text-indent:9em">subject_st：目标序列比对起始位置；</p>
            <p class="load_character biaozhu" style="text-indent:9em">subject_ed：目标序列比对终止位置；</p>
            <p class="load_character biaozhu" style="text-indent:9em">E_value：比对结果的期望值；</p>
            <p class="load_character biaozhu" style="text-indent:9em">total_score：比对分数；</p>
'''
plasmid_text3=f'''
		<p class="load_character">本项目无质粒序列。</p>
'''
with open( script_dir + '/report_temp.html', 'r') as temp:
	for line in temp:
		
		#title
		if '@@title@@' in line:
			print(title, file = report_test)
		elif '@@单位名称@@' in line:
			line = line.strip('\n').split('@@单位名称@@')
			print(f'{line[0]}{单位名称}{line[1]}', file = report_test)
		elif '@@制定日期@@' in line:
			line = line.strip('\n').split('@@制定日期@@')
			print(f'{line[0]}{制定日期}{line[1]}', file = report_test)
        
		#样品信息
		elif '@@sample_name@@' in line:
			line = line.strip('\n').split('@@sample_name@@')
			print(f'{line[0]}{sample_name}{line[1]}', file = report_test)
		elif '@@PE@@' in line and '@@pacbio@@' in line:
			line = line.strip('\n').split('@@PE@@')
			line = f'{line[0]}{illumina[0]}{line[1]}'
			line = line.split('@@pacbio@@')
			line = f'{line[0]}{pacbio}{line[1]}'
			print(line, file = report_test)
		
		#表格
		elif '@@table_sample@@' in line:
			table_write('./report_stat/table_sample.xls', out = report_test, id = 'table_sample', head = True, rowname = False, indent = 3)
		elif '@@table_rawdata_summary@@' in line:
			table_write('./report_stat/table_rawdata_summary.xls', out = report_test, id = 'table_rawdata_summary', head = True, rowname = False, indent = 3)
		elif '@@table_cleandata_summary@@' in line:
			table_write('./report_stat/table_cleandata_summary.xls', out = report_test, id = 'table_cleandata_summary', head = True, rowname = False, indent = 3)
		elif '@@table_survey@@' in line:
			table_write('./report_stat/table_survey.xls', out = report_test, id = 'table_survey', head = True, rowname = True, indent = 3)
		elif '@@table_pacbio_summary@@' in line:
			table_write('./report_stat/table_pacbio_summary.xls', out = report_test, id = 'table_pacbio_summary', head = True, rowname = False, indent = 3)
		elif '@@table_genome_summary@@' in line:
			table_write('./report_stat/table_genome_summary.xls', out = report_test, id = 'table_genome_summary', head = True, rowname = True, indent = 3)
		
		elif '@@table_plasmids_summary@@' in line:
			if os.path.isfile("./report_stat/table_plasmids_summary.xls"):
				print(plasmid_text1, file = report_test)
				table_write('./report_stat/table_plasmids_summary.xls', out = report_test, id = 'table_plasmids_summary', head = True, rowname = True, indent = 3)
				print(plasmid_text2, file = report_test)
			else:
				print(plasmid_text3, file = report_test)
		elif '@@table_gene_summary@@' in line:
			table_write('./report_stat/table_gene_summary.xls', out = report_test, id = 'table_gene_summary', head = True, rowname = True, indent = 3)
		elif '@@table_ncRNA_summary@@' in line:
			table_write('./report_stat/table_ncRNA_summary.xls', out = report_test, id = 'table_ncRNA_summary', head = True, rowname = True, indent = 3)
		elif '@@table_CRISPRs_summary@@' in line:
			table_write('./report_stat/table_CRISPRs_summary.xls', out = report_test, id = 'table_CRISPRs_summary', head = True, rowname = True, indent = 3)

		elif '@@table_repeatsmask@@' in line:
			table_write('./report_stat/table_repeatsmask.xls', out = report_test, id = 'table_repeatsmask', head = True, rowname = True, indent = 3)
		elif '@@table_repeatstrf@@' in line:
			table_write('./report_stat/table_repeatstrf.xls', out = report_test, id = 'table_repeatstrf', head = True, rowname = True, indent = 3)

		elif '@@table_prophage_summary@@' in line:
			table_write('./report_stat/table_prophage_summary.xls', out = report_test, id = 'table_prophage_summary', head = True, rowname = True, indent = 3)
		elif '@@table_VFDB_summary@@' in line:
			table_write('./report_stat/table_VFDB_summary.xls', out = report_test, id = 'table_VFDB_summary', head = True, rowname = False, indent = 3)
		elif '@@table_CARD_summary@@' in line:
			table_write('./report_stat/table_CARD_summary.xls', out = report_test, id = 'table_CARD_summary', head = True, rowname = True, indent = 3)
		elif '@@table_CAZy_summary@@' in line:
			table_write('./report_stat/table_CAZy_summary.xls', out = report_test, id = 'table_CAZy_summary', head = True, rowname = True, indent = 3)
		elif '@@table_mvirdb@@' in line:
			table_write('./report_stat/table_mvirdb.xls', out = report_test, id = 'table_mvirdb', head = True, rowname = False, indent = 3)
		elif '@@table_antismash@@' in line:
			table_write('./report_stat/table_antismash.xls', out = report_test, id = 'table_antismash', head = True, rowname = True, indent = 3)
		elif '@@table_nt_summary@@' in line:
			table_write('./report_stat/table_nt_summary.xls', out = report_test, id = 'table_nt_summary', head = True, rowname = True, indent = 3)
		elif '@@table_signalp@@' in line:
			table_write('./report_stat/table_signalp.xls', out = report_test, id = 'table_signalp', head = True, rowname = False, indent = 3)
		elif '@@table_secretory_protein@@' in line:
			table_write('./report_stat/table_secretory_protein.xls', out = report_test, id = 'table_secretory_protein', head = True, rowname = False, indent = 3)
		elif '@@table_t3ss@@' in line:
			table_write('./report_stat/table_t3ss.xls', out = report_test, id = 'table_t3ss', head = True, rowname = True, indent = 3)
		elif '@@table_gene_annoation@@' in line:
			table_write('./report_stat/table_gene_annoation_summary.xls', out = report_test, id = 'table_gene_annoation', head = True, rowname = True, indent = 3)
		elif '@@table_eggNOG@@' in line:
			table_write('./report_stat/table_eggNOG_summary.xls', out = report_test, id = 'table_eggNOG', head = True, rowname = False, indent = 3)
		
		#图片
		elif '@@figure-per_base_quality@@' in line:
			figure_write('./report_stat/figure-per_base_quality.png', out = report_test, indent = 3)
		elif '@@figure-error@@' in line:
			figure_write('./report_stat/figure-error.png', out = report_test, indent = 3)
		elif '@@figure-basecontent@@' in line:
			figure_write('./report_stat/figure-basecontent.png', out = report_test, indent = 3)
		elif '@@figure-kmer_example@@' in line:
			figure_write('./src/image/survey.example.png', out = report_test, indent = 3)
		elif '@@figure-survey_plot@@' in line:
			figure_write('./report_stat/figure-survey_plot.png', out = report_test, indent = 3)
		elif '@@figure-pacbio_reads_length@@' in line:
			figure_write('./report_stat/figure-pacbio_reads_length.png', out = report_test, indent = 3)
		elif '@@figure-depth_gc@@' in line:
			figure_write('./report_stat/figure-depth_gc.png', out = report_test, indent = 3)
		elif '@@figure-genelength@@' in line:
			figure_write('./report_stat/figure-genelength.png', out = report_test, indent = 3)
		elif '@@figure-prophage.vfdb.card@@' in line:
			figure_write('./report_stat/figure-prophage.vfdb.card.png', out = report_test, indent = 3)
		elif '@@figure-island.vfdb.card@@' in line:
			figure_write('./report_stat/figure-island.vfdb.card.png', out = report_test, indent = 3)
		elif '@@figure-islandview@@' in line:
			figure_write('./report_stat/figure-islandview.png', out = report_test, indent = 3)
		elif '@@figure-island.gene@@' in line:
			figure_write('./report_stat/figure-island.gene.png', out = report_test, indent = 3)
		elif '@@figure-CAZy@@' in line:
			figure_write('./report_stat/figure-CAZy.png', out = report_test, indent = 3)
		elif '@@figure-signalp_example@@' in line:
			figure_write('./src/image/signalp_example.png', out = report_test, indent = 3)
		elif '@@figure-antiSMASH@@' in line:
			figure_write('./src/image/antiSMASH.png', out = report_test, indent = 3)
		elif '@@figure-annotation.summary@@' in line:
			figure_write('./report_stat/figure-annotation.summary.png', out = report_test, indent = 3)
		elif '@@figure-nr.species@@' in line:
			figure_write('./report_stat/figure-nr.species.png', out = report_test, indent = 3)
		elif '@@figure-eggNOG@@' in line:
			figure_write('./report_stat/figure-eggNOG.png', out = report_test, indent = 3)
		elif '@@figure-KEGG@@' in line:
			figure_write('./report_stat/figure-KEGG.png', out = report_test, indent = 3)
		elif '@@figure-KEGG_pathway@@' in line:
			figure_write('./report_stat/figure-KEGG_pathway.png', out = report_test, indent = 3)
		elif '@@figure-GO@@' in line:
			figure_write('./report_stat/figure-GO.png', out = report_test, indent = 3)
		elif '@@figure-TCDB@@' in line:
			figure_write('./report_stat/figure-TCDB.png', out = report_test, indent = 3)
		elif '@@figure-TCDBsubclass@@' in line:
			figure_write('./report_stat/figure-TCDB.subclass.png', out = report_test, indent = 3)
		elif '@@figure-PHI@@' in line:
			figure_write('./report_stat/figure-PHI.png', out = report_test, indent = 3)
		elif '@@figure-cgview@@' in line:
			if len(seq_name) == 1:
				figure_write(f'./report_stat/figure-{seq_name[0]}_circle.png', out = report_test, indent = 3)
				print(f'            <b class="tuming">图 基因组圈图（{seq_name[0]}）</b>', file = report_test)
			else:
				for i in range(0, len(seq_name)):
					figure_write(f'./report_stat/figure-genome_cgview/{seq_name[i]}_circle.png', out = report_test, indent = 3)
					print(f'            <b class="tuming">图 基因组圈图（{seq_name[i]}）</b>', file = report_test)
		
		#CRISPRs
		elif '@@CRISPRs@@' in line:
			line = line.strip('\n').split('@@CRISPRs@@')
			print(f"{line[0]}{text['CRISPRs统计']}{line[1]}", file = report_test)
		elif '@@PHASTER@@' in line:
			line = line.strip('\n').split('@@PHASTER@@')
			print(f"{line[0]}{text['原噬菌体统计']}{line[1]}", file = report_test)
		elif '@@SignalP@@' in line:
			line = line.strip('\n').split('@@SignalP@@')
			print(f"{line[0]}{text['信号肽统计']}{line[1]}", file = report_test)
		elif '@@TMHMM@@' in line:
			line = line.strip('\n').split('@@TMHMM@@')
			print(f"{line[0]}{text['跨膜螺旋统计']}{line[1]}", file = report_test)
		elif '@@secretory_protein@@' in line:
			line = line.strip('\n').split('@@secretory_protein@@')
			print(f"{line[0]}{text['分泌蛋白统计']}{line[1]}", file = report_test)
		
		#模板其余部分直接使用
		else:
			print(line.strip('\n'), file = report_test)

temp.close()
report_test.close()
#更换报告封面
os.system('realpath . > pwd')
with open('pwd') as tmp:
	path = tmp.read()
if 'nj' in str(path):
	os.system("sed -i 's/report.png/report_nj.png/g' *.html")
else:
	os.system("sed -i 's/report.png/report_sh.png/g' *.html")
os.system('rm -rf pwd')
	
