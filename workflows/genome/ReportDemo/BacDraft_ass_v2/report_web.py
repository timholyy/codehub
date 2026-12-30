#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os, sys ,re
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
	print(f'''{indent*'    '}<br><a href="{figure}" target="_blank"><center><img src="{figure}" height="60%" width="60%" /></center></a><br>''', file = out)

#用于读取纯文本
def text_write(text, sep = '；'):
	list = []
	text = open(text, 'r')
	for line in text:
		list.append(line.strip())
	text.close()
	list = sep.join(list)
	return(list)

##执行操作
#工作路径（默认当前路径，若有需要请自行修改）
work_dir = list(os.popen('pwd'))[0].strip()
os.chdir(work_dir)

#读取样本名称列表，几列无所谓，但是第一列一定要为为样本名称
sample_all = []
sample_file = open(sys.argv[1], 'r')
for line in sample_file:
	sample_all.append(line.split('\t')[0].strip())

sample_file.close()

#读取手动配置文件
project = open(sys.argv[2], 'r')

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

if os.path.exists(f'report/report_stat'):
	os.system(f'rm -rf report/report_stat')
	os.system(f'cp -r {sys.argv[3]} ./report/report_stat')
else:
	os.system(f'cp -r {sys.argv[3]} ./report/report_stat')

if os.path.exists('report/report_stat/table0-all_summary.xls'):
	os.system('rm report/report_stat/table0-all_summary.xls')

#生成客户/公司信息
indent = 4
illumina = illumina.split('_')

title = f'''{indent*'    '}<tr><td align="center" colspan="4">项目信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目编号</td><td align="center" width="500px" colspan="3">{项目编号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">开题单号</td><td align="center" width="500px" colspan="3">{开题单号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目类型</td><td align="center" width="500px" colspan="3">{项目类型}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">样品个数</td><td align="center" width="500px" colspan="3">{样品个数}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">测序平台</td><td align="center" width="500px" colspan="3">Illumina {illumina[0]}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">分析类型</td><td align="center" width="500px" colspan="3">{分析类型}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">客户信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">单位名称</td><td align="center" width="500px" colspan="3">{单位名称}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目联系人</td><td align="center" width="100px" colspan="3">{项目联系人}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">派森诺联系人</td></tr>
	{indent*'    '}<tr><td align="center" width="200px" rowspan="2">技术支持</td><td align="center" width="100px">电话</td><td align="center" width="300px">021-80118168-8617</td></tr>
	{indent*'    '}<tr><td align="center" width="100px">邮箱</td><td align="center" width="300px">microsupport@personalbio.cn</td></tr>'''

#生成 table1
table1 = open('./report/report_stat/table_sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table1)

for sample_name in sample_all:
	print(f"{sample_name}\tPE\t400 bp\tIllumina {illumina[0]}\tPaired-end, 2×{illumina[1].split('PE')[1]}bp", file = table1)

table1.close()

#套用报告模板，添加内容
os.chdir('report')
report_test = open(f'{开题单号}.html', 'w')

#判断是哪里的合同  sh 或 nj
njtest=re.search(r'nj',项目编号)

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
		elif '@@PE@@' in line and '@@sample_number@@' in line:
			line = line.strip('\n').split('@@PE@@')
			line = f'{line[0]}{illumina[0]}{line[1]}'
			line = line.split('@@sample_number@@')
			line = f'{line[0]}{样品个数}{line[1]}'
			print(line, file = report_test)
		elif '@@组装软件@@' in line:
			line = line.strip('\n').split('@@组装软件@@')
			if 组装软件:
				print(f'{line[0]}最终选择 {组装软件} 的结果，{line[1]}', file = report_test)
			else:
				print(f'{line[0]}{line[1]}', file = report_test)
		
		#表格
		elif '@@table_sample@@' in line:
			table_write('./report_stat/table_sample.xls', out = report_test, id = 'table_sample', head = True, rowname = False, indent = 3)
		elif '@@table_rawdata_summary@@' in line:
			table_write('./report_stat/table_rawdata_summary.xls', out = report_test, id = 'table_rawdata_summary', head = True, rowname = False, indent = 3)
		elif '@@table_cleandata_summary@@' in line:
			table_write('./report_stat/table_cleandata_summary.xls', out = report_test, id = 'table_cleandata_summary', head = True, rowname = False, indent = 3)
		elif '@@table_genome_summary@@' in line:
			table_write('./report_stat/table_genome_summary.xls', out = report_test, id = 'table_genome_summary', head = True, rowname = True, indent = 3)

		#图片
		elif '@@figure-per_base_quality@@' in line:
			figure_write('./report_stat/figure-per_base_quality.png', out = report_test, indent = 3)
		elif '@@figure-error@@' in line:
			figure_write('./report_stat/figure-error.png', out = report_test, indent = 3)
		elif '@@figure-basecontent@@' in line:
			figure_write('./report_stat/figure-basecontent.png', out = report_test, indent = 3)
		elif '@@figure-kmer_example@@' in line:
			figure_write('./src/image/survey.example.png', out = report_test, indent = 3)
		
		#示例样本
		elif '@@sample_example@@' in line:
			line = line.strip('\n').split('@@sample_example@@')
			print(f'{line[0]}{sample_all[0]}{line[1]}', file = report_test)
		
		#CRISPRs 文字描述部分
		elif '@@CRISPRs@@' in line:
			line = line.strip('\n').split('@@CRISPRs@@')
			print(f"{line[0]}{text_write('./report_stat/word-summary.txt', sep = '；')}{line[1]}", file = report_test)
		#修改pdf报告背景 20220316
		elif './src/image/report-sh.png' in line:
			if njtest:
				line=re.sub('report-sh','report_nj',line)
				print(line.strip('\n'), file = report_test)
			else:
				print(line.strip('\n'), file = report_test)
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
