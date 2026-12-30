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

lst=[SampleName]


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


#生成客户/公司信息
indent = 4
#	{indent*'    '}<tr><td align="center" width="200px" rowspan="2">产品经理</td><td align="center" width="100px" rowspan="2">***</td><td align="center" width="100px">电话</td><td align="center" width="300px">025-58185663-834</td></tr>
#	{indent*'    '}<tr><td align="center" width="100px">邮箱</td><td align="center" width="300px">zhanghh@personalbio.cn</td></tr>
#	{indent*'    '}<tr><td align="center" width="200px">课题组负责人</td><td align="center" width="100px" colspan="3">{课题组负责人}</td></tr>
#	{indent*'    '}<tr><td align="center" width="200px">单位地址</td><td align="center" width="500px" colspan="3">{单位地址}</td></tr>

title = f'''{indent*'    '}<tr><td align="center" colspan="4">项目信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目编号</td><td align="center" width="500px" colspan="3">{项目编号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">开题单号</td><td align="center" width="500px" colspan="3">{开题单号}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目类型</td><td align="center" width="500px" colspan="3">{项目类型}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">样品名称</td><td align="center" width="500px" colspan="3">{SampleName}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">测序平台</td><td align="center" width="500px" colspan="3">Pacbio {pacbio}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">分析类型</td><td align="center" width="500px" colspan="3">{分析类型}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">客户信息</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">单位名称</td><td align="center" width="500px" colspan="3">{单位名称}</td></tr>
	{indent*'    '}<tr><td align="center" width="200px">项目联系人</td><td align="center" width="100px" colspan="3">{项目联系人}</td></tr>
	{indent*'    '}<tr><td align="center" colspan="4">派森诺联系人</td></tr>
	{indent*'    '}<tr><td align="center" width="200px" rowspan="2">技术支持</td><td align="center" width="100px">电话</td><td align="center" width="300px">025-58185663-834</td></tr>
	{indent*'    '}<tr><td align="center" width="100px">邮箱</td><td align="center" width="300px">genome_support@personalbio.cn</td></tr>'''

#套用报告模板，添加内容
os.chdir('report')
report_test = open(f'{开题单号}.html', 'w')


#判断是哪里的合同  sh 或 nj

njtest=re.search(r'nj',项目编号)
#print (njtest)



with open(script_dir + '/report_temp.html', 'r') as temp:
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
		elif '@@pacbio@@' in line:
			line = line.split('@@pacbio@@')
			line = f'{line[0]}{pacbio}{line[1]}'
			print(line, file = report_test)
		
		#表格
		elif '@@table1@@' in line:
			table_write('./report_stat/table1-sample.xls', out = report_test, id = 'table1', head = True, rowname = False, indent = 3)
		elif '@@table2@@' in line:
			table_write('./report_stat/pacbio.summary', out = report_test, id = 'table4', head = True, rowname = False, indent = 3)
		#图片
		elif '@@figure2@@' in line:
			for name in lst:
				name = name.split("\t")[0].strip()
				figure_write(f"./report_stat/{SampleName}_subreads_length.png", out = report_test, indent = 3)
		elif '@@table3@@' in line:
			table_write('./report_stat/ccs.summary', out = report_test, id = 'table5', head = True, rowname = False, indent = 3)
		#图片
		elif '@@figure3@@' in line:
			for name in lst:
				name = name.split("\t")[0].strip()
				figure_write(f"./report_stat/{SampleName}_ccs_length.png", out = report_test, indent = 3)
		#修改pdf报告背景
		elif './src/image/report-sh.png' in line:
			if njtest:
				line=re.sub('report-sh','report-nj',line)
				print(line.strip('\n'), file = report_test)
			else:
				print(line.strip('\n'), file = report_test)
		#模板其余部分直接使用
		else:
			print(line.strip('\n'), file = report_test)

temp.close()
report_test.close()
