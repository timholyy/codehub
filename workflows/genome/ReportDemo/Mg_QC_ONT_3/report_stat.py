#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os, sys

if len(sys.argv) == 0 or len(sys.argv) == 1 or sys.argv[0] in ['-h', '--help'] or sys.argv[1] in ['-h', '--help']:
	print('\n用于统计结果文件，在与样本名称同级的目录下运行\npython3 report_stat.py <sample_list>\n')
	exit()

##预设置 / 读取
#定义函数控制整数千分位、小数位数
def report_num(n, f = 4):
	if isinstance(n, str):
		try:
			n = int(n)
		except ValueError:
			n = float(n)
	if isinstance(n, int):
		n = format(n, ',')
	elif isinstance(n, float):
		if f == 0:
			n = format(int(n), ',')
		elif n == 0:
			n = int(n)
		else:
			n = f'%.{f}f'%n
	return(n)

#工作路径（默认当前路径，若有需要请自行修改）
work_dir = list(os.popen('pwd'))[0].strip()
os.chdir(work_dir)

#读取样本名称列表，几列无所谓，但是第一列一定要为为样本名称
sample_all = []
sample_file = open(sys.argv[1], 'r')
for line in sample_file:
	sample_all.append(line.split('\t')[0].strip())

sample_file.close()
print(f'\n发现样本 {sample_all}')

##检查文件
print('\n检查文件并整合统计结果，若 Error/Warning 请到相应路经检查！')
error = []
warning = []

for sample_name in sample_all:
	if not os.path.exists(f'{sample_name}/nanopore/{sample_name}.summary') and not os.path.exists('{sample_name}/nanopore/nanopore.summary') and not os.path.exists('{sample_name}/nanopore/reads.summary'):
		error.append(f'Error：文件{sample_name}/nanopore/{sample_name}.summary （或者命名为 nanopore.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/nanopore/reads_length.png'):
		error.append(f'Error：文件 {sample_name}/nanopore/reads_length.png 不存在，请检查结果路径/文件的完整性')
if warning:
	for i in warning:
		print(i)

if error:
	for i in error:
		print(i)
	print('统计终止，请确认文件无误后再运行！\n')
	exit()

##依次统计，生成统计结果文件，用于report
os.system('mkdir -p report_stat')
print('\n检查无误（无视 Warning），整合统计结果')

#表1 测序策略概述
table1 = open('report_stat/table1-sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table1)
for sample_name in sample_all:
	print(f'{sample_name}\t--\t-- kb\tONT\tStandard', file = table1)

table1.close()
print(f'表1 测序策略概述（table1-sample.xls），生成成功')
#表2 三代测序数据序列长度统计
table2 = open('report_stat/table2-nanopore_summary.xls', 'w')
print(f'Sample\tValue', file = table2)
for sample_name in sample_all:	
	try:
		stat = open(f'{sample_name}/nanopore/{sample_name}.summary', 'r')
	except FileNotFoundError:
		try:
			stat = open(f'{sample_name}/nanopore/nanopore.summary', 'r')
		except FileNotFoundError:
			stat = open(f'{sample_name}/nanopore/nanopore.summary', 'r')

	stat.readline()
	table2_stat = []
	for i in range(0, 14):
		table2_stat.append(stat.readline().strip().split('\t')[1])
	stat.close()

	print(f'{sample_name}\tTotal sequence number\t{report_num(table2_stat[2])}', file = table2)
	print(f'{sample_name}\tTotal sequence length (bp)\t{report_num(table2_stat[11])}', file = table2)
	print(f'{sample_name}\tLongest (bp)\t{report_num(table2_stat[1])}', file = table2)
	print(f'{sample_name}\tShortest (bp)\t{report_num(table2_stat[0])}', file = table2)
	print(f'{sample_name}\tN20 (bp)\t{report_num(table2_stat[3])}', file = table2)
	print(f'{sample_name}\tN50 (bp)\t{report_num(table2_stat[5])}', file = table2)
	print(f'{sample_name}\tN90 (bp)\t{report_num(table2_stat[7])}', file = table2)
	print(f'{sample_name}\tN number\t{report_num(table2_stat[9])}', file = table2)
	print(f'{sample_name}\tN rate\t{report_num(table2_stat[10], 5)}', file = table2)
	print(f'{sample_name}\tGC content %\t{report_num(table2_stat[12], 2)}', file = table2)

table2.close()
print(f'表4 三代测序数据序列长度统计（table2-nanopore_summary.xls），统计完毕')


#图1

os.system(f'cp {sample_all[0]}/nanopore/reads_length.png report_stat/figure1-nanopore_reads_length.png')
print(f'图1 三代测序数据序列长度分布图，处理完毕')


##所有表格的合并结果，便于在一起观察，填写手动报告
print('所有表格的合并结果，便于在一起观察，填写手动报告，见 report_stat/table0-all_summary.xls\n')
table0 = open('report_stat/table0', 'w')
print('', file = table0)
table0.close()

os.system('cat  report_stat/table1-sample.xls report_stat/table2-nanopore_summary.xls> report_stat/table0-all_summary.xls')

os.system('rm report_stat/table0')
