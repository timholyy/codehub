#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os, sys ,re

if len(sys.argv) == 0 or sys.argv[0] in ['-h', '--help'] or sys.argv[1] in ['-h', '--help']:
	print('\n用于统计结果文件，在与 1_RawData/   2_HiFiRead/ 同级的目录下运行\npython3 report_stat.py project.txt\n')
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

#读取配置文件
project = open(sys.argv[1], 'r')

for line in project:
	line = line.strip()
	if line and line[0] != '#':
		var_name = line.split('=')[0].strip()
		var_value = line.split('=')[1].strip()
		exec(var_name + " = var_value")

project.close()

#list
samplename=SampleName
lst=[samplename]

##检查文件
print('\n检查文件并整合统计结果，若 Error/Warning 请到相应路经检查！')
error = []
warning = []

for seq_name in lst:
	seq_name=seq_name.split("\t")[0].strip()
	if not os.path.exists(f'1_RawData/{seq_name}.subreads.summary') and not os.path.exists('1_RawData/pacbio.summary') and not os.path.exists('1_RawData/reads.summary'):
		error.append(f'Error：文件 1_RawData/{seq_name}.subreads.summary （或者命名为 pacbio.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'1_RawData/{seq_name}_subreads_length.png'):
		error.append(f'Error：文件 1_RawData/{seq_name}_subreads_length.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'2_HiFiRead/{seq_name}.ccs.summary'):
		error.append(f'Error：文件 2_HiFiRead/{seq_name}.ccs.summary （或者命名为 pacbio.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'2_HiFiRead/{seq_name}_ccs_length.png'):
		error.append(f'Error：文件 2_HiFiRead/{seq_name}_ccs_length.png 不存在，请检查结果路径/文件的完整性')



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
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform', file = table1)

reg=re.compile(r'(\d+)[Kk]')
#reg=re.compile(r'(\S+)bp')
insert=reg.search(f"{INSERT}").group(1)

for line in lst:
	print(f'{line}\tS{insert}K\t{insert} bp\tPacBio {pacbio}', file = table1)

table1.close()
print(f'表1 测序策略概述（table1-sample.xls），生成成功')


#表4 三代测序数据序列长度统计,如果以后改成多个样品一个报告的时候，可以考虑按这种格式显示统计结果。
'''
table4 = open('report_stat/table2-pacbio_summary.xls', 'w')
print(f'Sample\tTotal sequence number\tTotal sequence length\tLongest\tShortest\tN20\tN50\tN90\tN number\tN rate\tGC content %', file = table4)
for line in lst:
	line=line.split("\t")[0].strip()
	IN2 = open(f"1_RawData/{SampleName}.subreads.stat", 'r')
	for line1 in IN2:
		if line1 and line1[0] != "#":
			line1 = line1.strip()
			print(f'{line1}', file = table4)	
	IN2.close()

table4.close()
'''
os.system(f'cat   1_RawData/{SampleName}.subreads.summary > report_stat/pacbio.summary')
os.system(f'cat   2_HiFiRead/{SampleName}.ccs.summary > report_stat/ccs.summary')
print(f'表4 三代测序数据序列长度统计（table4-pacbio_summary.xls），统计完毕')




#图2-图5 fastqc质量评估图
for line in lst:
	line=line.split("\t")[0].strip()
	os.system(f'cp -r  1_RawData/{SampleName}_subreads_length.p* report_stat/')
	os.system(f'cp -r  2_HiFiRead/{SampleName}_ccs_length.p* report_stat/')

print(f'图2 length distribution plot，处理完毕')



