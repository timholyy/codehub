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
	if not os.path.exists(f'{sample_name}/1_RawData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/1_RawData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/2_HQData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/2_HQData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.contigs.summary'):
		error.append(f'Error：文件 {sample_name}/3_Assembly/{sample_name}.contigs.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.scaffolds.summary'):
		error.append(f'Error：文件 {sample_name}/3_Assembly/{sample_name}.scaffolds.summary 不存在，请检查结果路径/文件的完整性')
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
#表4 基因组拼装的数据统计
table_genome_summary = open('report_stat/table_genome_summary.xls', 'w')
print('Sample\tProperty\tContig\tScaffold', file = table_genome_summary)
genome_size = {}

for sample_name in sample_all:
	stat_contigs = open(f'{sample_name}/3_Assembly/{sample_name}.contigs.summary', 'r')
	stat_contigs.readline()
	stat_scaffolds = open(f'{sample_name}/3_Assembly/{sample_name}.scaffolds.summary', 'r')
	stat_scaffolds.readline()
	table_genome_summary_stat = []
	
	for i in range(0, 14):
		table_genome_summary_stat.append([stat_contigs.readline().strip().split('\t')[1], stat_scaffolds.readline().strip().split('\t')[1]])
	
	stat_contigs.close()
	stat_scaffolds.close()
	
	print(f'{sample_name}\tTotal sequence number\t{report_num(table_genome_summary_stat[2][0])}\t{report_num(table_genome_summary_stat[2][1])}', file = table_genome_summary)
	print(f'{sample_name}\tTotal sequence length\t{report_num(table_genome_summary_stat[11][0])}\t{report_num(table_genome_summary_stat[11][1])}', file = table_genome_summary)
	print(f'{sample_name}\tMax sequence length\t{report_num(table_genome_summary_stat[1][0])}\t{report_num(table_genome_summary_stat[1][1])}', file = table_genome_summary)
	print(f'{sample_name}\tMin sequence length\t{report_num(table_genome_summary_stat[0][0])}\t{report_num(table_genome_summary_stat[0][1])}', file = table_genome_summary)
	print(f'{sample_name}\tN20\t{report_num(table_genome_summary_stat[3][0])}\t{report_num(table_genome_summary_stat[3][1])}', file = table_genome_summary)
	print(f'{sample_name}\tN50\t{report_num(table_genome_summary_stat[5][0])}\t{report_num(table_genome_summary_stat[5][1])}', file = table_genome_summary)
	print(f'{sample_name}\tN90\t{report_num(table_genome_summary_stat[7][0])}\t{report_num(table_genome_summary_stat[7][1])}', file = table_genome_summary)
	print(f'{sample_name}\tN number\t{report_num(table_genome_summary_stat[9][0])}\t{report_num(table_genome_summary_stat[9][1])}', file = table_genome_summary)
	print(f'{sample_name}\tN rate\t{report_num(table_genome_summary_stat[10][0], 5)}\t{report_num(table_genome_summary_stat[10][1], 5)}', file = table_genome_summary)
	print(f'{sample_name}\tGC content %\t{report_num(table_genome_summary_stat[12][0], 2)}\t{report_num(table_genome_summary_stat[12][1], 2)}', file = table_genome_summary)
	print(f'{sample_name}\tSequences greater than 1kb\t{report_num(table_genome_summary_stat[13][0])}\t{report_num(table_genome_summary_stat[13][1])}', file = table_genome_summary)
	genome_size[sample_name] = int(table_genome_summary_stat[11][0])

table_genome_summary.close()
print(f'表4 基因组拼装的数据统计（table_assembly_summary.xls），统计完毕')




#表2 测序数据统计
table_rawdata_summary = open('report_stat/table_rawdata_summary.xls', 'w')
print('Sample\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate', file = table_rawdata_summary)
raw_reads = {}

for sample_name in sample_all:
	line = os.popen(f'cat {sample_name}/1_RawData/{sample_name}.summary').readlines()[1].strip().split('\t')
	print(f'{sample_name}\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4], 2)}\t{report_num(line[5], 2)}\t{report_num(line[6], 2)}', file = table_rawdata_summary)
	raw_reads[sample_name] = [int(line[1]), int(line[2])]

table_rawdata_summary.close()
print(f'表2 测序数据统计（table_rawdata_summary.xls），统计完毕')

#表3 数据过滤统计
table_cleandata_summary = open('report_stat/table_cleandata_summary.xls', 'w')
print('Sample\tHQ Reads\tHQ Reads %\tHQ Data (bp)\tHQ Data %\tCoverage (×)', file = table_cleandata_summary)

for sample_name in sample_all:
	hq_msg = os.popen(f'cat {sample_name}/2_HQData/{sample_name}.summary').readlines()[1].strip().split('\t')
	hq_reads_rate = 100 * int(hq_msg[1])/raw_reads[sample_name][0]
	hq_base_rate = 100 * int(hq_msg[2])/raw_reads[sample_name][1]
	coverage = int(hq_msg[2])/genome_size[sample_name]
	print(f'{sample_name}\t{report_num(hq_msg[1])}\t{report_num(hq_reads_rate, 2)}\t{report_num(hq_msg[2])}\t{report_num(hq_base_rate, 2)}\t{report_num(coverage, 0)}', file = table_cleandata_summary)

table_cleandata_summary.close()
print(f'表3 数据过滤统计（table_cleandata_summary.xls），统计完毕')

#图2-图5 fastqc质量评估图

os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.qc.png report_stat/figure-per_base_quality.png')
os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.error.png report_stat/figure-error.png')
os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.basecontent.png report_stat/figure-basecontent.png')

print(f'图 qc质量评估图，处理完毕')


##生成删除脚本，删除结果中的中间文件（不包含report）
print('\n生成脚本“rm_mv_file.sh”，用于删除中间文件（不包含 report_stat），以及重命名 COG -- eggNOG\n')
rm_sh = open('rm_mv_file.sh', 'w')
print('#删除中间文件', file = rm_sh)
print('#rm -rf report_stat', file = rm_sh)
print('rm */1_RawData/your_output*', file = rm_sh)
print('rm */2_HQData/list', file = rm_sh)
print('rm */3_Assembly/*Round*.fasta', file = rm_sh)
rm_sh.close()

##所有表格的合并结果，便于在一起观察，填写手动报告
print('所有表格的合并结果，便于在一起观察，填写手动报告，见 report_stat/table0-all_summary.xls\n')
table0 = open('report_stat/table0', 'w')
print('', file = table0)
table0.close()


os.system('rm report_stat/table0')
