#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os, sys,re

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

#读取配置文件
project = open(sys.argv[2], 'r')

for line in project:
	line = line.strip()
	if line and line[0] != '#':
		var_name = line.split('=')[0].strip()
		var_value = line.split('=')[1].strip()
		exec(var_name + " = var_value")

project.close()

#确定基因组环形/线性
genome_type = {}
linear = linear.split('|')

for sample_name in sample_all:
	genome_type[sample_name] = 'linear' if sample_name in linear else 'circular'

##检查文件
print('\n检查文件并整合统计结果，若 Error 请到相应路经检查！')
error = []

for sample_name in sample_all:
	if not os.path.exists(f'{sample_name}/1_RawData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/1_RawData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/2_HQData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/2_HQData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.summary.xls') and not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/3_Assembly/{sample_name}.summary.xls（或者命名为 {sample_name}.summary 也能识别）不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/1_gene/{sample_name}.CDS.summary.xls'):
		error.append(f'Error：文件 {sample_name}/4_FunctionElements/1_gene/{sample_name}.CDS.summary.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary'):
		error.append(f'Error：{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/1_NR/blastnr_number'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/1_NR/blastnr_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/2_COG/COG_number'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/2_COG/COG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/3_KEGG/KEGG_number'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/3_KEGG/KEGG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/3_KEGG/KEGG.png'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/3_KEGG/KEGG.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/3_KEGG/map'):
		error.append(f'Error：路径 {sample_name}/5_Annotation/3_KEGG/map 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/4_SwissProt/SP_num'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/4_SwissProt/SP_num 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/5_GO/GO_number'):
		error.append(f'Error：文件 {sample_name}/5_Annotation/5_GO/GO_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_Annotation/5_GO/GO.png'):
		error.append(f'Error：{sample_name}/5_Annotation/5_GO/GO.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/6_GenomicGraph/{sample_name}_circle.png'):
		error.append(f'Error：{sample_name}/6_GenomicGraph/{sample_name}_circle.png 不存在，请检查结果路径/文件的完整性')

if error:
	for i in error:
		print(i)
	print('统计终止，请确认文件无误后再运行！\n')
	exit()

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



#表1 测序策略概述
table1 = open('report_stat/table1-sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table1)

for sample_name in sample_all:
	print(f"{sample_name}\tPE\t400 bp\tIllumina {illumina.split('_')[0]}\tPaired-end, 2×{illumina.split('_')[1].split('PE')[1]}bp", file = table1)

table1.close()
print(f'表1 测序策略概述（table1-sample.xls），生成成功')

#表2 测序数据统计
table2 = open('report_stat/table2-rawdata_summary.xls', 'w')
print('Sample\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate', file = table2)
raw_reads = {}

for sample_name in sample_all:
	line = os.popen(f'cat {sample_name}/1_RawData/{sample_name}.summary').readlines()[1].strip().split('\t')
	print(f'{sample_name}\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4], 2)}\t{report_num(line[5], 2)}\t{report_num(line[6], 2)}', file = table2)
	raw_reads[sample_name] = [int(line[1]), int(line[2])]

table2.close()
print(f'表2 测序数据统计（table2-rawdata_summary.xls），统计完毕')

#表3 数据过滤统计
table3 = open('report_stat/table3-cleandata_summary.xls', 'w')
print('Sample\tHQ Reads\tHQ Reads %\tHQ Data (bp)\tHQ Data %', file = table3)

for sample_name in sample_all:
	hq_msg = os.popen(f'cat {sample_name}/2_HQData/{sample_name}.summary').readlines()[1].strip().split('\t')
	hq_reads_rate = 100 * int(hq_msg[1])/raw_reads[sample_name][0]
	hq_base_rate = 100 * int(hq_msg[2])/raw_reads[sample_name][1]
#	coverage = int(hq_msg[2])/genome_size[sample_name]
	print(f'{sample_name}\t{report_num(hq_msg[1])}\t{report_num(hq_reads_rate, 2)}\t{report_num(hq_msg[2])}\t{report_num(hq_base_rate, 2)}', file = table3)

table3.close()
print(f'表3 数据过滤统计（table3-cleandata_summary.xls），统计完毕')

#表5 开放阅读框预测的数据统计
table5 = open('report_stat/table5-gene_summary.xls', 'w')
print('Sample\tProperty\tValue', file = table5)
orf_num = {}

for sample_name in sample_all:
	stat = open(f'{sample_name}/4_FunctionElements/1_gene/{sample_name}.CDS.summary.xls', 'r')
	i = 0
	for line in stat:
		match = re.match(r'.*?(\d+).*?', line)
		if match and not '.' in line:
			match_num = match.group(1)
			formated_num = report_num(match_num,4)
			formated_line = line.replace(match_num, formated_num)
		else:
			formated_line = line
		i += 1
		if i == 9:
			print(f'{sample_name}\t{formated_line.strip()}', file = table5)
			orf_num[sample_name] = int(line.strip().split('\t')[1])
		elif i > 9 and i <= 18:
			print(f'{sample_name}\t{formated_line.strip()}', file = table5)
	stat.close()

table5.close()
print(f'表5 开放阅读框预测的数据统计（table5-gene_summary.xls），统计完毕')

#表6 非编码RNA预测的数据统计
table6 = open('report_stat/table6-ncRNA_summary.xls', 'w')
print('Sample\tType\tCopy Number\tAverage length (bp)\tTotal length (bp)\t% of genome', file = table6)

for sample_name in sample_all:
	stat = open(f'{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary', 'r')
	for line in stat:
		if line[0:6] != '#ncRNA':
			line = line.strip().split('\t')
			print(f'{sample_name}\t{line[0]}\t{line[1]}\t{report_num(line[2], 0)}\t{report_num(line[3])}\t{report_num(line[4])}', file = table6)
	stat.close()

table6.close()
print(f'表6 非编码RNA预测的数据统计（table6-ncRNA_summary.xls），统计完毕')

#表7 蛋白编码基因功能注释概述
table7 = open('report_stat/table7-gene_annoation_summary.xls', 'w')
print('Sample\tAnnotation in Database\tNo. Of Genes\t%', file = table7)

for sample_name in sample_all:
	NR_num = int(os.popen(f'cat {sample_name}/5_Annotation/1_NR/blastnr_number').readlines()[0].strip())
	print(f'{sample_name}\tNR\t{report_num(NR_num)}\t{report_num(100*NR_num/orf_num[sample_name], 4)}', file = table7)
	
	COG_num = int(os.popen(f'cat {sample_name}/5_Annotation/2_COG/COG_number').readlines()[0].strip())
	print(f'{sample_name}\teggNOG\t{report_num(COG_num)}\t{report_num(100*COG_num/orf_num[sample_name], 4)}', file = table7)
	
	KEGG_num = int(os.popen(f'cat {sample_name}/5_Annotation/3_KEGG/KEGG_number').readlines()[0].strip())
	print(f'{sample_name}\tKEGG\t{report_num(KEGG_num)}\t{report_num(100*KEGG_num/orf_num[sample_name], 4)}', file = table7)
	
	SP_num = int(os.popen(f'cat {sample_name}/5_Annotation/4_SwissProt/SP_num').readlines()[0].strip())
	print(f'{sample_name}\tSwiss-Prot\t{report_num(SP_num)}\t{report_num(100*SP_num/orf_num[sample_name], 4)}', file = table7)
	
	GO_num = int(os.popen(f'cat {sample_name}/5_Annotation/5_GO/GO_number').readlines()[0].strip())
	print(f'{sample_name}\tGO\t{report_num(GO_num)}\t{report_num(100*GO_num/orf_num[sample_name], 4)}', file = table7)

table7.close()
print(f'表7 蛋白编码基因功能注释概述（table7-gene_annoation_summary.xls），统计完毕')

#图2-图5 fastqc质量评估图
os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.qc.png report_stat/figure2-per_base_quality.png')
os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.error.png report_stat/figure3-error.png')
os.system(f'cp {sample_all[0]}/1_RawData/QC/{sample_all[0]}.basecontent.png report_stat/figure4-basecontent.png')

print(f'图2-图4 fastqc质量评估图，处理完毕')

os.system(f'rm -rf report_stat/{sample_all[0]}_PE400_R1_fastqc')

print(f'图2-图5 fastqc质量评估图，处理完毕')

#图6 KEGG统计图
os.system(f'cp {sample_all[0]}/5_Annotation/3_KEGG/KEGG.png report_stat/figure6-KEGG.png')
print(f'图6 KEGG统计图，处理完毕')

#图7 GO注释结果图
os.system(f'cp {sample_all[0]}/5_Annotation/5_GO/GO.png report_stat/figure7-GO.png')
print(f'图7 GO注释结果图，处理完毕')


##生成删除脚本，删除结果中的中间文件（不包含report）
print('\n生成脚本“rm_mv_file.sh”，用于删除中间文件（不包含 report_stat），以及重命名 COG -- eggNOG\n')
rm_sh = open('rm_mv_file.sh', 'w')
print('#删除中间文件', file = rm_sh)
print('#rm -rf report_stat', file = rm_sh)
print('rm */1_RawData/your_output*', file = rm_sh)
print('rm */2_HQData/{list,*.fq}', file = rm_sh)
print('rm */3_Assembly/*Round*.fasta', file = rm_sh)
print('rm -rf */4_FunctionElements/1_gene/gm_temp', file = rm_sh)
print('rm -rf */4_FunctionElements/1_gene/*.fasta', file = rm_sh)
print('rm -rf */4_FunctionElements/2_ncRNA/temp', file = rm_sh)
print('rm */4_FunctionElements/2_ncRNA/error.log', file = rm_sh)
print('rm */4_FunctionElements/2_ncRNA/trna_*', file = rm_sh)
print('rm */5_Annotation/1_NR/blastnr_number', file = rm_sh)
print('rm */5_Annotation/1_NR/*.blastnr_fmt0.out', file = rm_sh)
print('rm */5_Annotation/2_COG/COG_number', file = rm_sh)
print('rm */5_Annotation/2_COG/*.COG_diamond.out', file = rm_sh)
print('rm */5_Annotation/2_COG/*.annotation.xls', file = rm_sh)
print('rm */5_Annotation/3_KEGG/Rplots.pdf', file = rm_sh)
print('rm */5_Annotation/3_KEGG/*.ko', file = rm_sh)
print('rm */5_Annotation/3_KEGG/KEGG_number', file = rm_sh)
print('rm */5_Annotation/3_KEGG/map/getted_map.log', file = rm_sh)
print('rm */5_Annotation/3_KEGG/map/not_get_map.log', file = rm_sh)
print('rm */5_Annotation/3_KEGG/map/kegg_down_map.log', file = rm_sh)
print('rm */5_Annotation/3_KEGG/map/nohup.out', file = rm_sh)
print('rm */5_Annotation/4_SwissProt/SP_num', file = rm_sh)
print('rm */5_Annotation/4_SwissProt/*.swissprot_fmt0.out', file = rm_sh)
print('rm -rf */5_Annotation/5_GO/temp', file = rm_sh)
print('rm */5_Annotation/5_GO/Rplots.pdf', file = rm_sh)
print('rm */5_Annotation/5_GO/GO_number', file = rm_sh)
print('rm */5_Annotation/5_GO/GO_draw.txt', file = rm_sh)
print('rm */5_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF.go_slim.tmp', file = rm_sh)
print('rm */5_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF', file = rm_sh)
print('rm */5_Annotation/5_GO/*.GO_annotation.xls', file = rm_sh)
print('rm */5_Annotation/5_GO/*.annotation.xls', file = rm_sh)
print('rm */5_Annotation/5_GO/*.ec_num', file = rm_sh)
print('rm */5_Annotation/5_GO/*_GO', file = rm_sh)
print('#重命名 COG -- eggNOG', file = rm_sh)
for sample_name in sample_all:
	print(f'mv {sample_name}/5_Annotation/2_COG/{sample_name}.COG_annotations.xls {sample_name}/5_Annotation/2_COG/{sample_name}.eggNOG_annotations.xls', file = rm_sh)
	print(f'mv {sample_name}/5_Annotation/2_COG {sample_name}/5_Annotation/2_eggNOG', file = rm_sh)
	print(f"grep -v 'protein_id' {sample_name}/5_Annotation/5_GO/{sample_name}.go_annotation > {sample_name}/5_Annotation/5_GO/{sample_name}.GO_annotation.xls && rm {sample_name}/5_Annotation/5_GO/{sample_name}.go_annotation", file = rm_sh)

rm_sh.close()
