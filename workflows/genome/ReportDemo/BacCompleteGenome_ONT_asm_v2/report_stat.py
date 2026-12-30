#!/PERSONALBIO/Work/Mg/Mg03/software/miniconda3/bin/python3.7
# -*- coding: utf-8 -*-

import os,sys,re

if len(sys.argv) == 0 or len(sys.argv) == 1 or sys.argv[0] in ['-h', '--help'] or sys.argv[1] in ['-h', '--help']:
	print('\n用于统计结果文件，在与 1_RawData/2_HQData/pacbio/annotation 同级的目录下运行\npython3 report_stat.py project.txt\n一个测试路径\n/PERSONALBIO/Work/Mg/Mg03/script/Mg_denovo2+3/web_report_test/test_Btno\n')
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

#获取全部chr/plasmid名称
seq_all = []
files_all = os.listdir('annotation')
for files in files_all:
    seq_all.append(files)
#	if 'chr' in files or 'plasmid' in files:
#		seq_all.append(files)

seq_all.sort()
print(f'\n发现序列 {seq_all}')

#读取配置文件
project = open(sys.argv[1], 'r')

for line in project:
	line = line.strip()
	if line and line[0] != '#':
		var_name = line.split('=')[0].strip()
		var_value = line.split('=')[1].strip()
		exec(var_name + " = var_value")

project.close()

#确定chr/plasmid的环形/线性
genome_type = {}
linear = linear.split('|')

for seq_name in seq_all:
	genome_type[seq_name] = 'linear' if seq_name in linear else 'circular'

##检查文件
print('\n检查文件并整合统计结果，若 Error/Warning 请到相应路经检查！')
error = []
warning = []

if not os.path.exists(f'1_RawData/{sample_name}.summary'):
	error.append(f'Error：文件 1_RawData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'1_RawData/QC/{sample_name}.basecontent.png'):
	error.append(f'Error：文件 1_RawData/QC/{sample_name}.basecontent.png 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'2_HQData/{sample_name}.summary'):
	error.append(f'Error：文件 2_HQData/{sample_name}.summary 不存在 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'nanopore/{sample_name}.summary') and not os.path.exists('nanopore/nanopore.summary') and not os.path.exists('nanopore/reads.summary'):
	error.append(f'Error：文件nanopore/{sample_name}.summary （或者命名为 nanopore.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'nanopore/reads_length.png'):
	error.append(f'Error：文件 nanopore/reads_length.png 不存在，请检查结果路径/文件的完整性')

for seq_name in seq_all:
	if not os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/3_Assembly/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/1_gene/{seq_name}.CDS.summary.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/1_gene/{seq_name}.CDS.summary.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary'):
#		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary'):
#		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary'):
#		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3'):
#		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3 不存在，请检查结果路径/文件的完整性')
#	elif int(os.popen(f'wc -l annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3').readlines()[0].split()[0]) == 1:
#		warning.append(f'Warning：文件 annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3 中无有效结果，请确认是否忘记手动运行 CRISPRs')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt'):
#		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt 不存在，请确认是忘记运行前噬菌体预测，还是未鉴定到原噬菌体')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/2_Islandview/{seq_name.replace("_", "")}.png'):
#		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/2_Islandview/{seq_name.replace("_", "")}.png 不存在，请确认是忘记运行基因岛预测，还是未检测到基因岛')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/3_VFDB/{seq_name}.summary'):
#		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/3_VFDB/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/4_CARD/{seq_name}.stat.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/4_CARD/{seq_name}.stat.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/5_CAZy/CAZy.png'):
#		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/5_CAZy/CAZy.png 不存在，请检查结果路径，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/1_Signal/signalp.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/1_Signal/signalp.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number'):
#		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/1_NR/blastnr_number'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/1_NR/blastnr_number 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/COG_number'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/COG_number 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_summary.xls'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_summary.xls 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/COG.png'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/COG.png 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/3_KEGG/map'):
#		error.append(f'Error：路径 annotation/{seq_name}/7_Annotation/3_KEGG/map 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/5_GO/GO_number'):
#		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/5_GO/GO_number 不存在，请检查结果路径/文件的完整性')
#	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/5_GO/GO.png'):
#		warning.append(f'Warning：文件 annotation/{seq_name}/7_Annotation/5_GO/GO.png 不存在，请检查结果路径/文件的完整性（注：当出现很小的质粒时，可能确实不会运行出来结果）')
#	if not os.path.exists(f'annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png'):
#		error.append(f'Error：annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png 不存在，请检查结果路径/文件的完整性')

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
word_summary = open('report_stat/word-summary.txt', 'w')

#表5 基因组拼装的数据统计
table_genome_summary = open('report_stat/table_genome_summary.xls', 'w')
print(f'Sample\tSeq ID\tSeq Length(bp)\tGC Content(%)\tSeq Type', file = table_genome_summary)
genome_size = 0

for seq_name in seq_all:
	stat = os.popen(f'cat annotation/{seq_name}/3_Assembly/{seq_name}.summary').readlines()
	seq_size = int(stat[12].split('\t')[1])
	seq_GC = stat[13].split('\t')[1]
	print(f"{sample_name}\t{seq_name}\t{report_num(seq_size)}\t{report_num(seq_GC, 2)}\t{genome_type[seq_name]}", file = table_genome_summary)
	genome_size += seq_size

table_genome_summary.close()
print(f'基因组拼装的数据统计（table_genome_summary.xls），统计完毕')


#表1 测序策略概述
table_sample = open('report_stat/table_sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table_sample)
print(f'{sample_name}\t--\t-- kb\t{nanopore}\tStandard', file = table_sample)
print(f"{sample_name}\tPE\t400 bp\tIllumina {illumina.split('_')[0]}\tPaired-end, 2×{illumina.split('_')[1].split('PE')[1]}bp", file = table_sample)
table_sample.close()
print(f'表1 测序策略概述（table-sample.xls），生成成功')

#表2 二代测序数据统计
table_rawdata_summary = open('report_stat/table_rawdata_summary.xls', 'w')
print('Sample\tLib.Name\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate', file = table_rawdata_summary)

raw_reads = {}
line = os.popen(f'cat 1_RawData/{sample_name}.summary').readlines()[1].strip().split('\t')
print(f'{sample_name}\tPE\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4], 2)}\t{report_num(line[5], 2)}\t{report_num(line[6], 2)}', file = table_rawdata_summary)
raw_reads[sample_name] = [int(line[1]), int(line[2])]	

table_rawdata_summary.close()
print(f'表2 二代测序数据统计（table_rawdata_summary.xls），统计完毕')

#表3 二代数据过滤统计
table_cleandata_summary = open('report_stat/table_cleandata_summary.xls', 'w')
print('Sample\tHQ Reads\tHQ Reads %\tHQ Data (bp)\tHQ Data %\tCoverage (×)', file = table_cleandata_summary)

hq_msg = os.popen(f'cat 2_HQData/{sample_name}.summary').readlines()[1].strip().split('\t')
hq_reads_rate = 100 * int(hq_msg[1])/raw_reads[sample_name][0]
hq_base_rate = 100 * int(hq_msg[2])/raw_reads[sample_name][1]
coverage = int(hq_msg[2])/genome_size
print(f'{sample_name}\t{report_num(hq_msg[1])}\t{report_num(hq_reads_rate, 2)}\t{report_num(hq_msg[2])}\t{report_num(hq_base_rate, 2)}\t{report_num(coverage, 0)}', file = table_cleandata_summary)

table_cleandata_summary.close()
print(f'表3 二代数据过滤统计（table_cleandata_summary.xls），统计完毕')

#survey
table_survey = open('report_stat/table_survey.xls', 'w')
print('Sample\tproperty\tValue', file = table_survey)
stat = open(f'survey/kmer_summary.xls', 'r')
for line in stat:
	line = line.strip().split('\t')
	if line[0] != 'property'  and line[0] != '':
		print(f"{sample_name}\t{line[0]}\t{line[1]}", file = table_survey)

table_survey.close()

print(f'表1（table_survey.xls），生成成功')


#os.system(f'cat 3_Survey/kmer_summary.xls |awk '{print "{sample_name}\t"$0}' >report_stat/table_survey.xls ')


#表4 三代测序数据序列长度统计
table_nanopore_summary = open('report_stat/table_nanopore_summary.xls', 'w')
print(f'Sample\t{sample_name}', file = table_nanopore_summary)

try:
	stat = open(f'nanopore/{sample_name}.summary', 'r')
except FileNotFoundError:
	try:
		stat = open(f'nanopore/nanopore.summary', 'r')
	except FileNotFoundError:
		stat = open(f'nanopore/nanopore.summary', 'r')

stat.readline()
table_nanopore_summary_stat = []
for i in range(0, 14):
	table_nanopore_summary_stat.append(stat.readline().strip().split('\t')[1])
stat.close()

print(f'Total sequence number\t{report_num(table_nanopore_summary_stat[2])}', file = table_nanopore_summary)
print(f'Total sequence length (bp)\t{report_num(table_nanopore_summary_stat[11])}', file = table_nanopore_summary)
print(f'Longest (bp)\t{report_num(table_nanopore_summary_stat[1])}', file = table_nanopore_summary)
print(f'Shortest (bp)\t{report_num(table_nanopore_summary_stat[0])}', file = table_nanopore_summary)
print(f'N20 (bp)\t{report_num(table_nanopore_summary_stat[3])}', file = table_nanopore_summary)
print(f'N50 (bp)\t{report_num(table_nanopore_summary_stat[5])}', file = table_nanopore_summary)
print(f'N90 (bp)\t{report_num(table_nanopore_summary_stat[7])}', file = table_nanopore_summary)
print(f'N number\t{report_num(table_nanopore_summary_stat[9])}', file = table_nanopore_summary)
print(f'N rate\t{report_num(table_nanopore_summary_stat[10], 5)}', file = table_nanopore_summary)
print(f'GC content %\t{report_num(table_nanopore_summary_stat[12], 2)}', file = table_nanopore_summary)

table_nanopore_summary.close()
print(f'表4 三代测序数据序列长度统计（table_nanopore_summary-nanopore_summary.xls），统计完毕')



#表5-2 质粒序列比对
if "plasmid1" in seq_all:
    table_plasmids_summary = open('report_stat/table_plasmids_summary.xls', 'w')
    print(f'Seq ID\tQry_id\tSub_id\tIdentity\tAln_len\tMiss_num\tGap_num\tQry_st\tQry_ed\tSub_st\tSub_ed\tE\tScore', file = table_plasmids_summary)
    for seq_name in seq_all:
            if ('plasmid' in seq_name) and (os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.xls')):
                    with open(f'annotation/{seq_name}/3_Assembly/{seq_name}.xls') as fh:
                            ret = [seq_name]
                            count = 0
                            for line in fh:
                                    #print('**DEBUG:\n{}'.format(line))
                                    if line.startswith('query_identifiers'): continue
                                    line = line.strip().split('\t')
                                    ret.extend(line)
                                    print('\t'.join(ret), file=table_plasmids_summary)
                                    ret = [seq_name]
                                    count += 1
                                    if count == 5: break
    table_plasmids_summary.close()
    print(f'表5-2 质粒序列比对的数据统计（table-plasmids_summary.xls），统计完毕')



word_summary.close()

#图2-图5 fastqc质量评估图

os.system(f'cp 1_RawData/QC/{sample_name}.qc.png report_stat/figure-per_base_quality.png')
os.system(f'cp 1_RawData/QC/{sample_name}.error.png report_stat/figure-error.png')
os.system(f'cp 1_RawData/QC/{sample_name}.basecontent.png report_stat/figure-basecontent.png')

print(f'图 qc质量评估图，处理完毕')

#survey图
os.system(f'cp survey/linear_plot.png report_stat/figure-survey_plot.png')

#图6 三代测序数据序列长度分布图
os.system(f'cp nanopore/reads_length.png report_stat/figure-nanopore_reads_length.png')
print(f'图 三代测序数据序列长度分布图，处理完毕')
#depthgc

os.system(f'cp spades/blast/*depth_GC.png report_stat/figure-depth_gc.png')
os.system(f'cp spades/blast/*depth_GC.png 2_HQData/{seq_all[0]}.depth_GC.png')
#基因长度分布图
os.system(f'cp annotation/{seq_all[0]}/4_FunctionElements/1_gene/{seq_all[0]}.genelength.png report_stat/figure-genelength.png')

##生成删除脚本，删除结果中的中间文件（不包含report）
print('\n生成脚本“rm_mv_file.sh”，用于删除中间文件（不包含 report_stat），以及重命名 COG -- eggNOG\n')
rm_sh = open('rm_mv_file.sh', 'w')
print('#删除中间文件', file = rm_sh)
print('#rm -rf report_stat', file = rm_sh)
print('rm 1_RawData/your_output*', file = rm_sh)
print('rm 2_HQData/list', file = rm_sh)
print('rm -rf annotation/*/anno-*.[eo][0-9]*', file = rm_sh)
print('rm -rf annotation/*/4_FunctionElements/1_gene/gm_temp', file = rm_sh)
print('rm -rf annotation/*/4_FunctionElements/2_ncRNA/temp', file = rm_sh)
print('rm annotation/*/4_FunctionElements/2_ncRNA/trna_*', file = rm_sh)
print('rm annotation/*/4_FunctionElements/2_ncRNA/error.log*', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/finder', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/table', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/url_view-source', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/nohup.out', file = rm_sh)

print('rm -rf annotation/*/4_FunctionElements/4_Repeats/temp', file = rm_sh)
print('rm annotation/*/4_FunctionElements/4_Repeats/chr.fasta.maske*', file = rm_sh)
print('rm annotation/*/5_SubSystem/1_prophage/*.phages', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/url_address', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/*.fasta', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/*.gbf', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/*.gff*', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/*.tbl', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_Islandview/*.sqn', file = rm_sh)
print('rm annotation/*/5_SubSystem/3_VFDB/blastp.out', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_CARD/*.detail', file = rm_sh)
print('rm annotation/*/5_SubSystem/5_CAZy/cazy_draw', file = rm_sh)
print('rm annotation/*/5_SubSystem/5_CAZy/Rplots.pdf', file = rm_sh)
print('rm annotation/*/5_SubSystem/5_CAZy/*.cazy.family.stat.xls', file = rm_sh)
print('rm annotation/*/5_SubSystem/5_CAZy/*.out', file = rm_sh)
print('rm annotation/*/5_SubSystem/5_CAZy/cazy_draw', file = rm_sh)
print('rm -rf annotation/*/6_SubcellularLocations/1_Signal/tmp', file = rm_sh)
print('rm annotation/*/6_SubcellularLocations/1_Signal/signal_*', file = rm_sh)
print('rm -rf annotation/*/6_SubcellularLocations/2_Tmhmm/TMHMM_*', file = rm_sh)
print('rm annotation/*/6_SubcellularLocations/2_Tmhmm/tmhmm_raw.txt', file = rm_sh)
print('rm annotation/*/6_SubcellularLocations/2_Tmhmm/tmhmm_number', file = rm_sh)
print('rm annotation/*/6_SubcellularLocations/3_Secretory_Protein/secretoryprotein_number', file = rm_sh)
print('rm annotation/*/7_Annotation/1_NR/blastnr_number', file = rm_sh)
print('rm annotation/*/7_Annotation/1_NR/*.blastnr_fmt0.out', file = rm_sh)
print('rm annotation/*/7_Annotation/2_COG/Rplots.pdf', file = rm_sh)
print('rm annotation/*/7_Annotation/2_COG/COG_draw', file = rm_sh)
print('rm annotation/*/7_Annotation/2_COG/COG_number', file = rm_sh)
print('rm annotation/*/7_Annotation/2_COG/*.COG_diamond.out', file = rm_sh)
print('rm annotation/*/7_Annotation/2_COG/*.annotation.xls', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/Rplots.pdf', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/*.ko', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/KEGG_number', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/map/kegg.download.sh', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/map/getted_map.log', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/map/not_get_map.log', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/map/kegg_down_map.log', file = rm_sh)
print('rm annotation/*/7_Annotation/3_KEGG/map/nohup.out', file = rm_sh)
print('rm annotation/*/7_Annotation/4_SwissProt/SP_num', file = rm_sh)
print('rm annotation/*/7_Annotation/4_SwissProt/*.swissprot_fmt0.out', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/Rplots.pdf', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/GO_number', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/GO_draw.txt', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF.go_slim.tmp', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/*.go_annotation', file = rm_sh)
print('rm annotation/*/7_Annotation/5_GO/*.ec_num', file = rm_sh)
print('rm annotation/*/7_Annotation/6_TCDB/*.fmt0.out', file = rm_sh)
print('rm annotation/*/7_Annotation/6_TCDB/tcdb_number', file = rm_sh)
print('rm annotation/*/7_Annotation/7_Pfam/pfam_number', file = rm_sh)
print('rm annotation/*/7_Annotation/8_PHI/*.fmt0.out', file = rm_sh)
print('rm annotation/*/7_Annotation/8_PHI/phi_number', file = rm_sh)
print('rm annotation/*/8_GenomicGraph/circle_cog.txt', file = rm_sh)

print('#重命名 COG -- eggNOG', file = rm_sh)
for seq_name in seq_all:
	print(f'mv annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_annotations.xls annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.eggNOG_annotations.xls', file = rm_sh)
	print(f'mv annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_summary.xls annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.eggNOG_summary.xls', file = rm_sh)
	print(f'mv annotation/{seq_name}/7_Annotation/2_COG/COG.pdf annotation/{seq_name}/7_Annotation/2_COG/eggNOG.pdf', file = rm_sh)
	print(f'mv annotation/{seq_name}/7_Annotation/2_COG/COG.png annotation/{seq_name}/7_Annotation/2_COG/eggNOG.png', file = rm_sh)
	print(f'mv annotation/{seq_name}/7_Annotation/2_COG annotation/{seq_name}/7_Annotation/2_eggNOG', file = rm_sh)

rm_sh.close()

##所有表格的合并结果，便于在一起观察，填写手动报告
print('所有表格的合并结果，便于在一起观察，填写手动报告，见 report_stat/table0-all_summary.xls\n')
table0 = open('report_stat/table0', 'w')
print('', file = table0)
table0.close()

os.system('cat report_stat/table1-sample.xls report_stat/table0 report_stat/table2-rawdata_summary.xls report_stat/table0 report_stat/table3-cleandata_summary.xls report_stat/table0 report_stat/table4-nanopore_summary.xls report_stat/table0 report_stat/table5-genome_summary.xls > report_stat/table0-all_summary.xls')
os.system('rm report_stat/table0')
