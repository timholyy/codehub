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
'''
if not os.path.exists(f'1_RawData/{sample_name}.summary'):
	error.append(f'Error：文件 1_RawData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'1_RawData/fastQC/{sample_name}_PE400_R1_fastqc.zip'):
	error.append(f'Error：文件 1_RawData/fastQC/{sample_name}_PE400_R1_fastqc.zip 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'2_HQData/{sample_name}.summary'):
	error.append(f'Error：文件 2_HQData/{sample_name}.summary 不存在 不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'nanopore/{sample_name}.summary') and not os.path.exists('nanopore/nanopore.summary') and not os.path.exists('nanopore/reads.summary'):
	error.append(f'Error：文件nanopore/{sample_name}.summary （或者命名为 nanopore.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'nanopore/reads_length.png'):
	error.append(f'Error：文件 nanopore/reads_length.png 不存在，请检查结果路径/文件的完整性')
'''
for seq_name in seq_all:
	if not os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/3_Assembly/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.xls'):
		warning.append(f'Warning：文件 annotation/{seq_name}/3_Assembly/{seq_name}.xls 不存在，请检查质粒比对结果')
	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/1_gene/{seq_name}.CDS.summary.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/1_gene/{seq_name}.CDS.summary.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3'):
		error.append(f'Error：文件 annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3 不存在，请检查结果路径/文件的完整性')
	elif int(os.popen(f'wc -l annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3').readlines()[0].split()[0]) == 1:
		warning.append(f'Warning：文件 annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.gff3 中无有效结果，请确认是否忘记手动运行 CRISPRs')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt'):
		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt 不存在，请确认是忘记运行前噬菌体预测，还是未鉴定到原噬菌体')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/2_Islandview/{seq_name.replace("_", "")}.png'):
		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/2_Islandview/{seq_name.replace("_", "")}.png 不存在，请确认是忘记运行基因岛预测，还是未检测到基因岛')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/3_VFDB/{seq_name}.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/3_VFDB/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/4_CARD/{seq_name}.stat.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/4_CARD/{seq_name}.stat.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/5_CAZy/CAZy.png'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/5_CAZy/CAZy.png 不存在，请检查结果路径，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/1_Signal/signalp.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/1_Signal/signalp.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number'):
		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/1_NR/blastnr_number'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/1_NR/blastnr_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/COG_number'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/COG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_summary.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/{seq_name}.COG_summary.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/2_COG/COG.png'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/2_COG/COG.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/3_KEGG/map'):
		error.append(f'Error：路径 annotation/{seq_name}/7_Annotation/3_KEGG/map 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/5_GO/GO_number'):
		error.append(f'Error：文件 annotation/{seq_name}/7_Annotation/5_GO/GO_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/7_Annotation/5_GO/GO.png'):
		warning.append(f'Warning：文件 annotation/{seq_name}/7_Annotation/5_GO/GO.png 不存在，请检查结果路径/文件的完整性（注：当出现很小的质粒时，可能确实不会运行出来结果）')
	if not os.path.exists(f'annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png'):
		error.append(f'Error：annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png 不存在，请检查结果路径/文件的完整性')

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
table5 = open('report_stat/table5-genome_summary.xls', 'w')
print(f'Sample\tSeq ID\tSeq Length(bp)\tGC Content(%)\tSeq Type', file = table5)
genome_size = 0

for seq_name in seq_all:
	stat = os.popen(f'cat annotation/{seq_name}/3_Assembly/{seq_name}.summary').readlines()
	seq_size = int(stat[12].split('\t')[1])
	seq_GC = stat[13].split('\t')[1]
	print(f"{sample_name}\t{seq_name}\t{report_num(seq_size)}\t{report_num(seq_GC, 2)}\t{genome_type[seq_name]}", file = table5)
	genome_size += seq_size

table5.close()
print(f'表5 基因组拼装的数据统计（table5-genome_summary.xls），统计完毕')


#表5-2 质粒序列比对
if "plasmid1" in seq_all:
    table5_2 = open('report_stat/table5_2-plasmids_summary.xls', 'w')
    print(f'Sample\tQry_id\tSub_id\tIdentity\tAln_len\tMiss_num\tGap_num\tQry_st\tQry_ed\tSub_st\tSub_ed\tE\tScore', file = table5_2)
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
				    print('\t'.join(ret), file=table5_2)
				    ret = [seq_name]
				    count += 1
				    if count == 5: break
    table5_2.close()
    print(f'表5-2 质粒序列比对的数据统计（table5_2-plasmids_summary.xls），统计完毕')

'''
#表1 测序策略概述
table1 = open('report_stat/table1-sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table1)
print(f'{sample_name}\t--\t-- kb\t{nanopore}\tStandard', file = table1)
print(f"{sample_name}\tPE\t400 bp\tIllumina {illumina.split('_')[0]}\tPaired-end, 2×{illumina.split('_')[1].split('PE')[1]}bp", file = table1)
table1.close()
print(f'表1 测序策略概述（table1-sample.xls），生成成功')

#表2 二代测序数据统计
table2 = open('report_stat/table2-rawdata_summary.xls', 'w')
print('Sample\tLib.Name\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate', file = table2)

raw_reads = {}
line = os.popen(f'cat 1_RawData/{sample_name}.summary').readlines()[1].strip().split('\t')
print(f'{sample_name}\tPE\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4], 2)}\t{report_num(line[5], 2)}\t{report_num(line[6], 2)}', file = table2)
raw_reads[sample_name] = [int(line[1]), int(line[2])]	

table2.close()
print(f'表2 二代测序数据统计（table2-rawdata_summary.xls），统计完毕')

#表3 二代数据过滤统计
table3 = open('report_stat/table3-cleandata_summary.xls', 'w')
print('Sample\tHQ Reads\tHQ Reads %\tHQ Data (bp)\tHQ Data %\tCoverage (×)', file = table3)

hq_msg = os.popen(f'cat 2_HQData/{sample_name}.summary').readlines()[1].strip().split('\t')
hq_reads_rate = 100 * int(hq_msg[1])/raw_reads[sample_name][0]
hq_base_rate = 100 * int(hq_msg[2])/raw_reads[sample_name][1]
coverage = int(hq_msg[2])/genome_size
print(f'{sample_name}\t{report_num(hq_msg[1])}\t{report_num(hq_reads_rate, 2)}\t{report_num(hq_msg[2])}\t{report_num(hq_base_rate, 2)}\t{report_num(coverage, 0)}', file = table3)

table3.close()
print(f'表3 二代数据过滤统计（table3-cleandata_summary.xls），统计完毕')

#表4 三代测序数据序列长度统计
table4 = open('report_stat/table4-nanopore_summary.xls', 'w')
print(f'Sample\t{sample_name}', file = table4)

try:
	stat = open(f'nanopore/{sample_name}.summary', 'r')
except FileNotFoundError:
	try:
		stat = open(f'nanopore/nanopore.summary', 'r')
	except FileNotFoundError:
		stat = open(f'nanopore/nanopore.summary', 'r')

stat.readline()
table4_stat = []
for i in range(0, 14):
	table4_stat.append(stat.readline().strip().split('\t')[1])
stat.close()

print(f'Total sequence number\t{report_num(table4_stat[2])}', file = table4)
print(f'Total sequence length (bp)\t{report_num(table4_stat[11])}', file = table4)
print(f'Longest (bp)\t{report_num(table4_stat[1])}', file = table4)
print(f'Shortest (bp)\t{report_num(table4_stat[0])}', file = table4)
print(f'N20 (bp)\t{report_num(table4_stat[3])}', file = table4)
print(f'N50 (bp)\t{report_num(table4_stat[5])}', file = table4)
print(f'N90 (bp)\t{report_num(table4_stat[7])}', file = table4)
print(f'N number\t{report_num(table4_stat[9])}', file = table4)
print(f'N rate\t{report_num(table4_stat[10], 5)}', file = table4)
print(f'GC content %\t{report_num(table4_stat[12], 2)}', file = table4)

table4.close()
print(f'表4 三代测序数据序列长度统计（table4-nanopore_summary.xls），统计完毕')
'''
#表6 开放阅读框预测的数据统计
table6 = open('report_stat/table6-gene_summary.xls', 'w')
print('Seq ID\tProperty\tValue', file = table6)
orf_num = {}

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/4_FunctionElements/1_gene/{seq_name}.CDS.summary.xls', 'r')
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
			print(f'{seq_name}\t{formated_line.strip()}', file = table6)
			orf_num[seq_name] = int(line.strip().split('\t')[1])
		elif i > 9 and i <= 18:
			print(f'{seq_name}\t{formated_line.strip()}', file = table6)
	stat.close()

table6.close()
print(f'表6 开放阅读框预测的数据统计（table6-gene_summary.xls），统计完毕')

#表7 非编码RNA预测的数据统计
table7 = open('report_stat/table7-ncRNA_summary.xls', 'w')
print('Seq ID\tType\tCopy Number\tAvg. length (bp)\tTotal length (bp)\tpercent of genome (%)', file = table7)

for seq_name in seq_all:
	os.system(f"cat annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary | grep -v '#'> report_stat/table7")
	stat = open('report_stat/table7', 'r')
	for line in stat:
		line = line.strip().split('\t')
		print(f'{seq_name}\t{line[0]}\t{line[1]}\t{report_num(line[2], 0)}\t{report_num(line[3])}\t{report_num(line[4])}', file = table7)
	stat.close()
	os.system('rm report_stat/table7')

table7.close()
print(f'表7 非编码RNA预测的数据统计（table7-ncRNA_summary.xls），统计完毕')

#表8 CRISPRs预测结果统计
table8 = open('report_stat/table8-CRISPRs_summary.xls', 'w')
print('[CRISPRs统计]', file = word_summary)
print('Sample\tSeq ID\tStart\tEnd\tNumber of Spacer\tLength (bp)', file = table8)
seq_num = 0
CRISPRs_num = {}

for seq_name in seq_all:
        stat = open(f'annotation/{seq_name}/4_FunctionElements/3_CRISPRs/{seq_name}.CRISPRs.stat.xls', 'r')
        CRISPRs_num[seq_name] = 0
        for line in stat:
                if line[0:5] != 'SeqID':
                        seq_num += 1
                        CRISPRs_num[seq_name] += 1
                        line = line.strip().split('\t')
                        print(f'{sample_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4])}', file = table8)
#table8.close()
if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-', file = table8)
print(f'本次在样品 {sample_name} 中共预测到 {seq_num} 条 CRISPRs 结构', file = word_summary)
print(f'表8 CRISPRs预测结果统计（table8-CRISPRs_summary.xls），统计完毕')
table8.close()

# 表8-2 重复序列预测
table8_2 = open(r'report_stat/table8_2-repeats_summary.xls', 'w')
print('\t'.join('Sample,SINEs,LINEs,LTR,DNA_elements,Unclassified,Small_RNA,Satellites, \
Simple_repeats,Low_complexity'.split(',')), file=table8_2)

for seq_name in seq_all:
    if os.path.exists(f'annotation/{seq_name}/4_FunctionElements/4_Repeats/result_file/RepeatMasker/chr.fasta.tbl'):
        with open(f'annotation/{seq_name}/4_FunctionElements/4_Repeats/result_file/RepeatMasker/chr.fasta.tbl') as fh:
            ret = [seq_name]
            for line in fh:
                line = line.strip()
                if line.startswith(('SINEs', 'LINEs', 'LTR elements',
                                    'Unclassified', 'Small RNA', 'Satellites',
                                    'Simple repeats', 'Low complexity')):
                    ret.append(re.split(r'\s+', line.split(':')[1])[1])
                elif line.startswith('DNA transposons'):
                    ret.append(re.split(r'\s+', line)[2])
            print('\t'.join(ret), file=table8_2)

table8_2.close()
print(f'表8 重复序列预测（table8_2-repeats_summary.xls），统计完毕')


#表9 原噬菌体预测结果概述
table9 = open('report_stat/table9-prophage_summary.xls', 'w')
print('\t'.join('Seq ID, prophage ID, start, stop, start of attL, \
          end of attL, start of attR, end of attR'.split(',')), file=table9)
print('\n[原噬菌体统计]', file=word_summary)
total_seq_num = 0

for seq_name in seq_all:
    seq_num = 0
    if os.path.exists(f'annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt'):
        stat = open(f'annotation/{seq_name}/5_SubSystem/1_prophage/{seq_name}.report.txt', 'r')
        for line in stat:
            if line.startswith('pp'):
                seq_num += 1
                total_seq_num += 1
                line = line.split('\t')
                print(f'**DEBUG:\n{line}')
                print(f'{seq_name}\t{line[0]}\t{report_num(line[3])}\t{report_num(line[4])}' +
                      f'\t{report_num(line[5])}\t{report_num(line[6])}\t{report_num(line[7])}' +
                      f'\t{report_num(line[8])}', file=table9)
        stat.close()
        print(f'{seq_name} 序列预测到 {seq_num} 个原噬菌体 ', file=word_summary)
    else:
        print(f'{seq_name} 序列预测到 0 个原噬菌体', file=word_summary)

if total_seq_num == 0:
    print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file=table9)

table9.close()
print(f'表9 原噬菌体预测结果概述（report_stat/table9-prophage_summary.xls），统计完毕')


#表10 毒力因子结果统计
table10 = open('report_stat/table10-VFDB_summary.xls', 'w')
print('VFDB ID\tORF name\tVFDB name', file = table10)
seq_num = 0

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/3_VFDB/{seq_name}.summary', 'r')
	for line in stat:
		if line[0:7] != 'VFDB ID':
			seq_num += 1
			print(line.strip(), file = table10)
			if seq_num > 10:
				break
	stat.close()

if seq_num == 0:
	print(f'-\t-\t-', file = table10)

table10.close()
print(f'表10 毒力因子结果统计（report_stat/table10-VFDB_summary.xls），统计完毕')

#表11 抗生素抗性分析结果统计
table11 = open('report_stat/table11-CARD_summary.xls', 'w')
print('Seq ID\tProperty\tNumber of Genes\tPercentage (%)', file = table11)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/4_CARD/{seq_name}.stat.xls', 'r')
	for line in stat:
		if line[0:8] != 'Property':
			line = line.strip().split('\t')
			line[1] = line[1] if line[1] else 0
			print(f'{seq_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2], 3)}', file = table11)
	stat.close()

table11.close()
print(f'表11 抗生素抗性分析结果统计（table11-CARD_summary.xls），统计完毕')

#表12 CAZy分析结果统计
table12 = open('report_stat/table12-CAZy_summary.xls', 'w')
print('Seq ID\tProperty\tNumber of ORF\tPercentage (%)', file = table12)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls', 'r')
	for line in stat:
		if line[0:5] != 'Class':
			line = line.strip().split('\t')
			print(f'{seq_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(int(line[1])/orf_num[seq_name])}', file = table12)
	stat.close()

table12.close()
print(f'表12 CAZy分析结果统计（table12-CAZy_summary.xls），统计完毕')

#表13 信号肽预测结果统计
table13 = open('report_stat/table13-signalp.xls', 'w')
print('ORF name\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table13)
print('\n[信号肽统计]', file = word_summary)
seq_num = 0

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/6_SubcellularLocations/1_Signal/signalp.xls', 'r')
	for line in stat:
		if line[0:5] != '#name':
			seq_num += 1
			#if seq_num <= 10 and line[0:3] == 'chr':
			if seq_num <= 10:
				line = line.strip().split('\t')
				print(f'{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table13)
			else:
				break
	stat.close()
	signal_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/1_Signal/signal_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {signal_num} 条蛋白编码基因中存在信号肽序列，占总蛋白编码基因数量的 {report_num(100*signal_num/orf_num[seq_name], 2)}%', file = word_summary)

if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file = table13)

table13.close()
print(f'表13 信号肽预测结果统计（table13-signalp.xls），统计完毕')

#跨膜螺旋统计
print('\n[跨膜螺旋统计]', file = word_summary)

for seq_name in seq_all:
	tmhmm_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {tmhmm_num} 个蛋白编码基因中存在至少一个及以上的跨膜螺旋区域，占总蛋白编码基因数量的 {report_num(100*tmhmm_num/orf_num[seq_name], 2)}%', file = word_summary)

print(f'跨膜螺旋预测结果统计，统计完毕')

#表14 分泌蛋白预测结果统计
table14 = open('report_stat/table14-secretory_protein.xls', 'w')
print('ORF name\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table14)
print('\n[分泌蛋白统计]', file = word_summary)
seq_num = 0

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls', 'r')
	for line in stat:
		if line[0:5] != '#name':
			seq_num += 1
			#if seq_num <= 10 and line[0:3] == 'chr':
			if seq_num <= 10:
				line = line.strip().split('\t')
				print(f'{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table14)
			else:
				break
	stat.close()
	secretory_protein_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretoryprotein_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {secretory_protein_num} 条蛋白编码基因中存在分泌蛋白序列，占总蛋白编码基因数量的 {report_num(100*secretory_protein_num/orf_num[seq_name], 2)}%', file = word_summary)

if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file = table14)

table14.close()
print(f'表14 分泌蛋白预测结果统计（table14-secretory_protein.xls），统计完毕')

word_summary.close()

#表15 蛋白编码基因功能注释概述
table15 = open('report_stat/table15-gene_annoation_summary.xls', 'w')
print('Seq ID\tAnnotation in Database\tNo. Of Genes\t%', file = table15)

for seq_name in seq_all:
	NR_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/1_NR/blastnr_number').readlines()[0].strip())
	print(f'{seq_name}\tNR\t{report_num(NR_num)}\t{report_num(100*NR_num/orf_num[seq_name], 4)}', file = table15)
	
	COG_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/2_COG/COG_number').readlines()[0].strip())
	print(f'{seq_name}\teggNOG\t{report_num(COG_num)}\t{report_num(100*COG_num/orf_num[seq_name], 4)}', file = table15)
	
	KEGG_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number').readlines()[0].strip())
	print(f'{seq_name}\tKEGG\t{report_num(KEGG_num)}\t{report_num(100*KEGG_num/orf_num[seq_name], 4)}', file = table15)
	
	SP_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num').readlines()[0].strip())
	print(f'{seq_name}\tSwiss-Prot\t{report_num(SP_num)}\t{report_num(100*SP_num/orf_num[seq_name], 4)}', file = table15)
	
	GO_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/5_GO/GO_number').readlines()[0].strip())
	print(f'{seq_name}\tGO\t{report_num(GO_num)}\t{report_num(100*GO_num/orf_num[seq_name], 4)}', file = table15)

table15.close()
print(f'表15 蛋白编码基因功能注释概述（table15-gene_annoation_summary.xls），统计完毕')

#表16 eggNOG（COG）分类注释结果统计
table16 = open('report_stat/table16-eggNOG_summary.xls', 'w')
print('COG categories\tcategories function\tORF number\t%', file = table16)

stat = open(f'annotation/{seq_all[0]}/7_Annotation/2_COG/{seq_all[0]}.COG_summary.xls', 'r')
stat.readline()
COG_num = 0

for i in range(0, 25):
	line = stat.readline().strip().split('\t')
	print(f'{line[0]}\t{line[1]}\t{report_num(line[2])}\t{report_num(100*int(line[2])/orf_num[seq_all[0]], 4)}', file = table16)
	COG_num += int(line[2])

print(f'-\tNot in eggNOG\t{orf_num[seq_all[0]] - COG_num}\t{report_num(100*(orf_num[seq_all[0]] - COG_num)/orf_num[seq_all[0]], 4)}', file = table16)
stat.close()

table16.close()
print(f'表16 eggNOG（COG）分类注释结果统计（table16-eggNOG_summary.xls），统计完毕')



#图2-图5 fastqc质量评估图
os.system(f'unzip -q 1_RawData/fastQC/{sample_name}_PE400_R1_fastqc.zip -d report_stat/')
os.system(f'mv report_stat/{sample_name}_PE400_R1_fastqc/Images/per_base_quality.png report_stat/figure2-per_base_quality.png')
os.system(f'mv report_stat/{sample_name}_PE400_R1_fastqc/Images/per_base_sequence_content.png report_stat/figure3-per_base_sequence_content.png')
os.system(f'mv report_stat/{sample_name}_PE400_R1_fastqc/Images/per_sequence_gc_content.png report_stat/figure4-per_sequence_gc_content.png')
os.system(f'mv report_stat/{sample_name}_PE400_R1_fastqc/Images/per_sequence_quality.png report_stat/figure5-per_sequence_quality.png')
os.system(f'rm -rf report_stat/{sample_name}_PE400_R1_fastqc')
print(f'图2-图5 fastqc质量评估图，处理完毕')

#图6 三代测序数据序列长度分布图
os.system(f'cp nanopore/reads_length.png report_stat/figure6-nanopore_reads_length.png')
print(f'图6 三代测序数据序列长度分布图，处理完毕')

#图7 基因岛预测圈图
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/2_Islandview/{seq_all[0].replace("_", "")}.png report_stat/figure7-islandview.png')
print(f'图7 基因岛预测圈图，处理完毕')

#图8 CAZy功能分类图
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/5_CAZy/CAZy.png report_stat/figure8-CAZy.png')
print(f'图8 CAZy功能分类图，处理完毕')

#图9 信号肽示例图
os.system(f'cp /PERSONALBIO/work/genome/g00/ReportDemo/BacCompleteGenome_pb/src/image/signalp_example.png report_stat/figure9-signalp_example.png')

#图10 eggNOG注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/2_COG/COG.png report_stat/figure10-eggNOG.png')
print(f'图10 eggNOG注释结果图，处理完毕')

#图11、图12 KEGG注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/3_KEGG/KEGG.png report_stat/figure11-KEGG.png')
print(f'图11 KEGG注释结果图，处理完毕')

os.system(f'cp annotation/{seq_all[0]}/7_Annotation/3_KEGG/map/ko00190_Oxidative_phosphorylation*.png report_stat/figure12-KEGG_pathway.png')
print(f'图12 KEGG pathway 结果图，处理完毕')

#图13 GO注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/5_GO/GO.png report_stat/figure13-GO.png')
print(f'图13 GO注释结果图，处理完毕')


#图 TCDB, PHI
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/6_TCDB/tcdb.png report_stat/figure13_2-TCDB.png')
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/8_PHI/phi.png report_stat/figure13_3-PHI.png')
print(f'图13-2，图13-3 TCDB和PHI注释图，处理完毕')


#图14 基因组圈图
if len(seq_all) == 1:
	os.system(f'cp annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png report_stat/figure14-{seq_name}_circle.png')
elif len(seq_all) > 1:
	os.system(f'mkdir -p report_stat/figure14-genome_cgview')
	for seq_name in seq_all:
		os.system(f'cp annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png report_stat/figure14-genome_cgview/{seq_name}_circle.png')

print(f'图14 基因岛预测圈图，处理完毕') 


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
print('rm -rf annotation/*/5_SubSystem/1_prophage/*.phages', file = rm_sh)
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

os.system('cat report_stat/table5-genome_summary.xls report_stat/table0 report_stat/table6-gene_summary.xls report_stat/table0 report_stat/table7-ncRNA_summary.xls report_stat/table0 report_stat/table8-CRISPRs_summary.xls report_stat/table0 report_stat/table9-prophage_summary.xls report_stat/table0 report_stat/table10-VFDB_summary.xls report_stat/table0 report_stat/table11-CARD_summary.xls report_stat/table0 report_stat/table12-CAZy_summary.xls report_stat/table0 report_stat/table13-signalp.xls report_stat/table0 report_stat/table14-secretory_protein.xls report_stat/table0 report_stat/table15-gene_annoation_summary.xls report_stat/table0 report_stat/table16-eggNOG_summary.xls > report_stat/table0-all_summary.xls')
os.system('rm report_stat/table0')
