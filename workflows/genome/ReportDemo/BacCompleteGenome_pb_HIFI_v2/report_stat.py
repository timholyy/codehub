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
if not os.path.exists(f'pacbio/{sample_name}.summary') and not os.path.exists('pacbio/pacbio.summary') and not os.path.exists('pacbio/reads.summary'):
	error.append(f'Error：文件 pacbio/{sample_name}.summary （或者命名为 pacbio.summary、reads.summary 也能识别）不存在，请检查结果路径/文件的完整性')
if not os.path.exists(f'pacbio/reads_length.png'):
	error.append(f'Error：文件 pacbio/reads_length.png 不存在，请检查结果路径/文件的完整性')

for seq_name in seq_all:
	if not os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/3_Assembly/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/3_Assembly/{seq_name}.xls'):
		warning.append(f'Warning：文件 annotation/{seq_name}/3_Assembly/{seq_name}.xls不存在，请检查质粒比对结果')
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
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/3_prophage/{seq_name}.report.txt'):
		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/3_prophage/{seq_name}.report.txt 不存在，请确认是忘记运行前噬菌体预测，还是未鉴定到原噬菌体')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/4_Islandview/{seq_name.replace("_", "")}.png'):
		warning.append(f'Warning：文件 annotation/{seq_name}/5_SubSystem/4_Islandview/{seq_name.replace("_", "")}.png 不存在，请确认是忘记运行基因岛预测，还是未检测到基因岛')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/1_VFDB/{seq_name}.summary'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/1_VFDB/{seq_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'annotation/{seq_name}/5_SubSystem/2_CARD/{seq_name}.stat.xls'):
		error.append(f'Error：文件 annotation/{seq_name}/5_SubSystem/2_CARD/{seq_name}.stat.xls 不存在，请检查结果路径/文件的完整性')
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
print(f'表5 基因组拼装的数据统计（table_genome_summary.xls），统计完毕')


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
    print(f'表5-2 质粒序列比对的数据统计（table_plasmids_summary.xls），统计完毕')


#表1 测序策略概述
table_sample = open('report_stat/table_sample.xls', 'w')
print('Sample\tLib. Name\tLib. Insert Size\tSequencing platform\tSequencing Mode', file = table_sample)
print(f'{sample_name}\tS10K\t10 kb\tPacBio {pacbio}\tStandard', file = table_sample)
print(f"{sample_name}\tPE\t400 bp\tIllumina {illumina.split('_')[0]}\tPaired-end, 2×{illumina.split('_')[1].split('PE')[1]}bp", file = table_sample)
table_sample.close()
print(f'表1 测序策略概述（table_sample.xls），生成成功')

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


#os.system(f'cp 3_Survey/kmer_summary.xls report_stat/table_survey.xls ')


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




#表4 三代测序数据序列长度统计
table_pacbio_summary = open('report_stat/table_pacbio_summary.xls', 'w')
print(f'Sample\t{sample_name}', file = table_pacbio_summary)

try:
	stat = open(f'pacbio/{sample_name}.summary', 'r')
except FileNotFoundError:
	try:
		stat = open(f'pacbio/pacbio.summary', 'r')
	except FileNotFoundError:
		stat = open(f'pacbio/reads.summary', 'r')

stat.readline()
table_pacbio_summary_stat = []
for i in range(0, 14):
	table_pacbio_summary_stat.append(stat.readline().strip().split('\t')[1])
stat.close()

print(f'Total sequence number\t{report_num(table_pacbio_summary_stat[2])}', file = table_pacbio_summary)
print(f'Total sequence length (bp)\t{report_num(table_pacbio_summary_stat[11])}', file = table_pacbio_summary)
print(f'Longest (bp)\t{report_num(table_pacbio_summary_stat[1])}', file = table_pacbio_summary)
print(f'Shortest (bp)\t{report_num(table_pacbio_summary_stat[0])}', file = table_pacbio_summary)
print(f'N20 (bp)\t{report_num(table_pacbio_summary_stat[3])}', file = table_pacbio_summary)
print(f'N50 (bp)\t{report_num(table_pacbio_summary_stat[5])}', file = table_pacbio_summary)
print(f'N90 (bp)\t{report_num(table_pacbio_summary_stat[7])}', file = table_pacbio_summary)
print(f'N number\t{report_num(table_pacbio_summary_stat[9])}', file = table_pacbio_summary)
print(f'N rate\t{report_num(table_pacbio_summary_stat[10], 5)}', file = table_pacbio_summary)
print(f'GC content %\t{report_num(table_pacbio_summary_stat[12], 2)}', file = table_pacbio_summary)

table_pacbio_summary.close()
print(f'表4 三代测序数据序列长度统计（table_pacbio_summary.xls），统计完毕')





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


#表 nt比对
table_nt_summary = open('report_stat/table_nt_summary.xls', 'w')
print('Seq ID\tSubject_id\tqstart\tqend\tlength\tpidentity\tEvalue\tbitscore\tstitle', file = table_nt_summary)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/3_Assembly/{seq_name}.nt.xls', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Query_id':
			seq_num += 1
			Genus = line[12].split(" ")[1]
			Species = line[12].split(" ")[2]
			print(f'{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{line[8]}\t{line[9]}\t{line[10]}\t{line[11]}\t{Genus} {Species}', file = table_nt_summary)
		if seq_num > 5:
			break
	stat.close()

table_nt_summary.close()
print(f'表  nt比对 （table_nt_summary.xls），统计完毕')  




#表6 开放阅读框预测的数据统计
table_gene_summary = open('report_stat/table_gene_summary.xls', 'w')
print('Seq ID\tProperty\tValue', file = table_gene_summary)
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
			print(f'{seq_name}\t{formated_line.strip()}', file = table_gene_summary)
			orf_num[seq_name] = int(line.strip().split('\t')[1])
		elif i > 9 and i <= 18:
			print(f'{seq_name}\t{formated_line.strip()}', file = table_gene_summary)
	stat.close()

table_gene_summary.close()
print(f'表6 开放阅读框预测的数据统计（table_gene_summary.xls），统计完毕')

#表7 非编码RNA预测的数据统计
table_ncRNA_summary = open('report_stat/table_ncRNA_summary.xls', 'w')
print('Seq ID\tType\tCopy Number\tAvg. length (bp)\tTotal length (bp)\tpercent of genome (%)', file = table_ncRNA_summary)

for seq_name in seq_all:
	os.system(f"cat annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.rRNA.summary annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.tRNA.summary annotation/{seq_name}/4_FunctionElements/2_ncRNA/{seq_name}.ncRNA.summary | grep -v '#'> report_stat/table_ncRNA_summary")
	stat = open('report_stat/table_ncRNA_summary', 'r')
	for line in stat:
		line = line.strip().split('\t')
		print(f'{seq_name}\t{line[0]}\t{line[1]}\t{report_num(line[2], 0)}\t{report_num(line[3])}\t{report_num(line[4])}', file = table_ncRNA_summary)
	stat.close()
	os.system('rm report_stat/table_ncRNA_summary')

table_ncRNA_summary.close()
print(f'表7 非编码RNA预测的数据统计（table_ncRNA_summary.xls），统计完毕')


#表8 CRISPRs预测结果统计
table_CRISPRs_summary = open('report_stat/table_CRISPRs_summary.xls', 'w')
print('[CRISPRs统计]', file = word_summary)
print('Sample\tSeq ID\tStart\tEnd\tNumber of Spacer\tLength (bp)', file = table_CRISPRs_summary)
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
                        print(f'{sample_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4])}', file = table_CRISPRs_summary)
#table_CRISPRs_summary.close()
if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-', file = table_CRISPRs_summary)
print(f'本次在样品 {sample_name} 中共预测到 {seq_num} 条 CRISPRs 结构', file = word_summary)
print(f'表8 CRISPRs预测结果统计（table_CRISPRs_summary.xls），统计完毕')
table_CRISPRs_summary.close()

# 表8-2 重复序列预测
table_repeatsmask = open(r'report_stat/table_repeatsmask.xls', 'w')
print('\t'.join('Seq ID,SINEs,LINEs,LTR,DNA_elements,Unclassified,Small_RNA,Satellites,Simple_repeats,Low_complexity'.split(',')), file=table_repeatsmask)

for seq_name in seq_all:
    if os.path.exists(f'annotation/{seq_name}/4_FunctionElements/4_Repeats/RepeatMasker/chr.fasta.tbl'):
        with open(f'annotation/{seq_name}/4_FunctionElements/4_Repeats/RepeatMasker/chr.fasta.tbl') as fh:
            ret = [seq_name]
            for line in fh:
                line = line.strip()
                if line.startswith(('SINEs', 'LINEs', 'LTR elements',
                                    'Unclassified', 'Small RNA', 'Satellites',
                                    'Simple repeats', 'Low complexity')):
                    ret.append(re.split(r'\s+', line.split(':')[1])[1])
                elif line.startswith('DNA transposons'):
                    ret.append(re.split(r'\s+', line)[2])
            print('\t'.join(ret), file=table_repeatsmask)

table_repeatsmask.close()
print(f'表8 重复序列预测（table_repeatsmask.xls），统计完毕')


#表 repeat-trf
table_repeatstrf = open('report_stat/table_repeatstrf.xls', 'w')
print('Seq ID\tTotal\tmicrosatellites DNA\tminisatellites DNA\tsatellite DNA', file = table_repeatstrf)
for seq_name in seq_all:
	match = re.match(r'chr', seq_name)
	if match:
		stat = open(f'annotation/{seq_name}/4_FunctionElements/4_Repeats/TRF/trf.summary.xls', 'r')
		seq_num=0
		for line in stat:
			line = line.strip().split('\t')
			if line[0] != 'Total':
				seq_num += 1
				print(f'{seq_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}', file = table_repeatstrf)
			if seq_num > 5:
				break
	
stat.close()

table_repeatstrf.close()
print(f'表  repeatstrf比对 （table_repeatstrf.xls），统计完毕')


#os.system(f'cp annotation/{seq_all[0]}/4_FunctionElements/4_Repeats/TRF/trf.summary.xls report_stat/table_repeatstrf.xls ')







#os.system(f'head -10  annotation/{seq_all[0]}/5_SubSystem/6_Mvirdb/{seq_all[0]}.mvirdb.xls |cut -d "\t" -f 1,2,3,4,9,10,11,12,13 > report_stat/table_mvirdb.xls ')
#os.system(f'cat annotation/{seq_all[0]}/6_SubcellularLocations/4_T3SS/T3SS.txt |cut -d "\t" -f 1,3,4,5,6 |head -10 > report_stat/table_t3ss.xls ')




#表9 原噬菌体预测结果概述
table_prophage_summary = open('report_stat/table_prophage_summary.xls', 'w')
print('\t'.join('Seq ID, prophage ID, start, stop, start of attL, \
          end of attL, start of attR, end of attR'.split(',')), file=table_prophage_summary)
print('\n[原噬菌体统计]', file=word_summary)
total_seq_num = 0

for seq_name in seq_all:
    seq_num = 0
    if os.path.exists(f'annotation/{seq_name}/5_SubSystem/3_prophage/{seq_name}.report.txt'):
        stat = open(f'annotation/{seq_name}/5_SubSystem/3_prophage/{seq_name}.report.txt', 'r')
        for line in stat:
            if line.startswith('pp'):
                seq_num += 1
                total_seq_num += 1
                line = line.split('\t')
                print(f'**DEBUG:\n{line}')
                print(f'{seq_name}\t{line[0]}\t{report_num(line[3])}\t{report_num(line[4])}' +
                      f'\t{report_num(line[5])}\t{report_num(line[6])}\t{report_num(line[7])}' +
                      f'\t{report_num(line[8])}', file=table_prophage_summary)
        stat.close()
        print(f'{seq_name} 序列预测到 {seq_num} 个原噬菌体 ', file=word_summary)
    else:
        print(f'{seq_name} 序列预测到 0 个原噬菌体', file=word_summary)

table_prophage_summary.close()
print(f'表9 原噬菌体预测结果概述（report_stat/table_prophage_summary.xls），统计完毕')


#表10 毒力因子结果统计
table_VFDB_summary = open('report_stat/table_VFDB_summary.xls', 'w')
print('VFDB ID\tORF name\tVFDB name', file = table_VFDB_summary)
seq_num = 0

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/1_VFDB/{seq_name}.summary', 'r')
	for line in stat:
		if line[0:7] != 'VFDB ID':
			seq_num += 1
			print(line.strip(), file = table_VFDB_summary)
			if seq_num > 10:
				break
	stat.close()

if seq_num == 0:
	print(f'-\t-\t-', file = table_VFDB_summary)

table_VFDB_summary.close()
print(f'表10 毒力因子结果统计（report_stat/table_VFDB_summary.xls），统计完毕')

#表11 抗生素抗性分析结果统计
table_CARD_summary = open('report_stat/table_CARD_summary.xls', 'w')
print('Seq ID\tProperty\tNumber of Genes\tPercentage (%)', file = table_CARD_summary)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/2_CARD/{seq_name}.stat.xls', 'r')
	for line in stat:
		if line[0:8] != 'Property':
			line = line.strip().split('\t')
			line[1] = line[1] if line[1] else 0
			print(f'{seq_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2], 3)}', file = table_CARD_summary)
	stat.close()

table_CARD_summary.close()
print(f'表11 抗生素抗性分析结果统计（table_CARD_summary.xls），统计完毕')

#表12 CAZy分析结果统计
table_CAZy_summary = open('report_stat/table_CAZy_summary.xls', 'w')
print('Seq ID\tProperty\tNumber of ORF\tPercentage (%)', file = table_CAZy_summary)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/5_CAZy/{seq_name}.cazy.class.stat.xls', 'r')
	for line in stat:
		if line[0:5] != 'Class':
			line = line.strip().split('\t')
			print(f'{seq_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(int(line[1])/orf_num[seq_name])}', file = table_CAZy_summary)
	stat.close()

table_CAZy_summary.close()
print(f'表12 CAZy分析结果统计（table_CAZy_summary.xls），统计完毕')


#os.system(f'head -11 annotation/{seq_all[0]}/3_Assembly/{seq_all[0]}.nt.xls | cut -d "\t" -f 1,2,3,4,9,10,11,12,13> report_stat/table_nt_summary.xls ')
#表 mvirdb比对
table_mvirdb = open('report_stat/table_mvirdb.xls', 'w')
print('ORF name\tSubject_id\tqstart\tqend\tlength\tpidentity\tstitle', file = table_mvirdb)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/5_SubSystem/6_Mvirdb/{seq_name}.mvirdb.xls', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Query_id':
			seq_num += 1
			mvitdb = line[12].split("[")[0] if line[12].split("[")[0] else "-"
			print(f'{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{line[8]}\t{line[9]}\t{mvitdb}', file = table_mvirdb)
		if seq_num > 1:
			break
	stat.close()

table_mvirdb.close()
print(f'表  mvirdb比对 （table_mvirdb.xls），统计完毕')










#表13 信号肽预测结果统计
table_signalp = open('report_stat/table_signalp.xls', 'w')
print('ORF name\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table_signalp)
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
				print(f'{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table_signalp)
			else:
				break
	stat.close()
	signal_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/1_Signal/signal_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {signal_num} 条蛋白编码基因中存在信号肽序列，占总蛋白编码基因数量的 {report_num(100*signal_num/orf_num[seq_name], 2)}%', file = word_summary)

if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file = table_signalp)

table_signalp.close()
print(f'表13 信号肽预测结果统计（table_signalp.xls），统计完毕')

#跨膜螺旋统计
print('\n[跨膜螺旋统计]', file = word_summary)

for seq_name in seq_all:
	tmhmm_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {tmhmm_num} 个蛋白编码基因中存在至少一个及以上的跨膜螺旋区域，占总蛋白编码基因数量的 {report_num(100*tmhmm_num/orf_num[seq_name], 2)}%', file = word_summary)

print(f'跨膜螺旋预测结果统计，统计完毕')

#表14 分泌蛋白预测结果统计
table_secretory_protein = open('report_stat/table_secretory_protein.xls', 'w')
print('ORF name\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table_secretory_protein)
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
				print(f'{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table_secretory_protein)
			else:
				break
	stat.close()
	secretory_protein_num = int(os.popen(f'cat annotation/{seq_name}/6_SubcellularLocations/3_Secretory_Protein/secretoryprotein_number').readlines()[0].strip())
	print(f'{seq_name} 序列中 {secretory_protein_num} 条蛋白编码基因中存在分泌蛋白序列，占总蛋白编码基因数量的 {report_num(100*secretory_protein_num/orf_num[seq_name], 2)}%', file = word_summary)

if seq_num == 0:
	print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file = table_secretory_protein)

table_secretory_protein.close()
print(f'表14 分泌蛋白预测结果统计（table_secretory_protein.xls），统计完毕')


#表 t3ss比对
table_t3ss = open('report_stat/table_t3ss.xls', 'w')
print('Seq ID\tORF name\tType\tBastionHub ID\tGene\tBrief Description', file = table_t3ss)

for seq_name in seq_all:
	stat = open(f'annotation/{seq_name}/6_SubcellularLocations/4_T3SS/T3SS.txt', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Query_name':
			seq_num += 1
			print(f'{seq_name}\t{line[0]}\t{line[2]}\t{line[3]}\t{line[4]}\t{line[5]}', file = table_t3ss)
		if seq_num > 5:
			break
	if seq_num == 0:
		print(f'{seq_name}\t-\t-\t-\t-\t-', file = table_t3ss)
		
	stat.close()

table_t3ss.close()
print(f'表  t3ss比对 （table_t3ss.xls），统计完毕')

#amtismash
#table_antismash = open('report_stat/table_antismash.xls', 'w')
#print('Seq ID\tRegion\tType\tstart\tend\tMost similar known cluster\tSimilarity', file = table_antismash)

os.system(f"cat annotation/*/6_SubcellularLocations/5_antiSMASH/antismash.xls |sed '/Similarity/d' |sed '1iSeq ID\tRegion\tType\tstart\tend\tMost similar known cluster\tSimilarity'> report_stat/table_antismash.xls")
os.system(f"if [[ `grep -c 'Region' report_stat/table_antismash.xls  ` == 0 ]];then echo -e \"Seq ID\tRegion\tType\tstart\tend\tMost similar known cluster\tSimilarity\n-\t-\t-\t-\t-\t-\t-\" > report_stat/table_antismash.xls ;fi")


#for seq_name in seq_all:
#	os.system(f"cat annotation/{seq_name}/6_SubcellularLocations/5_antiSMASH/antismash.xls |sed '/Similarity$/d' >> report_stat/table_antismash.xls")

	#stat = open(f'annotation/{seq_name}/6_SubcellularLocations/5_antiSMASH/antismash.xls', 'r')
	#seq_num=0
	#for line in stat:
	#	line = line.strip().split('\t')
	#	if line[0] != 'Region':
	#		seq_num += 1
			
	#		similar = line[4] if line[4] else "-"
	#		print(f'{seq_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{similar}', file = table_antismash)
	#	if seq_num > 10:
	#		break
	#stat.close()

#table_antismash.close()
print(f'表  antismash比对 （table_antismash.xls），统计完毕')


#表15 蛋白编码基因功能注释概述
table_gene_annoation = open('report_stat/table_gene_annoation_summary.xls', 'w')
print('Seq ID\tAnnotation in Database\tNo. Of Genes\t%', file = table_gene_annoation)

for seq_name in seq_all:
	NR_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/1_NR/blastnr_number').readlines()[0].strip())
	print(f'{seq_name}\tNR\t{report_num(NR_num)}\t{report_num(100*NR_num/orf_num[seq_name], 4)}', file = table_gene_annoation)
	
	COG_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/2_COG/COG_number').readlines()[0].strip())
	print(f'{seq_name}\teggNOG\t{report_num(COG_num)}\t{report_num(100*COG_num/orf_num[seq_name], 4)}', file = table_gene_annoation)
	
	KEGG_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/3_KEGG/KEGG_number').readlines()[0].strip())
	print(f'{seq_name}\tKEGG\t{report_num(KEGG_num)}\t{report_num(100*KEGG_num/orf_num[seq_name], 4)}', file = table_gene_annoation)
	
	SP_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/4_SwissProt/SP_num').readlines()[0].strip())
	print(f'{seq_name}\tSwiss-Prot\t{report_num(SP_num)}\t{report_num(100*SP_num/orf_num[seq_name], 4)}', file = table_gene_annoation)
	
	GO_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/5_GO/GO_number').readlines()[0].strip())
	print(f'{seq_name}\tGO\t{report_num(GO_num)}\t{report_num(100*GO_num/orf_num[seq_name], 4)}', file = table_gene_annoation)

	TCDB_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/6_TCDB/tcdb_number').readlines()[0].strip())
	print(f'{seq_name}\tTCDB\t{report_num(TCDB_num)}\t{report_num(100*TCDB_num/orf_num[seq_name], 4)}', file = table_gene_annoation)

	Pfam_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/7_Pfam/pfam_number').readlines()[0].strip())
	print(f'{seq_name}\tPfam\t{report_num(Pfam_num)}\t{report_num(100*Pfam_num/orf_num[seq_name], 4)}', file = table_gene_annoation)

	PHI_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/8_PHI/phi_number').readlines()[0].strip())
	print(f'{seq_name}\tPHI\t{report_num(PHI_num)}\t{report_num(100*PHI_num/orf_num[seq_name], 4)}', file = table_gene_annoation)

	MEROPS_num = int(os.popen(f'cat annotation/{seq_name}/7_Annotation/9_MEROPS/MEROPS_number').readlines()[0].strip())
	print(f'{seq_name}\tMEROPS\t{report_num(MEROPS_num)}\t{report_num(100*MEROPS_num/orf_num[seq_name], 4)}', file = table_gene_annoation)


table_gene_annoation.close()
print(f'表15 蛋白编码基因功能注释概述（table_gene_annoation_summary.xls），统计完毕')

#表16 eggNOG（COG）分类注释结果统计
table_eggNOG = open('report_stat/table_eggNOG_summary.xls', 'w')
print('COG categories\tcategories function\tORF number\t%', file = table_eggNOG)

stat = open(f'annotation/{seq_all[0]}/7_Annotation/2_COG/{seq_all[0]}.COG_summary.xls', 'r')
stat.readline()
COG_num = 0

for i in range(0, 25):
	line = stat.readline().strip().split('\t')
	print(f'{line[0]}\t{line[1]}\t{report_num(line[2])}\t{report_num(100*int(line[2])/orf_num[seq_all[0]], 4)}', file = table_eggNOG)
	COG_num += int(line[2])

print(f'-\tNot in eggNOG\t{orf_num[seq_all[0]] - COG_num}\t{report_num(100*(orf_num[seq_all[0]] - COG_num)/orf_num[seq_all[0]], 4)}', file = table_eggNOG)
stat.close()

table_eggNOG.close()
print(f'表16 eggNOG（COG）分类注释结果统计（table_eggNOG_summary.xls），统计完毕')


word_summary.close()
#图2-图5 fastqc质量评估图

os.system(f'cp 1_RawData/QC/{sample_name}.qc.png report_stat/figure-per_base_quality.png')
os.system(f'cp 1_RawData/QC/{sample_name}.error.png report_stat/figure-error.png')
os.system(f'cp 1_RawData/QC/{sample_name}.basecontent.png report_stat/figure-basecontent.png')

print(f'图 qc质量评估图，处理完毕')
print(f'图2-图4 fastqc质量评估图，处理完毕')

#survey图
os.system(f'cp survey/linear_plot.png report_stat/figure-survey_plot.png')

#图6 三代测序数据序列长度分布图
os.system(f'cp pacbio/reads_length.png report_stat/figure-pacbio_reads_length.png')
print(f'图6 三代测序数据序列长度分布图，处理完毕')

#depthgc
#os.system(f'cp spades/blast/*depth_GC.png report_stat/figure-depth_gc.png')
#os.system(f'cp spades/blast/*depth_GC.png 2_HQData/{seq_all[0]}.depth_GC.png')

#基因长度分布图
os.system(f'cp annotation/{seq_all[0]}/4_FunctionElements/1_gene/{seq_all[0]}.genelength.png report_stat/figure-genelength.png')

#噬菌体上毒力耐药基因分布图
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/3_prophage/prophage.vfdb.card.png report_stat/figure-prophage.vfdb.card.png')


#图7 基因图
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/4_Islandview/{seq_all[0].replace("_", "")}.png report_stat/figure-islandview.png')
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/4_Islandview/island.vfdb.card.png report_stat/figure-island.vfdb.card.png')
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/4_Islandview/island.gene.png report_stat/figure-island.gene.png')

print(f'图 基因岛预测圈图，处理完毕')

#图8 CAZy功能分类图
os.system(f'cp annotation/{seq_all[0]}/5_SubSystem/5_CAZy/CAZy.png report_stat/figure-CAZy.png')
print(f'图 CAZy功能分类图，处理完毕')

#图9 信号肽示例图
#os.system(f'cp /PERSONALBIO/Work/Mg/Mg03/script/Mg_denovo2+3/web_report_test/signalp_example.png report_stat/figure-signalp_example.png')

#os.system(f'cp /PERSONALBIO/Work/Mg/Mg03/script/Mg_denovo2+3/web_report_test/antiSMASH.png report_stat/figure-antiSMASH.png')

os.system(f'cp annotation/{seq_all[0]}/{seq_all[0]}.summary.png report_stat/figure-annotation.summary.png ')
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/1_NR/nr.species.png report_stat/figure-nr.species.png')

#图10 eggNOG注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/2_COG/COG.png report_stat/figure-eggNOG.png')
print(f'图 eggNOG注释结果图，处理完毕')

#图11、图12 KEGG注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/3_KEGG/KEGG.png report_stat/figure-KEGG.png')
print(f'图 KEGG注释结果图，处理完毕')

os.system(f'cp annotation/{seq_all[0]}/7_Annotation/3_KEGG/map/ko00190_Oxidative_phosphorylation*.png report_stat/figure-KEGG_pathway.png')
print(f'图 KEGG pathway 结果图，处理完毕')

#图13 GO注释结果图
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/5_GO/GO.png report_stat/figure-GO.png')
print(f'图 GO注释结果图，处理完毕')


#图 TCDB, PHI
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/6_TCDB/tcdb.png report_stat/figure-TCDB.png')
os.system(f'cp annotation/{seq_all[0]}/7_Annotation/6_TCDB/tcdb.subclass.png report_stat/figure-TCDB.subclass.png')

os.system(f'cp annotation/{seq_all[0]}/7_Annotation/8_PHI/phi.png report_stat/figure-PHI.png')
print(f'图 TCDB和PHI注释图，处理完毕')



#图14 基因组圈图
if len(seq_all) == 1:
	os.system(f'cp annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png report_stat/figure-{seq_name}_circle.png')
elif len(seq_all) > 1:
	os.system(f'mkdir -p report_stat/figure-genome_cgview')
	for seq_name in seq_all:
		os.system(f'cp annotation/{seq_name}/8_GenomicGraph/{seq_name}_circle.png report_stat/figure-genome_cgview/{seq_name}_circle.png')

print(f'图 基因岛预测圈图，处理完毕') 



##生成删除脚本，删除结果中的中间文件（不包含report）
print('\n生成脚本“rm_mv_file.sh”，用于删除中间文件（不包含 report_stat），以及重命名 COG -- eggNOG\n')
rm_sh = open('rm_mv_file.sh', 'w')
print('#删除中间文件', file = rm_sh)
print('#rm -rf report_stat', file = rm_sh)
print('rm 1_RawData/your_output*', file = rm_sh)
print('rm 2_HQData/list', file = rm_sh)
print('rm -rf annotation/*/4_FunctionElements/1_gene/gm_temp', file = rm_sh)
print('rm -rf annotation/*/4_FunctionElements/2_ncRNA/temp', file = rm_sh)
print('rm annotation/*/4_FunctionElements/2_ncRNA/trna_*', file = rm_sh)
print('rm annotation/*/4_FunctionElements/2_ncRNA/error.log*', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/finder', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/table', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/url_view-source', file = rm_sh)
print('rm annotation/*/4_FunctionElements/3_CRISPRs/nohup.out', file = rm_sh)
print('rm -rf annotation/*/4_FunctionElements/4_Repeats/temp', file = rm_sh)
print('rm -rf annotation/*/5_SubSystem/3_prophage/*.phages', file = rm_sh)
print('rm annotation/*/5_SubSystem/3_prophage/*.e*', file = rm_sh)
print('rm annotation/*/5_SubSystem/3_prophage/*.o*', file = rm_sh)
print('rm annotation/*/5_SubSystem/3_prophage/nohup.out', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/url_address', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/*.fasta', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/*.gbf', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/*.gff*', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/*.tbl', file = rm_sh)
print('rm annotation/*/5_SubSystem/4_Islandview/*.sqn', file = rm_sh)
print('rm annotation/*/5_SubSystem/1_VFDB/blastp.out', file = rm_sh)
print('rm annotation/*/5_SubSystem/2_CARD/*.detail', file = rm_sh)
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


