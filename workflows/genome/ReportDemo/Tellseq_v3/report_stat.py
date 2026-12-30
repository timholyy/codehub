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
print(f'\n发现样本 {sample_all}')

##检查文件
print('\n检查文件并整合统计结果，若 Error/Warning 请到相应路经检查！')
error = []
warning = []

for sample_name in sample_all:
	if not os.path.exists(f'{sample_name}/1_RawData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/1_RawData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/1_RawData/fastQC/{sample_name}_R1_T500_fastqc.zip'):
		error.append(f'Error：文件 {sample_name}/1_RawData/fastQC/{sample_name}_R1_T500_fastqc.zip 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/1_RawData/SLFRead/SLF_stat.txt'):
		error.append(f'Error：文件 {sample_name}/1_RawData/SLFRead/SLF_stat.txt 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/1_RawData/SLFRead/T500_SLFs_mass.png'):
		error.append(f'Error：文件 {sample_name}/1_RawData/SLFRead/T500_SLFs_mass.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/1_RawData/SLFRead/{sample_name}_T500_dist_mappedreads_same_cor_barcode_log10x.png'):
		error.append(f'Error：文件 {sample_name}/1_RawData/SLFRead/{sample_name}_T500_dist_mappedreads_same_cor_barcode_log10x.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/2_HQData/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/2_HQData/{sample_name}.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.contigs.summary'):
		error.append(f'Error：文件 {sample_name}/3_Assembly/{sample_name}.contigs.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/3_Assembly/{sample_name}.scaffolds.summary'):
		error.append(f'Error：文件 {sample_name}/3_Assembly/{sample_name}.scaffolds.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/1_gene/{sample_name}.CDS.summary.xls'):
		error.append(f'Error：文件 {sample_name}/4_FunctionElements/1_gene/{sample_name}.CDS.summary.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.rRNA.summary'):
		error.append(f'Error：文件 {sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.rRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.tRNA.summary'):
		error.append(f'Error：文件 {sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.tRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary'):
		error.append(f'Error：{sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/4_FunctionElements/3_CRISPRs/{sample_name}.CRISPRs.gff3'):
		error.append(f'Error：{sample_name}/4_FunctionElements/3_CRISPRs/{sample_name}.CRISPRs.gff3 不存在，请检查结果路径/文件的完整性')
	elif int(os.popen(f'wc -l {sample_name}/4_FunctionElements/3_CRISPRs/{sample_name}.CRISPRs.gff3').readlines()[0].split()[0]) == 1:
		warning.append(f'Warning：文件 {sample_name}/4_FunctionElements/3_CRISPRs/{sample_name}.CRISPRs.gff3 中无有效结果，请确认是否忘记手动运行 CRISPRs')
	if not os.path.exists(f'{sample_name}/5_SubSystem/1_VFDB/{sample_name}.summary'):
		error.append(f'Error：文件 {sample_name}/5_SubSystem/1_VFDB/{sample_name}.summary 不存在，检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_SubSystem/2_CARD/{sample_name}.stat.xls'):
		error.append(f'Error：文件 {sample_name}/5_SubSystem/2_CARD/{sample_name}.stat.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_SubSystem/5_CAZy/{sample_name}.cazy.class.stat.xls'):
		error.append(f'Error：文件 {sample_name}/5_SubSystem/5_CAZy/{sample_name}.cazy.class.stat.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/5_SubSystem/5_CAZy/CAZy.png'):
		error.append(f'Error：文件 {sample_name}/5_SubSystem/5_CAZy/CAZy.png 不存在，请检查结果路径，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/6_SubcellularLocations/1_Signal/signalp.xls'):
		error.append(f'Error：文件 {sample_name}/6_SubcellularLocations/1_Signal/signalp.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number'):
		error.append(f'Error：文件 {sample_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls'):
		error.append(f'Error：文件 {sample_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/1_NR/blastnr_number'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/1_NR/blastnr_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/2_COG/COG_number'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/2_COG/COG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/2_COG/{sample_name}.COG_summary.xls'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/2_COG/{sample_name}.COG_summary.xls 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/2_COG/COG.png'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/2_COG/COG.png 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/3_KEGG/KEGG_number'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/3_KEGG/KEGG_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/3_KEGG/map'):
		error.append(f'Error：路径 {sample_name}/7_Annotation/3_KEGG/map 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/4_SwissProt/SP_num'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/4_SwissProt/SP_num 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/5_GO/GO_number'):
		error.append(f'Error：文件 {sample_name}/7_Annotation/5_GO/GO_number 不存在，请检查结果路径/文件的完整性')
	if not os.path.exists(f'{sample_name}/7_Annotation/5_GO/GO.png'):
		warning.append(f'Warning：文件 {sample_name}/7_Annotation/5_GO/GO.png 不存在，请检查结果路径/文件的完整性（注：当出现很小的质粒时，可能确实不会运行出来结果）')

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




#表一在web.py
#表2 测序数据统计
table_rawdata_summary = open('report_stat/table-rawdata_summary.xls', 'w')
print('Sample\tLib_Name\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate', file = table_rawdata_summary)
raw_reads = {}

for sample_name in sample_all:
	line = os.popen(f'cat {sample_name}/1_RawData/{sample_name}.summary').readlines()[1].strip().split('\t')
	print(f'{sample_name}\tTELL-Seq\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4], 2)}\t{report_num(line[5], 2)}\t{report_num(line[6], 2)}', file = table_rawdata_summary)
	raw_reads[sample_name] = [int(line[1]), int(line[2])]

table_rawdata_summary.close()
print(f'表2 测序数据统计（table-rawdata_summary.xls），统计完毕')

#表3：SLF信息统计
table_SLF = open('report_stat/table_SLF.xls', 'w')
print('Sample\tSLFsReads(>=1)\tSLFsReads(>=2)\tAverage_SLFs\tSize_SLFs\tSLFs_barcode\tChrom_barcode', file = table_SLF)

for sample_name in sample_all:
	line = open(f'{sample_name}/1_RawData/SLFRead/SLF_stat.txt', 'r')
	line.readline()
	table_SLF_txt = []
	for i in range(0, 6):
		table_SLF_txt.append([line.readline().strip().split('\t')[1]])
	line.close()
	print(f'{sample_name}\t{report_num(table_SLF_txt[0][0])}\t{report_num(table_SLF_txt[1][0])}\t{report_num(table_SLF_txt[2][0])}\t{report_num(table_SLF_txt[3][0])}\t{report_num(table_SLF_txt[4][0])}\t{report_num(table_SLF_txt[5][0])}', file = table_SLF)

table_SLF.close()
print(f'表3 SLF信息统计（table_SLF.xls），统计完毕')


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






#表 nt比对
table_nt_summary = open('report_stat/table_nt_summary.xls', 'w')
print('Sample\tGeneID\tSubject_id\tqstart\tqend\tlength\tpidentity\tEvalue\tbitscore\tstitle', file = table_nt_summary)

for sample_name in sample_all:
	stat = open(f'{sample_name}/3_Assembly/{sample_name}.nt.xls', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Query_id':
			seq_num += 1
			Genus = line[12].split(" ")[1]
			Species = line[12].split(" ")[2]
			print(f'{sample_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{line[8]}\t{line[9]}\t{line[10]}\t{line[11]}\t{Genus} {Species}', file = table_nt_summary)
		if seq_num > 5:
			break
	stat.close()

table_nt_summary.close()
print(f'表  nt比对 （table_nt_summary.xls），统计完毕')


#表5 开放阅读框预测的数据统计
table_gene_summary = open('report_stat/table_gene_summary.xls', 'w')
print('Sample\tProperty\tValue', file = table_gene_summary)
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
			print(f'{sample_name}\t{formated_line.strip()}', file = table_gene_summary)
			orf_num[sample_name] = int(line.strip().split('\t')[1])
		elif i > 9 and i <= 18:
			print(f'{sample_name}\t{formated_line.strip()}', file = table_gene_summary)
	stat.close()

table_gene_summary.close()
print(f'表5 开放阅读框预测的数据统计（table_gene_summary.xls），统计完毕')





#表6 非编码RNA预测的数据统计
table_ncRNA_summary = open('report_stat/table_ncRNA_summary.xls', 'w')
print('Sample\tType\tCopy Number\tAvg. length (bp)\tTotal length (bp)\tpercent of genome (%)', file = table_ncRNA_summary)

for sample_name in sample_all:
	os.system(f"cat {sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.rRNA.summary {sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.tRNA.summary {sample_name}/4_FunctionElements/2_ncRNA/{sample_name}.ncRNA.summary | grep -v '#'> report_stat/table_ncRNA_summary")
	stat = open('report_stat/table_ncRNA_summary', 'r')
	for line in stat:
		line = line.strip().split('\t')
		print(f'{sample_name}\t{line[0]}\t{line[1]}\t{report_num(line[2], 0)}\t{report_num(line[3])}\t{report_num(line[4])}', file = table_ncRNA_summary)
	stat.close()
	os.system('rm report_stat/table_ncRNA_summary')

table_ncRNA_summary.close()
print(f'表6 非编码RNA预测的数据统计（table_ncRNA_summary.xls），统计完毕')

#表7 CRISPRs预测结果统计
table_CRISPRs_summary = open('report_stat/table_CRISPRs_summary.xls', 'w')
print('Sample\tSeqID\tStart\tEnd\tNumber of Spacer\tLength (bp)', file = table_CRISPRs_summary)
print('[CRISPRs统计]', file = word_summary)
#sample_num = 0
CRISPRs_num = {}

for sample_name in sample_all:
	sample_num= 0
	stat = open(f'{sample_name}/4_FunctionElements/3_CRISPRs/{sample_name}.CRISPRs.stat.xls', 'r')
	CRISPRs_num[sample_name] = 0
	for line in stat:

		if line[0:5] != 'SeqID':
			sample_num += 1
			CRISPRs_num[sample_name] += 1
			line = line.strip().split('\t')
			if sample_num < 6:
				print(f'{sample_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2])}\t{report_num(line[3])}\t{report_num(line[4])}', file = table_CRISPRs_summary)
		
	stat.close()
	if sample_num == 0:
		print(f'{sample_name}\t-\t-\t-\t-\t-', file = table_CRISPRs_summary)
	print(f'样品 {sample_name} 中一共存在 {CRISPRs_num[sample_name]} 条 CRISPRs 结构', file = word_summary)

if len(CRISPRs_num) < len(sample_all):
	print(f'其余样品中未检测到 CRISPRs 结构', file = word_summary)

table_CRISPRs_summary.close()
print(f'表7 CRISPRs预测结果统计（table_CRISPRs_summary.xls），统计完毕')



# 表8-2 重复序列预测
table_repeatsmask = open(r'report_stat/table_repeatsmask.xls', 'w')
print('\t'.join('Sample,SINEs,LINEs,LTR,DNA_elements,Unclassified,Small_RNA,Satellites, Simple_repeats,Low_complexity'.split(',')), file=table_repeatsmask)
for sample_name in sample_all:
    if os.path.exists(f'{sample_name}/4_FunctionElements/4_Repeats/RepeatMasker/{sample_name}.fasta.tbl'):
        with open(f'{sample_name}/4_FunctionElements/4_Repeats/RepeatMasker/{sample_name}.fasta.tbl') as fh:
            ret = [sample_name]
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
print('sample\tTR\tmicrosatellites DNA\tminisatellites DNA\tsatellite DNA', file = table_repeatstrf)

for sample_name in sample_all:
		seq_num=0
		stat = open(f'{sample_name}/4_FunctionElements/4_Repeats/TRF/trf.summary.xls', 'r')
		for line in stat:
			line = line.strip().split('\t')
			if line[0] != 'Total':
				seq_num += 1
				print(f'{sample_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}', file = table_repeatstrf)
			if seq_num > 5:
				break
		stat.close()

table_repeatstrf.close()
print(f'表  repeatstrf比对 （table_repeatstrf.xls），统计完毕')




#==5

#表10 毒力因子结果统计
table_VFDB_summary = open('report_stat/table_VFDB_summary.xls', 'w')
print('Sample\tVFDB ID\tGeneID\tVFDB name', file = table_VFDB_summary)
seq_num = 0
for sample_name in sample_all:	
	seq_num = 0
	stat = open(f'{sample_name}/5_SubSystem/1_VFDB/{sample_name}.summary', 'r')
	for line in stat:
		if line[0:7] != 'VFDB ID':
			line = line.strip().split('\t')
			seq_num += 1
			print(f'{sample_name}\t{line[0]}\t{line[1]}\t{line[2]}', file = table_VFDB_summary)
		if seq_num > 4:
			break
	stat.close()	
	if seq_num == 0:
		print(f'{sample_name}\t-\t-\t-', file = table_VFDB_summary)

table_VFDB_summary.close()
print(f'表10 毒力因子结果统计（report_stat/table_VFDB_summary.xls），统计完毕')


#表11 抗生素抗性分析结果统计
table_CARD_summary = open('report_stat/table_CARD_summary.xls', 'w')
print('Sample\tProperty\tNumber of Genes\tPercentage (%)', file = table_CARD_summary)

for sample_name in sample_all:
        stat = open(f'{sample_name}/5_SubSystem/2_CARD/{sample_name}.stat.xls', 'r')
        for line in stat:
                if line[0:8] != 'Property':
                        line = line.strip().split('\t')
                        line[1] = line[1] if line[1] else 0
                        print(f'{sample_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(line[2], 3)}', file = table_CARD_summary)
        stat.close()

table_CARD_summary.close()
print(f'表11 抗生素抗性分析结果统计（table_CARD_summary.xls），统计完毕')



#表 原噬菌体统计
#表9 原噬菌体预测结果概述
table_prophage_summary = open('report_stat/table_prophage_summary.xls', 'w')
print('\t'.join('Sample,prophage ID,GeneID,  start, stop, start of attL, \
          end of attL, start of attR, end of attR'.split(',')), file=table_prophage_summary)
print('\n[原噬菌体统计]', file=word_summary)
total_seq_num = 0

for sample_name in sample_all:
	seq_num = 0
	if os.path.exists(f'{sample_name}/5_SubSystem/3_prophage/{sample_name}.report.txt'):
		stat = open(f'{sample_name}/5_SubSystem/3_prophage/{sample_name}.report.txt', 'r')
		for line in stat:
			if line.startswith('pp'):
				seq_num += 1
				total_seq_num += 1
				line = line.split('\t')
				if seq_num <6 :
					print(f'**DEBUG:\n{line}')
					print(f'{sample_name}\t{line[0]}\t{report_num(line[2])}\t{report_num(line[3])}' +
                      f'\t{report_num(line[4])}\t{report_num(line[5])}\t{report_num(line[6])}' +
                      f'\t{report_num(line[7])}', file=table_prophage_summary)
		
		stat.close()
		print(f'{sample_name} 样本预测到 {seq_num} 个原噬菌体 ', file=word_summary)
	else:
		print(f'{sample_name} 样本预测到 0 个原噬菌体', file=word_summary)

if total_seq_num == 0:
    print(f'-\t-\t-\t-\t-\t-\t-\t-\t-', file=table_prophage_summary)

table_prophage_summary.close()
print(f'表9 原噬菌体预测结果概述（report_stat/table_prophage_summary.xls），统计完毕')


#表 基因岛统计
table_island = open('report_stat/table_island.xls', 'w')
print('Sample\tSeqID\tGene Num', file = table_island)

for sample_name in sample_all:
	stat = open(f'{sample_name}/5_SubSystem/4_Islandview/{sample_name}.summary.xls', 'r')
	seq_num = 0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Seq':
			seq_num += 1
			print(f'{sample_name}\t{line[0]}\t{line[1]}', file = table_island)
	stat.close()
	if seq_num == 0:
		print(f'{sample_name}\t-\t-', file = table_island)
table_island.close()
print(f'表  island （table_island.xls），统计完毕')




#表12 CAZy分析结果统计
table_CAZy_summary = open('report_stat/table_CAZy_summary.xls', 'w')
print('Sample\tProperty\tNumber of ORF\tPercentage (%)', file = table_CAZy_summary)

for sample_name in sample_all:
	stat = open(f'{sample_name}/5_SubSystem/5_CAZy/{sample_name}.cazy.class.stat.xls', 'r')
	for line in stat:
                if line[0:5] != 'Class':
                        line = line.strip().split('\t')
                        print(f'{sample_name}\t{line[0]}\t{report_num(line[1])}\t{report_num(int(line[1])/orf_num[sample_name])}', file = table_CAZy_summary)
	

stat.close()

table_CAZy_summary.close()
print(f'表12 CAZy分析结果统计（table_CAZy_summary.xls），统计完毕')

#os.system(f'head -11 {sample_all[0]}/3_Assembly/{sample_all[0]}.nt.xls | cut -d "\t" -f 1,2,3,4,9,10,11,12,13> report_stat/table_nt_summary.xls ')
#表 mvirdb比对
table_mvirdb = open('report_stat/table_mvirdb.xls', 'w')
print('Sample\tGeneID\tSubject_id\tqstart\tqend\tlength\tpidentity', file = table_mvirdb)

for sample_name in sample_all:
	stat = open(f'{sample_name}/5_SubSystem/6_Mvirdb/{sample_name}.mvirdb.xls', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Query_id':
			seq_num += 1
			mvitdb = line[12].split("[")[0] if line[12].split("[")[0] else "-"
			print(f'{sample_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{line[8]}\t{line[9]}', file = table_mvirdb)
		if seq_num > 4:
			break
	stat.close()

table_mvirdb.close()
print(f'表  mvirdb比对 （table_mvirdb.xls），统计完毕')



#==6
#表13 信号肽预测结果统计
table_signalp = open('report_stat/table_signalp.xls', 'w')
print('Sample\tGeneID\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table_signalp)
print('\n[信号肽统计]', file = word_summary)


for sample_name in sample_all:
	seq_num = 0
	stat = open(f'{sample_name}/6_SubcellularLocations/1_Signal/signalp.xls', 'r')
	for line in stat:
		if line[0:5] != '#name':
			seq_num += 1
                        #if seq_num <= 10 and line[0:3] == 'chr':
			line = line.strip().split('\t')
			print(f'{sample_name}\t{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table_signalp)
		if seq_num > 4:
			break

	stat.close()
	if seq_num == 0:
		print(f'{sample_name}\t-\t-\t-\t-\t-\t-\t-\t-\t-', file = table_signalp)

	signal_num = int(os.popen(f'cat {sample_name}/6_SubcellularLocations/1_Signal/signal_number').readlines()[0].strip())
	print(f'{sample_name} 序列中 {signal_num} 条蛋白编码基因中存在信号肽序列，占总蛋白编码基因数量的 {report_num(100*signal_num/orf_num[sample_name], 2)}%', file = word_summary)


table_signalp.close()
print(f'表13 信号肽预测结果统计（table_signalp.xls），统计完毕')

#跨膜螺旋统计
print('\n[跨膜螺旋统计]', file = word_summary)

for sample_name in sample_all:
	tmhmm_num = int(os.popen(f'cat {sample_name}/6_SubcellularLocations/2_Tmhmm/tmhmm_number').readlines()[0].strip())
	print(f'{sample_name} 序列中 {tmhmm_num} 个蛋白编码基因中存在至少一个及以上的跨膜螺旋区域，占总蛋白编码基因数量的 {report_num(100*tmhmm_num/orf_num[sample_name], 2)}%', file = word_summary)

print(f'跨膜螺旋预测结果统计，统计完毕')

#表14 分泌蛋白预测结果统计
table_secretory_protein = open('report_stat/table_secretory_protein.xls', 'w')
print('Sample\tGeneID\tCmax\tPos\tYmax\tPos\tSmax\tPos\tSmean\tD', file = table_secretory_protein)
print('\n[分泌蛋白统计]', file = word_summary)


for sample_name in sample_all:
	stat = open(f'{sample_name}/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls', 'r')
	seq_num = 0
	for line in stat:
		if line[0:5] != '#name':
			seq_num += 1
			line = line.strip().split('\t')
			print(f'{sample_name}\t{line[0]}\t{report_num(line[1], 3)}\t{report_num(line[2])}\t{report_num(line[3], 3)}\t{report_num(line[4])}\t{report_num(line[5], 3)}\t{report_num(line[6])}\t{report_num(line[7], 3)}\t{report_num(line[8], 3)}', file = table_secretory_protein)
		if seq_num > 4:
			break
	stat.close()
	
	if seq_num == 0:
		print(f'{sample_name}\t-\t-\t-\t-\t-\t-\t-\t-\t-', file = table_secretory_protein)
	
	secretory_protein_num = int(os.popen(f'cat {sample_name}/6_SubcellularLocations/3_Secretory_Protein/secretoryprotein_number').readlines()[0].strip())
	print(f'{sample_name} 序列中 {secretory_protein_num} 条蛋白编码基因中存在分泌蛋白序列，占总蛋白编码基因数量的 {report_num(100*secretory_protein_num/orf_num[sample_name], 2)}%', file = word_summary)


table_secretory_protein.close()
print(f'表14 分泌蛋白预测结果统计（table_secretory_protein.xls），统计完毕')



#表 t3ss比对
table_t3ss = open('report_stat/table_t3ss.xls', 'w')
print('Seq ID\torf_name\tDescription\tScore\tis secreted', file = table_t3ss)

for sample_name in sample_all:
	stat = open(f'{sample_name}/6_SubcellularLocations/4_T3SS/T3SS.txt', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'Id' and  line[3] == 'true' :
			seq_num += 1
			print(f'{sample_name}\t{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}', file = table_t3ss)
		if seq_num > 5:
			break
	stat.close()
	if seq_num == 0:
		print(f'{sample_name}\t-\t-\t-\t-', file = table_t3ss)
table_t3ss.close()
print(f'表  t3ss比对 （table_t3ss.xls），统计完毕')



#==7


#表8 蛋白编码基因功能注释概述
table_gene_annoation = open('report_stat/table_gene_annoation_summary.xls', 'w')
print('Sample\tAnnotation in Database\tNo. Of Genes\t%', file = table_gene_annoation)

for sample_name in sample_all:
	NR_num = int(os.popen(f'cat {sample_name}/7_Annotation/1_NR/blastnr_number').readlines()[0].strip())
	print(f'{sample_name}\tNR\t{report_num(NR_num)}\t{report_num(100*NR_num/orf_num[sample_name], 4)}', file = table_gene_annoation)
	
	COG_num = int(os.popen(f'cat {sample_name}/7_Annotation/2_COG/COG_number').readlines()[0].strip())
	print(f'{sample_name}\teggNOG\t{report_num(COG_num)}\t{report_num(100*COG_num/orf_num[sample_name], 4)}', file = table_gene_annoation)
	
	KEGG_num = int(os.popen(f'cat {sample_name}/7_Annotation/3_KEGG/KEGG_number').readlines()[0].strip())
	print(f'{sample_name}\tKEGG\t{report_num(KEGG_num)}\t{report_num(100*KEGG_num/orf_num[sample_name], 4)}', file = table_gene_annoation)
	
	SP_num = int(os.popen(f'cat {sample_name}/7_Annotation/4_SwissProt/SP_num').readlines()[0].strip())
	print(f'{sample_name}\tSwiss-Prot\t{report_num(SP_num)}\t{report_num(100*SP_num/orf_num[sample_name], 4)}', file = table_gene_annoation)
	
	GO_num = int(os.popen(f'cat {sample_name}/7_Annotation/5_GO/GO_number').readlines()[0].strip())
	print(f'{sample_name}\tGO\t{report_num(GO_num)}\t{report_num(100*GO_num/orf_num[sample_name], 4)}', file = table_gene_annoation)
	TCDB_num = int(os.popen(f'cat {sample_name}/7_Annotation/6_TCDB/tcdb_number').readlines()[0].strip())
	print(f'{sample_name}\tTCDB\t{report_num(TCDB_num)}\t{report_num(100*TCDB_num/orf_num[sample_name], 4)}', file = table_gene_annoation)

	Pfam_num = int(os.popen(f'cat {sample_name}/7_Annotation/7_Pfam/pfam_number').readlines()[0].strip())
	print(f'{sample_name}\tPfam\t{report_num(Pfam_num)}\t{report_num(100*Pfam_num/orf_num[sample_name], 4)}', file = table_gene_annoation)

	PHI_num = int(os.popen(f'cat {sample_name}/7_Annotation/8_PHI/phi_number').readlines()[0].strip())
	print(f'{sample_name}\tPHI\t{report_num(PHI_num)}\t{report_num(100*PHI_num/orf_num[sample_name], 4)}', file = table_gene_annoation)

	MEROPS_num = int(os.popen(f'cat {sample_name}/7_Annotation/9_MEROPS/MEROPS_number').readlines()[0].strip())
	print(f'{sample_name}\tMEROPS\t{report_num(MEROPS_num)}\t{report_num(100*MEROPS_num/orf_num[sample_name], 4)}', file = table_gene_annoation)


table_gene_annoation.close()
print(f'表8 蛋白编码基因功能注释概述（table_gene_annoation_summary.xls），统计完毕')


#表9 eggNOG（COG）分类注释结果统计
table_eggNOG = open('report_stat/table_eggNOG_summary.xls', 'w')
print('COG categories\tcategories function\tORF number\t%', file = table_eggNOG)

stat = open(f'{sample_all[0]}/7_Annotation/2_COG/{sample_all[0]}.COG_summary.xls', 'r')
stat.readline()
COG_num = 0

for i in range(0, 25):
	line = stat.readline().strip().split('\t')
	print(f'{line[0]}\t{line[1]}\t{report_num(line[2])}\t{report_num(100*int(line[2])/orf_num[sample_all[0]], 4)}', file = table_eggNOG)
	COG_num += int(line[2])

print(f'-\tNot in eggNOG\t{orf_num[sample_all[0]] - COG_num}\t{report_num(100*(orf_num[sample_all[0]] - COG_num)/orf_num[sample_all[0]], 4)}', file = table_eggNOG)
stat.close()

table_eggNOG.close()
print(f'表9 eggNOG（COG）分类注释结果统计（table_eggNOG_summary.xls），统计完毕')


table_antismash = open('report_stat/table_antismash.xls', 'w')
print('SeqID\tRegion\tType\tFromt\tTo\tMost similar known cluster\tSimilarity', file = table_antismash)

for sample_name in sample_all:
	stat = open(f'{sample_name}/6_SubcellularLocations/5_antiSMASH/antismash.xls', 'r')
	seq_num=0
	for line in stat:
		line = line.strip().split('\t')
		if line[0] != 'SeqID':
			seq_num += 1
			print(f'{line[0]}\t{line[1]}\t{line[2]}\t{line[3]}\t{line[4]}\t{line[5]}\t{line[6]}', file = table_antismash)
		if seq_num > 5:
			break
	stat.close()
	if seq_num == 0:
		print(f'{sample_name}\t-\t-\t-\t-\t-\t-', file = table_antismash)
table_antismash.close()
print(f'表  antismash table_antismash.xls），统计完毕')

word_summary.close()

#图1-2在imag
#图3-图6 fastqc质量评估图
os.system(f'unzip -q {sample_all[0]}/1_RawData/fastQC/{sample_all[0]}_R1_T500_fastqc.zip -d report_stat/')
os.system(f'mv report_stat/{sample_all[0]}_R1_T500_fastqc/Images/per_base_quality.png report_stat/figure-per_base_quality.png')
os.system(f'mv report_stat/{sample_all[0]}_R1_T500_fastqc/Images/per_base_sequence_content.png report_stat/figure-per_base_sequence_content.png')
os.system(f'mv report_stat/{sample_all[0]}_R1_T500_fastqc/Images/per_sequence_gc_content.png report_stat/figure-per_sequence_gc_content.png')
os.system(f'mv report_stat/{sample_all[0]}_R1_T500_fastqc/Images/per_sequence_quality.png report_stat/figure-per_sequence_quality.png')
os.system(f'rm -rf report_stat/{sample_all[0]}_R1_T500_fastqc')
print(f'图2-图5 fastqc质量评估图，处理完毕')


#survey图
#os.system(f'cp {sample_all[0]}/survey/linear_plot.png report_stat/figure-survey_plot.png')

#os.system(f'cp /PERSONALBIO/work/genome/g00/ReportDemo/Tellseq/src/image/survey.example.png report_stat/survey.example.png')
#depthgc

os.system(f'cp {sample_all[0]}/3_Assembly/*depth_GC.png report_stat/figure-depth_gc.png')


#图7在imag
#图8样本双端插入的长度
os.system(f'cp {sample_all[0]}/1_RawData/SLFRead/{sample_all[0]}_T500_dist_mappedreads_same_cor_barcode_log10x.png  report_stat/figure-read_distance.png')
print(f'图8 样本双端插入的长度，处理完毕')
#图9 每个barcode对应的SLF数量
os.system(f'cp {sample_all[0]}/1_RawData/SLFRead/T500_SLFs_mass.png report_stat/figure-SLFs_mass.png')
print(f'图9 每个barcode对应的SLF数量，处理完毕')

#基因长度分布图
os.system(f'cp {sample_all[0]}/4_FunctionElements/1_gene/{sample_all[0]}.genelength.png report_stat/figure-genelength.png')


#基因岛+原噬菌体
os.system(f'cp {sample_all[0]}/5_SubSystem/4_Islandview/output_scaffold1/scaffold1.png report_stat/figure-islandview.png')
os.system(f'cp {sample_all[0]}/5_SubSystem/4_Islandview/island.vfdb.card.png report_stat/figure-island.vfdb.card.png')
os.system(f'cp {sample_all[0]}/5_SubSystem/4_Islandview/island.gene.png report_stat/figure-island.gene.png')
os.system(f'cp {sample_all[0]}/5_SubSystem/3_prophage/prophage.vfdb.card.png report_stat/figure-prophage.vfdb.card.png')



#图8 CAZy功能分类图
os.system(f'cp {sample_all[0]}/5_SubSystem/5_CAZy/CAZy.png report_stat/figure-CAZy.png')
print(f'图 CAZy功能分类图，处理完毕')

#图9 信号肽示例图
#os.system(f'cp /PERSONALBIO/work/genome/g00/ReportDemo/Tellseq/src/image/signalp_example.png report_stat/figure-signalp_example.png')

#次级代谢

#os.system(f'cp /PERSONALBIO/work/genome/g00/ReportDemo/Tellseq/src/image/antiSMASH.png report_stat/figure-antiSMASH.png')

##NR
os.system(f'cp {sample_all[0]}/{sample_all[0]}.summary.png report_stat/figure-annotation.summary.png ')
os.system(f'cp {sample_all[0]}/7_Annotation/1_NR/nr.species.png report_stat/figure-nr.species.png')

#图10 eggNOG注释结果图
os.system(f'cp {sample_all[0]}/7_Annotation/2_COG/COG.png report_stat/figure-eggNOG.png')
print(f'图 eggNOG注释结果图，处理完毕')

#图11、图12 KEGG注释结果图
os.system(f'cp {sample_all[0]}/7_Annotation/3_KEGG/KEGG.png report_stat/figure-KEGG.png')
print(f'图 KEGG注释结果图，处理完毕')

os.system(f'cp {sample_all[0]}/7_Annotation/3_KEGG/map/ko00190_Oxidative_phosphorylation*.png report_stat/figure-KEGG_pathway.png')
print(f'图 KEGG pathway 结果图，处理完毕')

#图13 GO注释结果图
os.system(f'cp {sample_all[0]}/7_Annotation/5_GO/GO.png report_stat/figure-GO.png')
print(f'图 GO注释结果图，处理完毕')


#图 TCDB, PHI
os.system(f'cp {sample_all[0]}/7_Annotation/6_TCDB/tcdb.png report_stat/figure-TCDB.png')
os.system(f'cp {sample_all[0]}/7_Annotation/6_TCDB/tcdb.subclass.png report_stat/figure-TCDB.subclass.png')

os.system(f'cp {sample_all[0]}/7_Annotation/8_PHI/phi.png report_stat/figure-PHI.png')

print(f'图 TCDB和PHI注释图，处理完毕')

##生成删除脚本，删除结果中的中间文件（不包含report）
print('\n生成脚本“rm_mv_file.sh”，用于删除中间文件（不包含 report_stat），以及重命名 COG -- eggNOG\n')
rm_sh = open('rm_mv_file.sh', 'w')
print('#删除中间文件', file = rm_sh)
print('#rm -rf report_stat', file = rm_sh)
print('rm */1_RawData/your_output*', file = rm_sh)
print('rm */2_HQData/list', file = rm_sh)
print('rm */3_Assembly/*Round*.fasta', file = rm_sh)
print('rm -rf */4_FunctionElements/1_gene/gm_temp', file = rm_sh)
print('rm -rf */4_FunctionElements/2_ncRNA/temp', file = rm_sh)
print('rm */4_FunctionElements/2_ncRNA/error.log', file = rm_sh)
print('rm */4_FunctionElements/2_ncRNA/trna_*', file = rm_sh)
print('rm */4_FunctionElements/3_CRISPRs/finder', file = rm_sh)
print('rm */4_FunctionElements/3_CRISPRs/table', file = rm_sh)
print('rm */4_FunctionElements/3_CRISPRs/url_view-source', file = rm_sh)
print('rm */4_FunctionElements/3_CRISPRs/nohup.out', file = rm_sh)
print('rm -rf */4_FunctionElements/4_Repeats/temp', file = rm_sh)
print('rm -rf */5_SubSystem/1_prophage/*.phages', file = rm_sh)
print('rm */5_SubSystem/1_prophage/*.e*', file = rm_sh)
print('rm */5_SubSystem/1_prophage/*.o*', file = rm_sh)
print('rm */5_SubSystem/1_prophage/nohup.out', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/url_address', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/*.fasta', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/*.gbf', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/*.gff*', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/*.tbl', file = rm_sh)
print('rm */5_SubSystem/2_Islandview/*.sqn', file = rm_sh)
print('rm */5_SubSystem/3_VFDB/blastp.out', file = rm_sh)
print('rm */5_SubSystem/4_CARD/*.detail', file = rm_sh)
print('rm */5_SubSystem/5_CAZy/cazy_draw', file = rm_sh)
print('rm */5_SubSystem/5_CAZy/Rplots.pdf', file = rm_sh)
print('rm */5_SubSystem/5_CAZy/*.cazy.family.stat.xls', file = rm_sh)
print('rm */5_SubSystem/5_CAZy/*.out', file = rm_sh)
print('rm */5_SubSystem/5_CAZy/cazy_draw', file = rm_sh)
print('rm -rf */6_SubcellularLocations/1_Signal/tmp', file = rm_sh)
print('rm */6_SubcellularLocations/1_Signal/signal_*', file = rm_sh)
print('rm -rf */6_SubcellularLocations/2_Tmhmm/TMHMM_*', file = rm_sh)
print('rm */6_SubcellularLocations/2_Tmhmm/tmhmm_raw.txt', file = rm_sh)
print('rm */6_SubcellularLocations/2_Tmhmm/tmhmm_number', file = rm_sh)
print('rm */6_SubcellularLocations/3_Secretory_Protein/secretoryprotein_number', file = rm_sh)   
print('rm */7_Annotation/1_NR/blastnr_number', file = rm_sh)
print('rm */7_Annotation/1_NR/*.blastnr_fmt0.out', file = rm_sh)
print('rm */7_Annotation/2_COG/Rplots.pdf', file = rm_sh)
print('rm */7_Annotation/2_COG/COG_draw', file = rm_sh)
print('rm */7_Annotation/2_COG/COG_number', file = rm_sh)
print('rm */7_Annotation/2_COG/*.COG_diamond.out', file = rm_sh)
print('rm */7_Annotation/2_COG/*.annotation.xls', file = rm_sh)
print('rm */7_Annotation/3_KEGG/Rplots.pdf', file = rm_sh)
print('rm */7_Annotation/3_KEGG/*.ko', file = rm_sh)
print('rm */7_Annotation/3_KEGG/KEGG_number', file = rm_sh)
print('rm */7_Annotation/3_KEGG/map/kegg.download.sh', file = rm_sh)
print('rm */7_Annotation/3_KEGG/map/getted_map.log', file = rm_sh)
print('rm */7_Annotation/3_KEGG/map/not_get_map.log', file = rm_sh)
print('rm */7_Annotation/3_KEGG/map/kegg_down_map.log', file = rm_sh)
print('rm */7_Annotation/3_KEGG/map/nohup.out', file = rm_sh)
print('rm */7_Annotation/4_SwissProt/SP_num', file = rm_sh)
print('rm */7_Annotation/4_SwissProt/*.swissprot_fmt0.out', file = rm_sh)
print('rm */7_Annotation/5_GO/Rplots.pdf', file = rm_sh)
print('rm */7_Annotation/5_GO/GO_number', file = rm_sh)
print('rm */7_Annotation/5_GO/GO_draw.txt', file = rm_sh)
print('rm */7_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF.go_slim.tmp', file = rm_sh)
print('rm */7_Annotation/5_GO/*.GO_annotation.xls.goslim.GAF', file = rm_sh)
print('rm */7_Annotation/5_GO/*.go_annotation', file = rm_sh)
print('rm */7_Annotation/5_GO/*.ec_num', file = rm_sh)
print('#重命名 COG -- eggNOG', file = rm_sh)
for sample_name in sample_all:
	print(f'mv {sample_name}/7_Annotation/2_COG/{sample_name}.COG_annotations.xls {sample_name}/7_Annotation/2_COG/{sample_name}.eggNOG_annotations.xls', file = rm_sh)
	print(f'mv {sample_name}/7_Annotation/2_COG/{sample_name}.COG_summary.xls {sample_name}/7_Annotation/2_COG/{sample_name}.eggNOG_summary.xls', file = rm_sh)
	print(f'mv {sample_name}/7_Annotation/2_COG/COG.pdf {sample_name}/7_Annotation/2_COG/eggNOG.pdf', file = rm_sh)
	print(f'mv {sample_name}/7_Annotation/2_COG/COG.png {sample_name}/7_Annotation/2_COG/eggNOG.png', file = rm_sh)
	print(f'mv {sample_name}/7_Annotation/2_COG {sample_name}/7_Annotation/2_eggNOG', file = rm_sh)

rm_sh.close()

##所有表格的合并结果，便于在一起观察，填写手动报告
print('所有表格的合并结果，便于在一起观察，填写手动报告，见 report_stat/table0-all_summary.xls\n')
table0 = open('report_stat/table0', 'w')
print('', file = table0)
table0.close()


