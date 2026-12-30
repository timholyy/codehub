#!/usr/bin/env python
# coding:utf8
# author:zhounan

import os, sys
from glob import glob

# from Bio import SeqIO

if len(sys.argv) != 3:
    print 'python %s name project_number' % sys.argv[0]
    print 'mkdir 9_EVM and running in this directory'
    sys.exit()

name = sys.argv[1]
project_number = sys.argv[2]

# 第一步检查各个注释结果的文件是否存在
gff3_file_list = []

augustus_final_times = filter(lambda x: x.count('Augustus_Train_times') == 1, os.walk('../4_Augustus').next()[1])[-1]
augustus_gff3_file = glob('../4_Augustus/%s/gene_predicition_R*.gff3' % augustus_final_times)
if len(augustus_gff3_file) == 1:
    gff3_file_list.append(augustus_gff3_file[0])
    print "\naugustus result gff3 file is exist"

snap_gff3_file = glob('../6_SNAP/SNAP_*.gff3')
if len(snap_gff3_file) == 1:
    gff3_file_list.append(snap_gff3_file[0])
    print "SNAP result gff3 file is exist"

glimmer_gff3_file = glob('../7_Glimmer/Glimmer_*.gff3')
if len(glimmer_gff3_file) == 1:
    gff3_file_list.append(glimmer_gff3_file[0])
    print "Glimmer result gff3 file is exist"

exonerate_txt_file = glob('../5_Exonerate/Exonerate_output.txt')
if len(exonerate_txt_file) == 1:
    gff3_file_list.append(exonerate_txt_file[0])
    print "Exonerate result txt file is exist"

# add PASA result...
# cat LEdodesGGTrinity.pasa_assemblies.gff3 > transcript_alignments.gff3
pasa_gff3_file = glob('../8_PASA/*.pasa_assemblies.gff3')
if len(pasa_gff3_file) == 1:
    gff3_file_list.append(pasa_gff3_file[0])
    print "PASA result gff3 file is exist"

if len(gff3_file_list) != 5:
    print "one of the need gff3 or txt file is not exist\nplease check the gff3 file"
    sys.exit()
else:
    pass

if len(glob('../3_RepeatSequence/chr.*.masked')) != 1:
    print "RepeatSequence chr.*.masked not found in '../3_RepeatSequence/' directory\nplease check the '../3_RepeatSequence/' directory"
    sys.exit()
else:
    os.system('cp ../3_RepeatSequence/chr.*.masked ./')
    fasta_file = glob('chr.*.masked')[0]
contig_id_list = [x.strip() for x in os.popen("grep '>' %s |sed 's/>//g' " % fasta_file)]

# 第二步修改文件格式
os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl %s > augustus.evm.gff3' %
    augustus_gff3_file[0])
os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/SNAP_to_GFF3.pl %s > snap.evm.gff3' %
    snap_gff3_file[0])
os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/glimmerHMM_to_GFF3.pl %s > glimmerHMM.evm.gff3' %
    glimmer_gff3_file[0])
os.system('cat augustus.evm.gff3 snap.evm.gff3 glimmerHMM.evm.gff3 > gene_predictions.gff3')
os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/misc/Exonerate_to_evm_gff3.pl %s > exonerate.evm.gff3' %
    exonerate_txt_file[0])
# pasa
os.system(
    'cat %s > transcript_alignments.gff3; perl -p -i -e \'s/^#.*//s\' transcript_alignments.gff3' % pasa_gff3_file[0])

# 统计上面四种方法没有注释到蛋白编码基因的序列名称
gene_prediction_contigs = set(
    [x.strip() for x in os.popen("cat gene_predictions.gff3 |grep -v '^$' |awk '{print $1}' ").readlines()])
protein_prediction_contigs = set(
    [x.strip() for x in os.popen("cat exonerate.evm.gff3 |grep -v '^$' |awk '{print $1}' ").readlines()])
transcript_prediction_contigs = set(
    [x.strip() for x in os.popen("cat transcript_alignments.gff3 |grep -v '^$' |awk '{print $1}' ").readlines()])

all_prediction_contigs = gene_prediction_contigs.union(protein_prediction_contigs).union(
    transcript_prediction_contigs)  # 取并集
not_prediction_contigs = set(contig_id_list) - all_prediction_contigs  # 取差集，即选取没有注释到蛋白的contig序列的名称

if len(not_prediction_contigs) == len(contig_id_list):
    print "显示全部序列均未注释得到结果，可能是%s文件的序列id和'gene_predictions.gff3'及'exonerate.evm.gff3'的序列id不对应，请检查这三个文件\n或者是因为 augustus, snap, glimmer, exonerate其中之一的注释结果出现问题" % (
        fasta_file)
    sys.exit()

os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/partition_EVM_inputs.pl --genome ./chr.*.masked --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --transcript_alignments transcript_alignments.gff3 --segmentSize 10000000 --overlapSize 10000 --partition_listing %s_evm.list' % name)  # 这一步产生fasta文件的各个拼接序列的文件夹

weight = open('%s.weight.txt' % name, 'w')
weight.write(
    'ABINITIO_PREDICTION\tAugustus\t2\n' +
    'ABINITIO_PREDICTION\tSNAP\t2\n' +
    'ABINITIO_PREDICTION\tGlimmerHMM\t1\n' +
    'PROTEIN\texonerate\t5\n' +
    'TRANSCRIPT\tassembler-Trinity\t7\n')
weight.close()

os.system(
    'perl /PERSONALBIO/Work/Mg/Mg02/software/EVidenceModeler-1.1.1/EvmUtils/write_EVM_commands.pl --genome %s --gene_predictions gene_predictions.gff3 --protein_alignments exonerate.evm.gff3 --transcript_alignments transcript_alignments.gff3 --weight %s/%s.weight.txt --output_file_name %s.EVM.out --partitions %s_evm.list > %s_command.list' % (
        fasta_file, os.getcwd(), name, name, name, name))  # 用于基因组整合分析的运行文件: ${name}_command.list

# /home/D05/soft/fungi_Eukarya/EVidenceModeler_2015/EvmUtils/execute_EVM_commands.pl ${name}_command.list这一步在运行时是逐条序列进行基因组整合，速度很慢，所以需要进行改进

# 实际上运行的脚本都存在${name}_command.list文件中
# 删除未预测到蛋白编码基因的序列的文件夹
not_file = open('not_prediction_contigs_name.txt', 'w')
not_file.write('这些序列通过四种蛋白预测方法均未得到蛋白编码基因\n并删除这些以序列为名称的文件夹\n序列名称如下:\n')

for x in not_prediction_contigs:
    not_file.write('%s\t' % x)
    os.system("rm -rf %s" % x)
not_file.write('\n一共删除%d个以序列为名称的文件夹\n' % len(not_prediction_contigs))
not_file.close()
# 在${name}_command.list中取出有预测结果的那些序列进行预测
new_list = open('%s_command_new.list' % name, 'w')

for each in os.popen('cat %s_command.list' % name).readlines():
    idname = each.split(' ')[-1].split('/')[-2]
    if idname in all_prediction_contigs:
        new_list.write(each)
new_list.close()
# %s_evm.list
new_list = open('%s_evm_new.list' % name, 'w')

for each in os.popen('cat %s_evm.list' % name).readlines():
    idname = each.split('\t')[0]
    if idname in all_prediction_contigs:
        new_list.write(each)
new_list.close()
os.mkdir('command_list_jobs')
os.chdir('command_list_jobs')

for line in os.popen('cat ../%s_command_new.list' % name):
    idname = line.split(' ')[-1].split('/')[-2]
    qsub_file = open('%s.job' % idname, 'w')
    qsub_file.write(
        '#!/bin/sh\n#PBS -N %s-%s-evidence_modeler\n#PBS -l nodes=1:ppn=1\n#PBS -q Batch1\ncd %s/../\n%s\n' % (
            project_number, name, os.getcwd(), line))
    qsub_file.close()
if len(all_prediction_contigs) == len(os.popen('cat ../%s_command_new.list' % name).readlines()):
    print '共%d条拼接序列均在%s_command_new.list文件中提交结果进行预测' % (len(contig_id_list), name)
print '可进入"command_list_jobs"文件夹，通过如下shell命令提交任务到集群当中'
print 'for i in *.job; do qsub $i; done'

# 通过每个文件夹内的log文件观察是否是正常结束的任务而不是中途出现的退出
