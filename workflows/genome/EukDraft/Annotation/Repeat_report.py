#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os, sys, re
from Bio import SeqIO

contig_id_list=[]
for x in SeqIO.parse('./temp/scaffold.fasta','fasta'):
    contig_id_list.append(x.id)

if os.popen('grep "discovery complete:" ./temp/list3').read().split(' ')[2] == '0':
    #print 'RepeatModeler 未发现 Discovery complete: 的结果'
    gff_list=['##gff-version 3\n##sequence-region scaffold.fasta\n#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute(library_id library_start library_end)\n']
    for each in contig_id_list:
        gff_list.extend(os.popen("cat ./temp/scaffold.fasta.out.gff |awk '{if($1==\"%s\")print}'"%each).readlines())
    gff3_file=open('scaffold.fasta.out.gff3','w')
    gff3_file.writelines(gff_list)
    gff3_file.close()
    os.system('mkdir -p RepeatMasker')
    os.system('cp ./temp/scaffold.fasta RepeatMasker')
    os.system('cp scaffold.fasta.out.gff3 ./temp/scaffold.fasta.masked ./temp/scaffold.fasta.out ./temp/scaffold.fasta.tbl ./RepeatMasker')
    os.system('rm *.gff3')
    os.system('cp ./temp/scaffold.fasta.masked ./')
    readme=open('Readme.txt','w')
    readme.write('RepeatMasker的预测结果放在RepeatMasker文件夹下。\n其中“scaffold.fasta”文件为拼接结果的scaffold序列文件，“scaffold.fasta.masked”文件为利用RepeatMasker预测重复序列后得到的scaffold序列文件，其中预测到的重复序列用模糊碱基“N”进行代替\n“scaffold.fasta.out.gff3”文件是通过RepeatMasker预测重复序列后得到的重复序列在scaffold序列当中的位置及重复序列类型的具体信息，“scaffold.fasta.tbl”文件是通过RepeatMasker预测重复序列后的统计结果\n')
    readme.close()

elif os.popen('grep "Discovery complete:" ./temp/list3').read().split(' ')[2] != '0':
    #print 'RepeatModeler 预测得到 Discovery complete: 结果，继续运行RepeatMasker再次基于数据库预测重复序列'
    gff_list=['##gff-version 3\n##sequence-region scaffold.fasta\n#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute(library_id library_start library_end)\n']
    for each in contig_id_list:
        gff_list.extend(os.popen("cat ./temp/scaffold.fasta.out.gff |awk '{if($1==\"%s\")print}'"%each).readlines())
    gff3_file=open('scaffold.fasta.out.gff3','w')
    gff3_file.writelines(gff_list)
    gff3_file.close()
    gff_masked_list=['##gff-version 3\n##sequence-region scaffold.fasta.masked\n#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute(library_id library_start library_end)\n']
    for each in contig_id_list:
        gff_masked_list.extend(os.popen("cat ./temp/scaffold.fasta.masked.out.gff |awk '{if($1==\"%s\")print}'"%each).readlines())
    gff3_marked_file=open('scaffold.fasta.masked.out.gff3','w')
    gff3_marked_file.writelines(gff_masked_list)
    gff3_marked_file.close()
    os.system('mkdir -p RepeatMasker')
    os.system('cp ./temp/scaffold.fasta RepeatMasker')
    os.system('cp scaffold.fasta.out.gff3 ./temp/scaffold.fasta.masked ./temp/scaffold.fasta.out ./temp/scaffold.fasta.tbl ./RepeatMasker')
    os.system('mkdir RepeatModler')
    os.system('cp scaffold.fasta.masked.out.gff3 ./temp/scaffold.fasta.masked.masked ./temp/scaffold.fasta.masked.out ./temp/scaffold.fasta.masked.tbl ./temp/RM_*/consensi.fa.classified ./RepeatModler')
    os.system('rm *.gff3')
    os.system('cp ./temp/scaffold.fasta.masked.masked ./')
    readme=open('Readme.txt','w')
    readme.write('RepeatMasker及RepeatModler软件的预测结果均放在result_file文件夹下。\n其中在RepeatMasker文件夹内“scaffold.fasta”文件为拼接结果的scaffold序列文件，“scaffold.fasta.masked”文件为利用RepeatMasker预测重复序列后得到的scaffold序列文件，其中预测到的重复序列用模糊碱基“N”进行代替\n“scaffold.fasta.out.gff3”文件是通过RepeatMasker预测重复序列后得到的重复序列在scaffold序列当中的位置及重复序列类型的具体信息，“scaffold.fasta.tbl”文件是通过RepeatMasker预测重复序列后的统计结果\n')
    readme.write('RepeatModler软件以以“scaffold.fasta.masked”文件构建library，在RepeatMasker文件夹内，得到的library结果文件为“consensi.fa.classified”文件内包含一些该物种的从头预测的重复序列，之后以该文件作为RepeatMasker软件的library再对“scaffold.fasta.masked”序列进行重复序列分析\n“scaffold.fasta.masked.masked”文件为再次利用RepeatMasker预测重复序列后得到的scaffold序列文件，其中预测到的重复序列再次用模糊碱基“N”进行代替\n“scaffold.fasta.masked.out.gff3”文件是再次通过RepeatMasker预测重复序列后得到的重复序列在scaffold序列当中的位置及重复序列类型的具体信息，“scaffold.fasta.masked.tbl”文件是再次通过RepeatMasker预测重复序列后的统计结果\n')
    readme.close()
