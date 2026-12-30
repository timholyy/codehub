#!/usr/bin/env python
#coding:utf8
#author:zhounan

from multiprocessing import Pool
from Bio import SeqIO
import time
import os, sys, re

if len(sys.argv) != 4:
    print 'python %s input_marked_seq project_number sample_name'%sys.argv[0]
    sys.exit()

contig=sys.argv[1]
project_number=sys.argv[2]
sample_name=sys.argv[3]
try:
    os.walk(".").next()[1].index('ref') #./ref/ directory
    os.walk("./ref/").next()[2].index('all.faa') #./ref/all.faa file
except (ValueError, StopIteration):
    print '该目录下没有发现命名为"ref"的文件夹，并且在该文件夹内没有发现命名为"all.faa"的文件'
    print './ref/all.faa 该文件是下载好该物种的4个同源蛋白氨基酸序列，合并后的文件'
    sys.exit()

os.mkdir("marked_seq")
os.mkdir("raw_gff")
os.chdir("marked_seq")
contig_list=[]
for each in SeqIO.parse('../%s'%contig,'fasta'):
    if len(re.findall(r'scaffold|contig', each.id)) != 1:
        print "Warning: the input_marked_seq it's id is neither 'scaffold' nor 'contig' \n"
    SeqIO.write(each, open('%s'%each.id,'w'), 'fasta')
    contig_list.append(each.id)

os.chdir('../')
for every in contig_list:
    qsub_file=open('%s.job'%every,'w')
    qsub_file.write('#!/bin/sh\n#PBS -N %s-%s-exonerate\n#PBS -l nodes=1:ppn=1\n#PBS -q Batch1\ncd %s\n/PERSONALBIO/Work/Mg/Mg02/software/exonerate-2.2.0-x86_64/bin/exonerate --model protein2genome --showvulgar no --showalignment no --showquerygff no --showtargetgff yes --percent 70 --ryo "AveragePercentIdentity: %%pi\\n" ./ref/all.faa ./marked_seq/%s > ./raw_gff/%s.raw.gff\n'%(project_number,sample_name,os.getcwd(),every,every))
    qsub_file.close()
print "for i in *.job; do qsub $i; done"
