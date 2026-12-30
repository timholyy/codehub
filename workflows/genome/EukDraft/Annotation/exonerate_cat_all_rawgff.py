#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os,sys
from Bio import SeqIO
print ("该脚本用来整合exonerate预测产生的原始gff3格式文件")
if os.getcwd().split('/')[-1] != '5_Exonerate':
    print ("需要在5_Exonerate目录下运行该脚本")
    sys.exit()
opt_str=''
fasta=sys.argv[1]
#for x in os.walk('../3_RepeatSequence/').next()[2]:
#    if x.split('.')[-1] == 'masked':
#        fasta=x

os.system('cat /dev/null > Exonerate_output.txt')
for each in SeqIO.parse(fasta,"fasta"):
    #opt_str+='./raw_gff/%s.raw.gff '%each.id
    os.system('cat ./raw_gff/%s.raw.gff >> Exonerate_output.txt'%each.id)
#print opt_str
#os.system('cat %s> Exonerate_output.txt'%opt_str)
