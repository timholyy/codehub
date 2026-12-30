#!/usr/bin/env python
#coding:utf8
#author:zhounan

from Bio import SeqIO
import sys

if len(sys.argv) != 2:
    print u'需要输入文件名这个参数，输出文件与输入文件名相同，能够将核酸序列中的小写字母改成大写字母'
    sys.exit()
name=sys.argv[1]
seq_opt=[]
seq_l=list(SeqIO.parse('%s'%name,'fasta'))
seq_d=SeqIO.to_dict(SeqIO.parse('%s'%name,'fasta'))
for a in seq_l:
    ot=seq_d['%s'%a.id][:].upper()
    ot.id=a.id
    ot.description=a.description
    seq_opt.append(ot)
opt=open('%s'%name,'w')
SeqIO.write(seq_opt,opt,'fasta')
