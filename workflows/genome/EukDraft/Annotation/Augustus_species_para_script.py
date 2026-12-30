#!/usr/bin/env python
#coding:utf8
#author:zhounan

from multiprocessing import Pool
from Bio import SeqIO
import time
import os, sys, re

if len(sys.argv) != 3:
    print ('python %s species marked_seq'%sys.argv[0])
    sys.exit()

species=sys.argv[1]
contig=sys.argv[2]
contig_list=[]
for each in SeqIO.parse('%s'%contig,'fasta'):
    if len(re.findall(r'scaffold|contig', each.id)) != 1:
        print ("Warning: the input_marked_seq it's id is neither 'scaffold' nor 'contig' \n")
    SeqIO.write(each, open('%s'%each.id,'w'), 'fasta')
    contig_list.append(each.id)

def augustus(name):
    print ('%s process start at %s'%(name, time.ctime()))
    os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/bin/augustus --species=%s --gff3=on --uniqueGeneId=true --genemodel=complete %s > %s.gff3'%(species, name, name))
    print ('%s process end at %s'%(name, time.ctime()))

p=Pool(10)
for every in contig_list:
    p.apply_async(augustus, args=(every,))
print ('Waiting for all subprocess done ...')
p.close()
p.join()
print ('All subprocess done !!!')
# scaffold 过多会导致构造的命令长度超出系统限制
#gff3_file=''
#fna_file=''
#for x in contig_list:
#    gff3_file+='%s.gff3 '%x
#    fna_file+='%s '%x
#os.system('cat %s >> all.gff3'%gff3_file)
#os.mkdir('contig_list')
#os.system('mv %s contig_list/'%gff3_file)
#os.system('mv %s contig_list/'%fna_file)
os.system('mkdir contig_list')
os.system('> all.gff3')

for x in contig_list:
    gff3_file='%s.gff3 '%x
    fna_file='%s '%x
    os.system('cat %s >> all.gff3'%gff3_file)
    os.system('mv %s contig_list/'%gff3_file)
    os.system('mv %s contig_list/'%fna_file)    
