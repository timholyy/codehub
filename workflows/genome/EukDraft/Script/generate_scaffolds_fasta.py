#!/usr/bin/env python
#coding:utf8
#author:zhounan

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame
import sys

if len(sys.argv) != 3:
    print "python %s input_fasta output_fasta"%sys.argv[0]
    sys.exit()

fa=sys.argv[1]
out=sys.argv[2]

column={'id':[], 'length':[]}
seqdict=SeqIO.to_dict(SeqIO.parse(fa,'fasta'))
for each in SeqIO.parse(fa,'fasta'):
    column.get('id').append(each.id)
    column.get('length').append(len(each.seq))

frame=DataFrame(column)
sort=frame.sort_values(by='length', ascending=False)
opt=open(out,'w')
for i,x in enumerate(sort.index):
    record=SeqRecord(seqdict[sort['id'][x]].seq, id='scaffold%s'%str(i+1), description='')
    SeqIO.write(record, opt, 'fasta')

opt.close()