#!/usr/bin/python
import sys
from Bio import SeqIO
seq=SeqIO.to_dict(SeqIO.parse(sys.argv[1],'fasta'))
ot=open("%s"%sys.argv[3],'w')
for line in open(sys.argv[2]):
	line=line.strip().split('\t')
	ChrID=line[0]
	actual_id=int(line[1])-1
	start=actual_id-5
	end=actual_id+6
	seq_choose = seq[ChrID][start:end]
	seq_choose.id = line[0]+"_"+line[1] 
	seq_choose.description =''
	SeqIO.write(seq_choose,ot,'fasta')



