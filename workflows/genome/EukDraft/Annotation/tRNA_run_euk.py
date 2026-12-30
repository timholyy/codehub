#!/usr/bin/env python
#coding:utf8
#author:zhounan

from __future__ import division
import sys, os, re
from Bio import SeqIO
from time import ctime

if len(sys.argv) != 4:
    print ('python rRNA_run_new.py contigs name kingdom')
    print ('Kingdom: euk(真菌) arc(古菌) bac(细菌) mito(线粒体) chlo(叶绿体)')
    sys.exit()
contigs=sys.argv[1]
name=sys.argv[2]
kingdom=sys.argv[3]
if kingdom not in ['euk', 'arc', 'bac', 'mito', 'chlo']:
    print (u"the Kingdom input was wrong, it's name is not ['euk', 'arc', 'bac', 'mito', 'chlo']")
    sys.exit()
kingdom_arg={'euk': '', 'arc': '-A', 'bac': '-B', 'mito': '-O', 'chlo': '-O'}
print ('tRNA start time %s'%ctime())
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/tRNASCAN-SE/tRNAscan-SE-2.0/bin/tRNAscan-SE %s -f trna_type -o trna_result %s'%(kingdom_arg.get(kingdom), contigs))
#length
total_len=[];total_seq=''
fa=SeqIO.to_dict(SeqIO.parse('%s'%contigs, 'fasta'))
for x in fa.keys():
    total_seq+=str(fa[x].seq)
#gff3 file
opt_list=['##gff-version 3\n', '#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute\tSequence\n']
rm_type=['Pseudo', 'Undet'] # not need this type
trna_type=open('trna_type').read().strip().split('\n\n')
for x in range(3):
    for i, each in enumerate(trna_type):
        if len(re.findall(r'pseudogene', each)) == 1 or len(re.findall(r'Undet', each)) == 1:
            trna_type.pop(i)
#print (trna_type)
big_str=''
for i, each in enumerate(trna_type):
    big_str+='%s\n\n'%each
new_type=big_str.strip().split('\n')
for i, line in enumerate(new_type):
    if len(re.findall(r'intron', line)) == 1 or len(re.findall(r'Str:', line)) == 1:
        new_type.pop(i)
new_type.append('')
#print (new_type)
for i, line in enumerate(new_type):
    if line == '':
        n=i
        t_id=new_type[n-4].split('\t')[0].split(' ')[0].split('.')[0]
        num=str(divmod(n, 5)[0]+1)
        opt_id=t_id+'.trna'+num
        start=int(new_type[n-4].split('\t')[0].split(' ')[1].split('-')[0].split('(')[1])
        end=int(new_type[n-4].split('\t')[0].split(' ')[1].split('-')[1].split(')')[0])
        length=new_type[n-4].split('\t')[1].split(':')[1].split(' ')[1]
        t_type=new_type[n-3].split('\t')[0].split(' ')[1]
        Anti_codon=new_type[n-3].split('\t')[1].split(' ')[1]
        codon_at_trna_pos=new_type[n-3].split('\t')[1].split(' ')[3]
        codon_at_seq_pos=new_type[n-3].split('\t')[1].split(' ')[4].split('(')[1].split(')')[0]
        score=new_type[n-3].split('\t')[-1].split(' ')[-1].strip()
        t_seq=new_type[n-1].split(' ')[-1].strip()
        if start < end: #start end
            opt_list.append('%s\ttRNAscan-SE1.3.1\ttRNA\t%d\t%d\t%s\t+\t.\tgene=%s;tRNA_type=%s;Anti_codon=%s;length=%s;Anticodon_at_tRNA_sequence_position=%s;Anticodon_at_contig_sequence_position=%s\t%s\n'%(t_id, start, end, score, opt_id, t_type, Anti_codon, length, codon_at_trna_pos, codon_at_seq_pos, t_seq))
            total_len.append(int(length))
        elif start > end: #end start
            opt_list.append('%s\ttRNAscan-SE1.3.1\ttRNA\t%d\t%d\t%s\t-\t.\tgene=%s;tRNA_type=%s;Anti_codon=%s;length=%s;Anticodon_at_tRNA_sequence_position=%s;Anticodon_at_contig_sequence_position=%s\t%s\n'%(t_id, end, start, score, opt_id, t_type, Anti_codon, length, codon_at_trna_pos, codon_at_seq_pos, t_seq))
            total_len.append(int(length))

opt=open('%s.tRNA.gff3'%name,'w')
opt.writelines(opt_list)
opt.close()
#summary
opt_summary=open('%s.tRNA.summary'%name,'w')
opt_summary.write('#tRNA_Type\tCopy\tAverage_length(bp)\tTotal_length(bp)\t%% of genome\ntRNA\t%d\t%s\t%d\t%s\n'%(len(total_len), str(sum(total_len)/len(total_len)), sum(total_len), str(sum(total_len)/float(len(total_seq))*100) ) )
opt_summary.close()
print ('tRNA end time %s'%ctime())
