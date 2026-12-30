#!/usr/bin/env python
#coding:utf8
#author:zhounan

import sys, os

if len(sys.argv) != 3:
    print ('python %s name.gff3 name.rename.gff3'%(sys.argv[0]))
    sys.exit()

raw_gff3=sys.argv[1]
rename_gff3=sys.argv[2]
raw_file=open(raw_gff3)
#msg=raw_file.readlines()
rename_file=open(rename_gff3,'w')
cds_num=0
for i, line in enumerate(raw_file):
    if line.strip() != '':
        head_msg=line.split('ID=')[0]
        contig_id=line.split('\t')[0]
        seq_type=line.split('\t')[2]
        gene_number=line.strip().split('.')[-1]
        if seq_type == 'gene':
            attribute='ID=%s.g%s\n'%(contig_id, gene_number) # ID=scaffold1.g1
            rename_file.write('%s%s'%(head_msg, attribute))
        elif seq_type == 'mRNA':
            attribute='ID=%s.t%s;Parent=%s.g%s\n'%(contig_id, gene_number, contig_id, gene_number) # ID=scaffold1.t1;Parent=scaffold1.g1
            rename_file.write('%s%s'%(head_msg, attribute))
        elif seq_type == 'exon':
            exon_name=line.split(';')[0].split('.')[-1]
            attribute='ID=%s.t%s.%s;Parent=%s.t%s\n'%(contig_id, gene_number, exon_name, contig_id, gene_number) # ID=scaffold1.t1.exon1;Parent=scaffold1.t1
            rename_file.write('%s%s'%(head_msg, attribute))
        elif seq_type == 'CDS':
            cds_num+=1
            attribute='ID=%s.t%s.cds%d;Parent=%s.t%s\n'%(contig_id, gene_number, cds_num, contig_id, gene_number) # ID=scaffold1.t1.cds1;Parent=scaffold1.t1
            rename_file.write('%s%s'%(head_msg, attribute))
    else:
        cds_num=0
        head_msg=line
        rename_file.write(head_msg)
raw_file.close()
rename_file.close()
