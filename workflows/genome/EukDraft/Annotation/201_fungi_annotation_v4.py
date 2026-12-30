#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os, sys
if len(sys.argv) != 3:
    print "python %s protein_file sample_name"%sys.argv[0]
    sys.exit()

protein=sys.argv[1]
sample=sys.argv[2]

if os.getcwd().split('/')[-1] != '11_Annotation':
    print "需要建立一个名为\t'11_Annotation'\t的目录，在该目录下运行真菌蛋白序列的注释"
    sys.exit()
os.system('mkdir 1_NR 2_KOG 3_KEGG 4_SwissProt 5_GO 6_CAZy')
nr=open('1_NR.sh','w')
nr.write('#!/bin/sh\n#PBS -l nodes=1:ppn=8\n#PBS -q Batch1\ncd $PBS_O_WORKDIR\ncd 1_NR\n/PERSONALBIO/Work/Mg/Mg01/anaconda2/bin/diamond blastp --query ../%s --db /PERSONALBIO/Work/Mg/Mg01/database/nr/Eukaryota/Eukaryota --out %s.blastnr_fmt0.blast --evalue 1e-6 --max-target-seqs 1 --outfmt 0 --threads 16 --salltitles\nperl ~Mg02/bin/xml_blast_parser.pl %s.blastnr_fmt0.blast %s.blastnr_fmt0.result.xls\nsed -i \'s/\\x01/ /g\' %s.blastnr_fmt0.result.xls\ncat %s.blastnr_fmt0.result.xls |awk \'NR>1{print $1}\' |sort |uniq |wc -l > blastnr_number\n'%(protein, sample, sample, sample, sample, sample) )
nr.close()
kog=open('2_KOG_5_GO.sh','w')
kog.write('#!/bin/sh\n#PBS -l nodes=1:ppn=4\n#PBS -q Batch1\ncd $PBS_O_WORKDIR\ncd 2_KOG\npython /PERSONALBIO/Work/Mg/Mg01/database/eggNOG/eggNOG_euk/diamond_toKOG_db.py ../%s %s\nRscript /PERSONALBIO/Work/Mg/Mg01/database/eggNOG/eggNOG_euk/KOG_plot2.R KOG_draw\ncd ../5_GO\nperl /PERSONALBIO/Work/Genome/G08/Script/GO_annotation.pl ../2_KOG/%s.annotation.xls %s /PERSONALBIO/Work/Genome/G08/Database/Eggnog2GO/Fungi.go /PERSONALBIO/Work/Genome/G08/Database/Eggnog2GO/Fungi_GO_annotations.xls\nRscript /PERSONALBIO/Work/Mg/Mg01/software/GO/GO_plot.R GO_draw.txt\ncut -f 1 %s.GO_annotation.xls |awk \'NR>1{print $1}\'|sort |uniq |wc -l > GO_number\n'%(protein, sample, sample, sample ,sample) )
kog.close()
sp=open('4_SwissProt.sh','w')
sp.write('#!/bin/sh\n#PBS -l nodes=1:ppn=8\n#PBS -q Batch1\ncd $PBS_O_WORKDIR\ncd 4_SwissProt\nblastp -query ../%s -db /PERSONALBIO/Work/Mg/Mg01/database/SwissProt/copyright_2018_03_28/uniprot_sprot -out %s.swiss_fmt0.blast -evalue 1e-6 -num_descriptions 1 -outfmt 0 -num_threads 16\nperl ~Mg02/bin/xml_blast_parser.pl %s.swiss_fmt0.blast %s.swiss_fmt0.result.xls\ncat %s.swiss_fmt0.result.xls |awk \'NR>1{print $1}\' |sort |uniq |wc -l > sp_number\n'%(protein, sample, sample, sample, sample) )
sp.close()
cazy=open('6_CAZy.sh','w')
cazy.write('#!/bin/sh\n#PBS -l nodes=1:ppn=4\n#PBS -q Batch1\ncd $PBS_O_WORKDIR\ncd 6_CAZy\nperl /PERSONALBIO/Work/Mg/Mg02/script/CAZY/cazy_stream.pl -i ../%s -o %s\n'%(protein, sample) )
cazy.close()
print 'for i in *.sh; do qsub $i; done'
