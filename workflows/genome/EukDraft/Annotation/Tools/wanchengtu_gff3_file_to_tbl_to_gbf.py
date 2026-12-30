#!/usr/bin/env python
#coding:utf8
#author:zhounan
"""
for generate genbank file
"""
from Bio import SeqIO
import sys, os, re
from pandas import Series
from time import sleep
from glob import glob

if len(sys.argv) != 4:
    print 'python %s contig name type(linear or circular)'%sys.argv[0]
    sys.exit()

contig=sys.argv[1]
name=sys.argv[2]
l_or_c=sys.argv[3] #type
for x in range(6):
    if len(glob('*.CDS.gff3')) and len(glob('*.rRNA.gff3')) and len(glob('*.tRNA.gff3')) == 1:
        orf_gff3_file=glob('*.CDS.gff3')[0]
        rRNA_gff3_file=glob('*.rRNA.gff3')[0]
        tRNA_gff3_file=glob('*.tRNA.gff3')[0]
        break
    else:
	print 'sleep 100s'
        sleep(100)

"""
preparing gff3 file
"""
try:
    gff3_msg=os.popen("cat %s %s %s |grep -v '^#' |grep -v '^$' |awk '{if($3!=\"gene\")print}' "%(orf_gff3_file, rRNA_gff3_file, tRNA_gff3_file)).readlines()
except Exception:
    print 'cds.gff3 rRNA.gff3 or tRNA.gff3 are not exist'
    sys.exit()
temp={}
for x in range(len(gff3_msg)):
    temp[int(gff3_msg[x].split('\t')[3])]=gff3_msg[x]

site_name=Series(temp)
site_name.to_csv('temp.gff3', index=False)
os.system("cat temp.gff3 |sed 's/\"//g' |grep -v '^$' > sort_all.gff3")
os.system('rm temp.gff3')

raw_gff3=open('sort_all.gff3').readlines()
once_gff3=[];contig_id_list=[]
for x in range(len(raw_gff3)):
    contig_id=raw_gff3[x].split('\t')[0]
    start=raw_gff3[x].split('\t')[3]
    end=raw_gff3[x].split('\t')[4]
    strand=raw_gff3[x].split('\t')[6]
    contig_id_list.append(contig_id)
    if strand == '+':
        once_gff3.append('%s\t%s\t%s'%(start, end, raw_gff3[x]))
    elif strand == '-':
        once_gff3.append('%s\t%s\t%s'%(end, start, raw_gff3[x]))

"""
preparing tbl file
"""
if len(set(contig_id_list)) == 1:#
    opt_tbl_list=['>Feature %s\n'%contig_id_list[0]]
    for x in range(len(once_gff3)):
        each_type=once_gff3[x].split('\t')[4]
        start=once_gff3[x].split('\t')[0]
        end=once_gff3[x].split('\t')[1]
        if each_type == 'CDS':
            gene_name=once_gff3[x].split('\t')[2]+'_'+once_gff3[x].split('\t')[-1].split(';')[0].replace('ID=cds','')
            opt_tbl_list.append('%s\t%s\tgene\n\t\t\tgene\t%s\n%s\t%s\tCDS\n\t\t\tgene\t%s\n\t\t\tcodon_start\t%s\n\t\t\ttransl_table\t%s\n\t\t\tproduct\tprotein\n'%(start, end, gene_name, start, end, gene_name, '1', '1'))
        if each_type == 'tRNA':
            trna_type=once_gff3[x].split('\t')[-2].split(';')[1].split('=')[1]
            trna_inference=once_gff3[x].split('\t')[3]
            anti_start=once_gff3[x].split('\t')[-2].split(';')[5].split('=')[-1].split('-')[0]
            anti_end=once_gff3[x].split('\t')[-2].split(';')[5].split('=')[-1].split('-')[1]
            anti_seq=once_gff3[x].split('\t')[-2].split(';')[2].split('=')[1].lower()
            anticodon='(pos:%s..%s,aa:%s,seq:%s)'%(anti_start, anti_end, trna_type, anti_seq)
            opt_tbl_list.append('%s\t%s\tgene\n\t\t\tgene\ttRNA-%s\n%s\t%s\ttRNA\n\t\t\tproduct\ttRNA-%s\n\t\t\tinference\tCOORDINATES: profile:%s\n\t\t\tanticodon\t%s\n'%(start, end, trna_type, start, end, trna_type, trna_inference, anticodon))
        if each_type == 'rRNA':
            rna_product=once_gff3[x].split('\t')[-1].split('=')[-1].strip()
            rna_type=once_gff3[x].split('\t')[-1].split(';')[0].split('=')[-1]
            opt_tbl_list.append('%s\t%s\tgene\n\t\t\tgene\t%s\n%s\t%s\trRNA\n\t\t\tproduct\t%s\n'%(start, end, rna_type, start, end, rna_product))
    opt_file=open('%s.tbl'%name,'w')
    opt_file.writelines(opt_tbl_list)
    opt_file.close()

#os.system('cp %s ./'%contig)
os.system("sed -i '1c >%s [gcode=1][topology=%s]' *.fasta"%(contig_id_list[0], l_or_c))
#os.system('/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/tbl2asn -i *.fasta -t /PERSONALBIO/Work/Mg/Mg02/script/island/template.sbt -b -f %s.tbl'%name)
os.system('/PERSONALBIO/Work/Mg/Mg01/software/linux64.tbl2asn -i *.fasta -t /PERSONALBIO/Work/Mg/Mg02/script/island/template.sbt -b -f %s.tbl'%name)
