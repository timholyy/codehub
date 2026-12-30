#!/usr/bin/env python
#coding:utf8
#author:zhounan

from __future__ import division
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Alphabet import generic_protein
from Bio.Alphabet import IUPAC
from multiprocessing import Pool
import os, sys, re, time, glob

def all_gff3(msg): #从all_gff3文件中提取gff3格式内容
    gene_predicition_round_list=[]
    for each in msg:
        if each.split('#')[0] != '':
            gene_predicition_round_list.append(each)
    return gene_predicition_round_list

def all_fa(msg): #从all_gff3文件中提取蛋白序列并生成fasta格式文件
    fasta_list=[]
    pr=[]
    des=[]
    for i, each in enumerate(msg):
        if each.split('# protein sequence = [')[0] == '':
            pr.append(i)
        if each.split('# end gene ')[0] == '':
            des.append(i)
    for x in range(len(pr)):
        pr_id=msg[des[x]].split('# end gene ')[1].strip()
        pr_str=msg[pr[x]].split('# protein sequence = [')[1].split(']')[0].strip()
        for n in range(pr[x]+1, des[x]):
            pr_str+=msg[n].split('# ')[1].strip().split(']')[0]
        record=SeqRecord(Seq(str(pr_str), generic_protein), id=pr_id, description=pr_id)
        fasta_list.append(record)
    return fasta_list

def blast(fa): #上一步生成的fasta格式文件与SP数据库做blast
    os.system('/PERSONALBIO/work/genome/g00/software/local/bin/diamond blastp --query %s --db /PERSONALBIO/work/genome/g01/database/Fungi/SwissProt/diamond/uniprot_sprot --out swiss_fmt0_blast.out --evalue 1e-6 --max-target-seqs 1 --id 30 --query-cover 80 --subject-cover 80 --outfmt 0 --threads 8 --log '%fa)
    os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/fmt0_blast_parser.pl swiss_fmt0_blast.out swiss_blast.result')

def gene_list(result): #将blast的比对结果进行筛选得到list
    need_id=[]
    for x in range(11):
        for i, each in enumerate(result):
            seq_id=each.split('\t')[0]
            query_length=int(each.split('\t')[2])
            hit_length=int(each.split('\t')[7])
            aln_length=int(each.split('\t')[10])
            identity=float(each.split('\t')[11])
            if aln_length/hit_length > 0.95-x/100 and aln_length/query_length > 0.95-x/100 and identity > 70-4*x :
                need_id.append(result.pop(i))
            else:
                pass
        if len(need_id) > 950 :
            break
        else:
            pass
    return need_id

def single_copy_gene(name):
    print ('%s process start at %s'%(name, time.ctime()))
    if glob.glob('../1_BUSCO/run_*/single_copy_busco_sequences/*.faa') != []:
        single_copy_list=glob.glob('../1_BUSCO/run_*/single_copy_busco_sequences/*.faa')
    else:
        print ("没有找到BUSCO预测结果当中的单拷贝蛋白'single_copy_busco_sequences'")
        sys.exit()
    all_file=''
    for each in single_copy_list:
        all_file+='%s '%each
    single_copy_protein=os.popen('cat %s '%all_file)
    opt_file=open('BUSCO_single_copy_protein.faa','w')
    opt_list=[]
    for i, each in enumerate(SeqIO.parse(single_copy_protein, 'fasta')):
        new_id=each.id.split(':')[0]
        new_desc=each.id.split(':')[2]+':'+each.id.split(':')[3]
        record=SeqRecord(Seq(str(each.seq), generic_protein), id=new_id, description=new_desc)
        opt_list.append(record)
    SeqIO.write(opt_list, opt_file, 'fasta')
    print ('%s process end at %s'%(name, time.ctime()))

def split_scaffold(name):
    pass


if len (sys.argv) != 5:
    print ('python %s marked_seq protein_training sample_name times'%sys.argv[0])
    sys.exit()

marked_seq=sys.argv[1]
protein=sys.argv[2]
sample_name=sys.argv[3]
times=sys.argv[4]
#generate single copy gene
#p=Pool(1)
#p.apply_async(single_copy_gene, args=(sample_name,))
#print 'Waiting for all subprocess done ...'
#p.close()
#p.join()
#print 'All subprocess done !!!'
x=times
os.mkdir('Augustus_Train_times_%s'%x)
os.chdir('Augustus_Train_times_%s'%x)
os.system('python2 /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Augustus_Train_201.py %s ../%s %s_R%s &> R%s_train.log'%(marked_seq, protein, sample_name, x, x) )
os.system('python2 /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Augustus_species_para_script.py %s_R%s %s'%(sample_name, x, marked_seq) )
msg=os.popen('cat all.gff3').readlines()
gff3=open('gene_predicition_R%s.gff3'%x,'w')
gff3.writelines(all_gff3(msg))
gff3.close()
SeqIO.write(all_fa(msg), open('%s_R%s.fa'%(sample_name, x),'w'), 'fasta')
blast('%s_R%s.fa'%(sample_name, x))
result=os.popen('cat swiss_blast.result').readlines()
result.pop(0)
id_file=open('gene_step%s.list'%x,'w')
id_file.writelines(gene_list(result))
id_file.close()
step_list=[y.strip() for y in os.popen("cat gene_step%s.list |awk '{print $1}'"%x).readlines()]
gene=open('gene_step%s.fa'%x,'w')
gene_step_list=[]
for seq in SeqIO.parse('%s_R%s.fa'%(sample_name, x),'fasta'):
    if seq.id in set(step_list):
        gene_step_list.append(seq)
SeqIO.write(gene_step_list, gene, 'fasta')
time.sleep(60)
