#!/usr/bin/env python
#coding:utf8
#author:zhounan

from __future__ import division
import sys, os
from Bio import SeqIO
from time import ctime

if len(sys.argv) != 4:
    print (u'python rRNA_run_new.py contigs name kingdom')
    print (u'Kingdom: euk(真菌) bac(细菌) mito(线粒体)')
    sys.exit()

contigs=sys.argv[1]
name=sys.argv[2]
kingdom=sys.argv[3]
if kingdom not in ['euk', 'bac', 'mito']:
    print (u"the Kingdom input was wrong, it's name is not ['euk', 'bac', 'mito']")
    sys.exit()

print ('rRNA start time %s'%ctime())
os.system('/PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/barrnap/bin/barrnap --kingdom %s --quiet %s > %s.rRNA.gff3'%(kingdom, contigs, name))
gff3_msg=os.popen('cat %s.rRNA.gff3'%name).readlines()
head=gff3_msg.pop(0)
#write gff3 message to gff3 file
opt_file=open('%s.rRNA.gff3'%name,'w')
opt_gff3=[]
title=['#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute\n']
opt_gff3.extend([head]); opt_gff3.extend(title); opt_gff3.extend(gff3_msg)
opt_file.writelines(opt_gff3)
opt_file.close()
#start end strand message
len_all=0
for each in SeqIO.parse('%s'%contigs,'fasta'):
    len_all+=len(each.seq)

fasta=SeqIO.to_dict(SeqIO.parse('%s'%contigs,'fasta'))
all_rRNA_seq=[]
for x in range(len(gff3_msg)):
    if gff3_msg[x].split('\t')[6] == '+':
        seq=fasta[gff3_msg[x].split('\t')[0]][int(gff3_msg[x].split('\t')[3])-1:int(gff3_msg[x].split('\t')[4])]
        seq.id=gff3_msg[x].split('\t')[8].split('=')[1].split(';')[0]+'_'+str(x+1)
        seq.description=gff3_msg[x].split('\t')[8].split('=')[2].strip()
        all_rRNA_seq.append(seq)
    elif gff3_msg[x].split('\t')[6] == '-':
        seq=fasta[gff3_msg[x].split('\t')[0]][int(gff3_msg[x].split('\t')[3])-1:int(gff3_msg[x].split('\t')[4])].reverse_complement()
        seq.id=gff3_msg[x].split('\t')[8].split('=')[1].split(';')[0]+'_'+str(x+1)
        seq.description=gff3_msg[x].split('\t')[8].split('=')[2].strip()
        all_rRNA_seq.append(seq)

opt_rRNA_fas=open('%s.rRNA.fas'%name,'w')
SeqIO.write(all_rRNA_seq, opt_rRNA_fas, 'fasta')
opt_rRNA_fas.close()

title='#rRNA_Type\tCopy\tAverage_length(bp)\tTotal_length(bp)\t%% of genome\n'
str_5S=''; str_16S=''; str_23S=''; str_5_8S=''; str_18S=''; str_28S=''; str_12S='';
#bac
if kingdom == 'bac':
    list_5S=[]; list_16S=[]; list_23S=[]
    for x in range(len(gff3_msg)):
        if gff3_msg[x].split('\t')[8].count('5S') != 0:
            list_5S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('16S') != 0:
            list_16S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('23S') != 0:
            list_23S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        else:
            pass 
    
    if list_5S != []:
        str_5S='5S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_5S), sum(list_5S)/len(list_5S), sum(list_5S), sum(list_5S)/len_all*100)
    elif list_5S == []:
        str_5S='5S rRNA\t0\t0\t0\t0\n'

    if list_16S != []:
        str_16S='16S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_16S), sum(list_16S)/len(list_16S), sum(list_16S), sum(list_16S)/len_all*100)
    elif list_16S == []:
        str_16S='16S rRNA\t0\t0\t0\t0\n'

    if list_23S != []:
        str_23S='23S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_23S), sum(list_23S)/len(list_23S), sum(list_23S), sum(list_23S)/len_all*100)
    elif list_23S == []:
        str_23S='23S rRNA\t0\t0\t0\t0\n'
    else:
        pass

    all_msg=[]
    all_msg.append(title); all_msg.append(str_5S); all_msg.append(str_16S); all_msg.append(str_23S)
    print (all_msg)
    #return all_msg
    
if kingdom == 'euk':
    list_5S=[]; list_5_8S=[]; list_18S=[]; list_28S=[]
    for x in range(len(gff3_msg)):
        if gff3_msg[x].split('\t')[8].count('5S') != 0:
            list_5S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('5.8S') != 0:
            list_5_8S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('18S') != 0:
            list_18S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('28S') != 0:
            list_28S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        else:
            pass 
    
    if list_5S != []:
        str_5S='5S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_5S), sum(list_5S)/len(list_5S), sum(list_5S), sum(list_5S)/len_all*100)
    elif list_5S == []:
        str_5S='5S rRNA\t0\t0\t0\t0\n'

    if list_5_8S != []:
        str_5_8S='5.8S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_5_8S), sum(list_5_8S)/len(list_5_8S), sum(list_5_8S), sum(list_5_8S)/len_all*100)
    elif list_5_8S == []:
        str_5_8S='5.8S rRNA\t0\t0\t0\t0\n'

    if list_18S != []:
        str_18S='18S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_18S), sum(list_18S)/len(list_18S), sum(list_18S), sum(list_18S)/len_all*100)
    elif list_18S == []:
        str_18S='18S rRNA\t0\t0\t0\t0\n'

    if list_28S != []:
        str_28S='28S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_28S), sum(list_28S)/len(list_28S), sum(list_28S), sum(list_28S)/len_all*100)
    elif list_28S == []:
        str_28S='28S rRNA\t0\t0\t0\t0\n'
    else:
        pass

    all_msg=[]
    all_msg.append(title); all_msg.append(str_5S); all_msg.append(str_5_8S); all_msg.append(str_18S); all_msg.append(str_28S)
    print (all_msg)
    #return all_msg

if kingdom == 'mito':
    list_12S=[]; list_16S=[]
    for x in range(len(gff3_msg)):
        if gff3_msg[x].split('\t')[8].count('12S') != 0:
            list_12S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        elif gff3_msg[x].split('\t')[8].count('16S') != 0:
            list_16S.append(int(gff3_msg[x].split('\t')[4])-int(gff3_msg[x].split('\t')[3])+1)
        else:
            pass 
    
    if list_12S != []:
        str_12S='12S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_12S), sum(list_12S)/len(list_12S), sum(list_12S), sum(list_12S)/len_all*100)
    elif list_12S == []:
        str_12S='12S rRNA\t0\t0\t0\t0\n'

    if list_16S != []:
        str_16S='16S rRNA\t%s\t%s\t%s\t%s\n'%(len(list_16S), sum(list_16S)/len(list_16S), sum(list_16S), sum(list_16S)/len_all*100)
    elif list_16S == []:
        str_16S='16S rRNA\t0\t0\t0\t0\n'
    else:
        pass

    all_msg=[]
    all_msg.append(title); all_msg.append(str_12S); all_msg.append(str_16S)
    print (all_msg)
    #return all_msg

#result={'bac': bac_summary, 'euk': euk_summary, 'mito': mito_summary}
opt_rRNA_summary=open('%s.rRNA.summary'%name, 'w')
opt_rRNA_summary.writelines(all_msg)
opt_rRNA_summary.close()
print ('rRNA end time %s'%ctime())
