#!/usr/bin/env python
#coding:utf8
#author:zhounan

from __future__ import division
import sys, os, csv
from Bio import SeqIO
from multiprocessing import Pool
from time import ctime

if len(sys.argv) != 3:
    print u'python ncRNA_run_v2.py contig name'
    sys.exit()
contig=sys.argv[1]
name=sys.argv[2]
print 'ncRNA start time %s'%ctime()
fasta=list(SeqIO.parse('%s'%contig,'fasta'))
id_list=[]
for x in range(len(fasta)):
    id_list.append(fasta[x].id)
    opt=open('%s'%fasta[x].id, 'w')
    SeqIO.write(fasta[x],opt,'fasta')
    opt.close()

def rfam(each):
    print '%s process start at %s'%(each, ctime())
    os.system('perl /PERSONALBIO/work/genome/g00/software/biosoftware/rfam/rfam_scan.pl -o %s.nc -blastdb /PERSONALBIO/work/genome/g00/software/biosoftware/rfam/Rfam.fasta /PERSONALBIO/work/genome/g00/software/biosoftware/rfam/Rfam.cm  %s'%(each, each) )
    print '%s process end at %s'%(each, ctime())
p=Pool(5)
for a in id_list:
    p.apply_async(rfam, args=(a,))
print 'Waiting for all subprocess done ...'
p.close()
p.join()
print 'All subprocess done !!!'
os.system('mkdir temp')
sp_file=''; nc_file=''
for x in range(len(id_list)):
    sp_file+='%s '%id_list[x]
    nc_file+='%s.nc '%id_list[x]
    os.system('mv %s temp/'%id_list[x])
    os.system('cat %s.nc|grep -v "^#" >> %s.ncRNA.gff3'%(id_list[x], name))
    os.system('mv %s.nc temp/'%id_list[x])


#os.system('mv %s temp/'%sp_file); os.system('cat %s|grep -v "^#" > %s.ncRNA.gff3'%(nc_file, name)); os.system('mv %s temp/'%nc_file)
lines=list(csv.reader(open('/PERSONALBIO/work/genome/g00/software/biosoftware/rfam/family_Rfam3.txt')))
family_Rfam3_dict={}
for a in lines:
    family_Rfam3_dict[a[0]]=a[-1]
opt_gff=['##gff-version 3\n#ID\tSource\tFeature\tStart\tEnd\tScore\tStrand\tFrame\tAttribute\tType\tSequence\n']
length=[];total_seq=''
fasta=SeqIO.to_dict(SeqIO.parse('%s'%contig,'fasta'))
for x in fasta.keys():
    total_seq+=str(fasta[x].seq)
msg=[x.strip() for x in open('%s.ncRNA.gff3'%name)]
opt_file=open('%s.ncRNA.gff3'%name,'w')
for x in range(len(msg)):
    nc_type=family_Rfam3_dict.get(msg[x].split('\t')[-1].split(';')[-2].split('=')[-1])
    if nc_type == "rRNA" or nc_type == "tRNA":
        continue
    nc_id=msg[x].split('\t')[0]
    start=int(msg[x].split('\t')[3])
    end=int(msg[x].split('\t')[4])
    length.append(end-start+1)
    if msg[x].split('\t')[6] == '+':
        opt_gff.append('%s\t%s\t%s\n'%(msg[x], nc_type, str(fasta[nc_id][start-1:end].seq) ) )
    elif msg[x].split('\t')[6] == '-':
        opt_gff.append('%s\t%s\t%s\n'%(msg[x], nc_type, str(fasta[nc_id][start-1:end].reverse_complement().seq) ) )
opt_file.writelines(opt_gff)
opt_file.close()
os.system('sed -i "s/similarity/ncRNA/g" %s.ncRNA.gff3'%name)
opt_summary=open('%s.ncRNA.summary'%name,'w')
if len(os.popen('grep -v "^#" %s.ncRNA.gff3'%name).readlines()) != 0:
    opt_summary.write('#ncRNA_Type\tCopy\tAverage_length(bp)\tTotal_length(bp)\t%% of genome\nncRNA\t%d\t%s\t%d\t%s\n'%(len(length), str(sum(length)/len(length)), sum(length), str(sum(length)/float(len(total_seq))*100) ) )
else:
    opt_summary.write('#ncRNA_Type\tCopy\tAverage_length(bp)\tTotal_length(bp)\t%% of genome\nncRNA\t0\t0\t0\t0\n')
opt_summary.close()
print 'ncRNA end time %s'%ctime()
