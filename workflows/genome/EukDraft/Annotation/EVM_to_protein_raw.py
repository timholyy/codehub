#!/usr/bin/env python
#coding:utf8
#author:zhounan
#modify:huyao
import os, sys, re
from glob import glob
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

if len(sys.argv) != 3:
    print ("python %s sample_name scaffold.fa"%sys.argv[0])
    print ("running in 10_EVM")
    sys.exit()

name=sys.argv[1]
fasta_file=sys.argv[2]
os.system('perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/recombine_EVM_partial_outputs.pl --partitions %s_evm.list --output_file_name %s.EVM.out'%(name,name))
os.system('perl /PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/convert_EVM_outputs_to_GFF3.pl --partitions %s_evm.list --output_file_name %s.EVM.out --genome %s'%(name, name, fasta_file))
contig_id_list=[x.strip() for x in os.popen("cut -f 1 %s_evm.list |sort -u "%name)]
#contig_id_list=[x.strip() for x in os.popen("grep '>' %s |sed 's/>//g' "%fasta_file)]
gff3_sort=''
os.system('cat /dev/null > %s.EVM_final.gff3'%(name))
for x in contig_id_list:
    #gff3_sort+='%s/%s.EVM.out.gff3 '%(x, name)
    os.system('cat  %s/%s.EVM.out.gff3 >> %s.EVM_final.gff3'%(x,name,name))
#os.system('cat %s> %s.EVM_final.gff3'%(gff3_sort, name))
os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_rename_gff3.py  %s.EVM_final.gff3 %s.rename.gff3'%(name, name))
#os.system('perl /PERSONALBIO/Work/Mg/Mg02/bin/Eukaryota/evm/EVM_summary_new.pl %s %s.rename.gff3 %s.rename.gff3.summary.xls'%(fasta_file, name, name))

idlist=[x.split('\t')[-1].strip() for x in os.popen('cat %s.rename.gff3 |grep "gene" '%name)]
geneid_list=[]
for x in idlist:
    newid=re.sub('\.g', '.t', x.split('=')[-1])
    geneid_list.append(newid)

seq_has_N_idlist=[]
fasta_file=sys.argv[2]
#os.system('export PERL5LIB=/PERSONALBIO/Work/Genome/G05/perl5/lib/perl5')
#os.system('echo $PERL5LIB')
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/gff3_file_to_proteins.pl %s.rename.gff3 %s CDS > %s.cDNA_raw.fas'%(name, fasta_file, name))
os.system('echo 11111')
opt_file=open('%s.cDNA_final.fas'%name,'w')
seqdict=SeqIO.to_dict(SeqIO.parse('%s.cDNA_raw.fas'%name,'fasta'))
final_seq=[]
for x in geneid_list:
    if seqdict[x].seq.count('N') == 0:
        desc=seqdict[x].description
        newdesc=desc.split(' ')[0]+' '+desc.split(' ')[1].split('\x1c')[0]+' '+desc.split(' ')[1].split('\x1c')[-1]+'\t'+desc.split(' ')[-1]
        seqrecord=SeqRecord(seqdict[x].seq, id=seqdict[x].id, description=newdesc)
        final_seq.append(seqrecord)
    elif seqdict[x].seq.count('N') != 0:
        seq_has_N_idlist.append(seqdict[x].id)
SeqIO.write(final_seq, opt_file, 'fasta')
opt_file.close()

fasta_file=sys.argv[2]
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/gff3_file_to_proteins.pl %s.rename.gff3 %s gene > %s.gene_raw.fas'%(name, fasta_file, name))
opt_file=open('%s.gene_final.fas'%name,'w')
seqdict=SeqIO.to_dict(SeqIO.parse('%s.gene_raw.fas'%name,'fasta'))
final_seq=[]
for x in geneid_list:
    if seqdict[x].id not in seq_has_N_idlist:
        desc=seqdict[x].description
        newdesc=desc.split(' ')[0]+' '+desc.split(' ')[1].split('\x1c')[0]+' '+desc.split(' ')[1].split('\x1c')[-1]+'\t'+desc.split(' ')[-1]
        seqrecord=SeqRecord(seqdict[x].seq, id=seqdict[x].id, description=newdesc)
        final_seq.append(seqrecord)
SeqIO.write(final_seq, opt_file, 'fasta')
opt_file.close()

fasta_file=sys.argv[2]
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/EVidenceModeler/EVidenceModeler-v2.0.0/EvmUtils/gff3_file_to_proteins.pl %s.rename.gff3 %s prot > %s.protein_raw.faa'%(name, fasta_file, name))
opt_file=open('%s.protein_final.faa'%name,'w')
seqdict=SeqIO.to_dict(SeqIO.parse('%s.protein_raw.faa'%name,'fasta'))
final_seq=[]
for x in geneid_list:
    if seqdict[x].id not in seq_has_N_idlist:
        desc=seqdict[x].description
        newdesc=desc.split(' ')[0]+' '+desc.split(' ')[1].split('\x1c')[0]+' '+desc.split(' ')[1].split('\x1c')[-1]+'\t'+desc.split(' ')[-1]
        seqrecord=SeqRecord(seqdict[x].seq, id=seqdict[x].id, description=newdesc)
        final_seq.append(seqrecord)
SeqIO.write(final_seq, opt_file, 'fasta')
opt_file.close()
#os.system('source /PERSONALBIO/Work/Genome/G08/.bashrc')
os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/gff_filter.pl -i2 %s.rename.gff3 -i1 %s.gene_final.fas -o %s.final.gff3'%(name ,name ,name))
os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/EVM_summary_new.pl %s %s.final.gff3 %s.final.gff3.summary.xls'%(fasta_file, name, name))
os.system('rm %s.rename.gff3'%(name))
#os.mkdir('../10_Final_result')
#try:
#    try:
#        os.mkdir('../10_Final_result')
#    finally:
#        os.chdir('../10_Final_result')
#except Exception:
#    os.chdir('../10_Final_result')

#os.system('cp *_final.fa* ../10_Final_result/')
#os.system('cp *.summary.xls ../10_Final_result/')
#os.system('cp *.final.gff3 ../10_Final_result/')
