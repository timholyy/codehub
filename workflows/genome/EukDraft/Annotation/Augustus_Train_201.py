#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os, sys

if len(sys.argv) != 4:
    print ("python %s genome protein sample_name"%sys.argv[0])
    sys.exit()

genome=sys.argv[1]
protein=sys.argv[2]
name=sys.argv[3]

if name in os.walk("/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config/species").next()[1]:
    os.system("rm -rf /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config/species%s "%name)

print "%s sample augustus training is ready"%name
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/scipio.1.4.1.pl --blat_output=prot.vs.genome.psl %s %s >> scipio.yaml"%(genome, protein))
os.system("cat scipio.yaml | perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/yaml2gff.1.4.pl > scipio.scipiogff")
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/scipiogff2gff.pl --in=scipio.scipiogff --out=scipio.gff")
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/gff2gbSmallDNA.pl scipio.gff %s 1000 genes.raw.gb"%genome)
os.system("/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/bin/etraining --species=generic --stopCodonExcludedFromCDS=true genes.raw.gb 2>train.err")
os.system("cat train.err | perl -pe 's/.*in sequence (\S+): .*/$1/' >badgenes.lst")
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/filterGenes.pl badgenes.lst genes.raw.gb > genes.gb")
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/scripts/new_species.pl --species=%s"%name)
os.system("sed -i 's/stopCodonExcludedFromCDS false/stopCodonExcludedFromCDS true/' /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config/species/%s/%s_parameters.cfg"%(name, name))
get_gene_number=divmod(int(os.popen("cat genes.gb |grep 'LOCUS' |wc -l").read().strip()), 2)[0]
os.system("perl /PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/config/species/randomSplit.pl genes.gb %d"%get_gene_number)
os.system("/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/bin/etraining --species=%s genes.gb.train"%name)
os.system("/PERSONALBIO/work/genome/g00/software/biosoftware/augustus/augustus.2.5.5/bin/augustus --species=%s genes.gb.test |tee %s.test.out"%(name, name))
os.system('grep -A 22 "Evaluation" %s.test.out |tee %s.test.out_stat'%(name, name))
