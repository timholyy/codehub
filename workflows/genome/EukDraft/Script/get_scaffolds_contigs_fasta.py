#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os
import sys

if len(sys.argv) != 3:
    print "python %s fasta name"%sys.argv[0]
    sys.exit()

fasta=sys.argv[1]
name=sys.argv[2]
os.system('python2 /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/seq_upper.py %s'%fasta)
os.system('python2 /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/generate_scaffolds_fasta.py %s %s.scaffolds.fna'%(fasta, name))
os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/scaffolds_split_contigs.pl %s.scaffolds.fna %s'%(name, name))
os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/Assembly_stat_evaluation_minor_base.pl %s.contigs.fna %s.contigs.summary'%(name, name))
os.system('perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/Assembly_stat_evaluation_minor_base.pl %s.scaffolds.fna %s.scaffolds.summary'%(name, name))
