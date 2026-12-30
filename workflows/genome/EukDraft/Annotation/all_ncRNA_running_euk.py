#!/usr/bin/env python
#coding:utf8
#author:zhounan

import sys, os
if len(sys.argv) != 3:
    print ('python %s contig name'%sys.argv[0])
    sys.exit()

contig=sys.argv[1]
name=sys.argv[2]
#os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/rRNA_run_v2.py %s %s euk &'%(contig, name))
#os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/tRNA_run_euk.py %s %s euk &'%(contig, name))
#os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/ncRNA_run_v2.py %s %s '%(contig, name))
os.system('/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/ncRNA/rRNA_run_v2.py %s %s euk &'%(contig, name))
os.system('/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/ncRNA/tRNA_run_v3.py %s %s euk &'%(contig, name))
os.system('/usr/bin/python2.7  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/ncRNA/ncRNA_run_v2.py %s %s '%(contig, name))

print ('非编码RNA预测结束，具体统计结果见summary文件')
