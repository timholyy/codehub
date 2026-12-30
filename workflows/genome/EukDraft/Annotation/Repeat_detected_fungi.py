#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os, sys, time, glob
from multiprocessing import Pool

if len(sys.argv) != 2:
    print ('python %s assembly_chr_file'%sys.argv[0])
    print ('建立名称为 "1_RepeatSequence" 的文件夹，并在该目录下运行脚本')
    #print 'assembly_chr_file 文件要拷贝到这个目录下运行'
    sys.exit()

contig=sys.argv[1]
os.system('cp %s chr.fasta'%contig)
os.system('echo "Repeatdetect running at %s\n" >> time.log'%time.ctime())

os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker --species Eukaryota -pa 16 -gff -norna -excln -nolow chr.fasta & > list1')
os.system('echo "RepeatMasker finished at %s\n" >> time.log'%time.ctime())

os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/BuildDatabase  -name chr -engine ncbi chr.fasta.masked &> list2')
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmoder/RepeatModeler-2.0.4/RepeatModeler -engine ncbi -database chr -threads 16 &> list3')
os.system('echo "RepeatModeler finished at %s\n" >> time.log'%time.ctime())

if os.popen('grep "Discovery complete:" list3').read().split(' ')[2] == '0':
    print ('RepeatModeler 未发现 Discovery complete: 的结果')
    os.mkdir('temp')
    os.system('mv * temp')#加一步报告整理，这里只整理RepeatMasker的结果
    os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Repeat_report.py')
    sys.exit()
elif os.popen('grep "Discovery complete:" list3').read().split(' ')[2] != '0':
    print ('RepeatModeler 预测得到 Discovery complete: 结果，继续运行RepeatMasker再次基于数据库预测重复序列')
    os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/repeatmask/RepeatMasker/RepeatMasker -lib RM*/consensi.fa.classified -pa 16 -gff -norna -excln -nolow chr.fasta.masked -dir ./')
    os.system('echo "RepeatMasker finished at %s\n" >> time.log'%time.ctime())
    os.mkdir('temp')
    os.system('mv chr*  RM* list* time.log unaligned.fa ./temp')#加一步报告整理，这里要整理RepeatMasker和RepeatModeler的结果
    os.system('python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Repeat_report.py')
    sys.exit()
elif os.popen('grep "Discovery complete:" list3').read() == '':
    print ('RepeatModeler 预测出现 Error 或没有运行完 !!!')
    os.system('echo "please check the log\n" > Error.log')
    sys.exit()



