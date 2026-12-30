#!/usr/bin/env python
#coding:utf8
#author:zhounan
"""
该脚本用于挑选分泌蛋白，挑选标准为：筛选具有信号肽结构并且不含有跨膜结构的蛋白为分泌蛋白
"""
import sys, os, re

if len(sys.argv) != 2:
    print ('python %s name'%sys.argv[0])
    print ('进行分泌蛋白预测，需要先进行信号肽及跨膜螺旋预测')
    sys.exit()

if '1_Signal' not in os.walk('../').__next__()[1] or '2_Tmhmm' not in os.walk('../').__next__()[1]:
    print ('没有进行信号肽及跨膜螺旋预测：6_SubcellularLocations目录下没有1_Signal 及 2_Tmhmm这两个目录')
    sys.exit()
elif 'signalp.xls' not in os.walk('../1_Signal').__next__()[2]:
    print ('信号肽预测结果目录 "1_Signal" 当中不存在signal.xls文件')
    sys.exit()
elif 'tmhmm_final.txt' not in os.walk('../2_Tmhmm').__next__()[2]:
    print ('跨膜螺旋预测结果目录 "2_Tmhmm" 当中不存在tmhmm.txt文件')
    sys.exit()

tmhmm_fun_orf_list=[]
thm=os.popen('cat ../2_Tmhmm/tmhmm_final.txt |grep "Number of predicted TMHs:" ').readlines()
for each in thm:
    tmhmm_fun_orf_list.append(each.split(' ')[1])
sig=os.popen('cat ../1_Signal/signalp.xls').readlines()
opt_head=sig.pop(0)
opt_list=[opt_head]
for each in sig:
    if each.split('\t')[0] not in tmhmm_fun_orf_list:
        opt_list.append(each)
opt_file=open('secretory_protein.xls','w')
opt_file.writelines(opt_list)
opt_file.close()
os.system("cat secretory_protein.xls |awk 'NR>1{print}' |sort |uniq |wc -l > secretoryprotein_number")
