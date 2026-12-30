#!/usr/bin/env python
#coding:utf8
#author:zhounan

import os, sys

if len(sys.argv) != 2:
    print 'python %s protein'%sys.argv[0]
    sys.exit()
protein=sys.argv[1]
os.system('/PERSONALBIO/work/genome/g00/software/biosoftware/tmhmm/tmhmm-2.0c/bin/tmhmm %s > tmhmm_raw.txt'%protein)
tmhmm_msg=os.popen("cat tmhmm_raw.txt |grep 'Number of predicted TMHs:' |awk '{if($7>0)print $2}'").readlines()
tmhmm_id_list=[x.strip() for x in tmhmm_msg]
opt_list=[]
for line in open('tmhmm_raw.txt'):
    if len(line.split('\t')) == 1:
        if line.split(' ')[1] in tmhmm_id_list:
            opt_list.append(line)
    elif len(line.split('\t')) != 1:
        if line.split('\t')[0] in tmhmm_id_list:
            opt_list.append(line)

opt_file=open('tmhmm_final.txt','w')
opt_file.writelines(opt_list)
opt_file.close()
os.system('echo "%d" > tmhmm_number'%len(tmhmm_id_list))
os.system("cat tmhmm_final.txt |grep  'Number of predicted TMHs' |cut  -d \" \" -f 2,8 |sed '1itmhmm\tTMHsNumber' >tmhmm.xls")

