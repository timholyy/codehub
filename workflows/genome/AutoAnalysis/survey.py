from copy import deepcopy
import os
import sys

from library.findLibraryData import *

from taskManager import submit

from command.surveyCommand import *

import argparse

import subprocess

import time
import logging

from log.db import managerDB

from taskManager.task import *
from taskManager.utils import makeTask

os.environ['PATH']  = os.environ['PATH'] + ':/opt/gridview/pbs/dispatcher/bin/' + ':/PERSONALBIO/Work/Genome/G04/.local/lsf_cmd'

formatter = logging.Formatter('%(asctime)s %(levelname)s %(message)s')
formatter.datefmt="%Y-%m-%d %H:%M:%S"
handle = logging.FileHandler('./log.txt')
handle.setLevel(logging.INFO)
handle.setFormatter(formatter)
console = logging.StreamHandler()
console.setLevel(logging.INFO)
console.setFormatter(formatter)





def main(config,db=None):
    if not os.path.exists('./raw_fastq.txt'):
        findLibraryData("/PERSONALBIO/Work/Genome/Datum/2022",config['projectID'],config['library'],"./")
    if not os.path.exists('./log'):
        os.mkdir('./log')
    task_dict={}
    rawdata_task=makeTask('rawdata',logdir='./log/rawdata',jobname=config['projectID']+'_rawdata',command=rawDataCommand,runtype='local',db=db)
    task_dict[rawdata_task['name']]=rawdata_task
    for sample in config['sample']:
        fastqc_task=makeTask(f'fastqc_{sample}',logdir='./log/fastqc',jobname=config['projectID']+f'_fastqc_{sample}',command=fastqcCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=[f'rawdata'],db=db)
        task_dict[fastqc_task['name']]=fastqc_task

        hqdata_task=makeTask(f'hqdata_{sample}',logdir='./log/hqdata',jobname=config['projectID']+f'_hqdata_{sample}',command=hqdataCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=[f'rawdata'],db=db)
        task_dict[hqdata_task['name']]=hqdata_task

        nt_task=makeTask(f'ntStat_{sample}',logdir='./log/ntStat',jobname=config['projectID']+f'_ntStat_{sample}',command=ntCommand.format(sample=sample),runtype='slurm',dependence=[f'hqdata_{sample}'],submitConfig={'queue':'Batch2'},db=db)
        task_dict[nt_task['name']]=nt_task

        fastqsummary_task=makeTask(f'fastqsummary_{sample}',logdir='./log/fastqSummary',jobname=config['projectID']+f'_fastqsummary_{sample}',command=fastqsummaryCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=[f'hqdata_{sample}'],db=db)
        task_dict[fastqsummary_task['name']]=fastqsummary_task

        survey_task=makeTask(f'survey_{sample}',logdir='./log/survey',jobname=config['projectID']+f'_survey_{sample}',command=surveyCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch2'},dependence=[f'hqdata_{sample}'],db=db)
        task_dict[survey_task['name']]=survey_task

        tmpconfig={}
        tmpconfig.update(config)
        tmpconfig['sample']=sample
        bg='report_nj.png' if re.findall('nj', config['contractID']) else 'report_sh.png'
        command=reportCommand.format(sampleNumber=len(config['sample'].keys()),page_bg=bg,**tmpconfig)
        dependence=['rawdata',f'fastqc_{sample}',f'hqdata_{sample}',f'ntStat_{sample}',f'fastqsummary_{sample}',f'survey_{sample}']
        report_task=makeTask(f'report_{sample}',logdir='./log/report',jobname=config['projectID']+f'_report_{sample}',command=command,runtype='local',db=db,dependence=dependence)
        task_dict[report_task['name']]=report_task

    #非正常退出
    if not run(task_dict,db,'slurm'):
        loger.error('same jobs were failed, command exit with code 1 , please check!')
        sys.exit(1)

'''
    config['date']=time.strftime("%Y年%m月%d日", time.localtime())
    with open('project.txt',"w") as w:
        w.write(projectText.format(sampleNumber=len(config['sample'].keys()),**config))
    for sample in config['sample']:
        
        command=reportCommand.format(sample=sample,date=time.strftime("%Y年%m月%d日", time.localtime()),address=config['address'])
        dependence=['rawdata',f'fastqc_{sample}',f'hqdata_{sample}',f'ntStat_{sample}',f'fastqsummary_{sample}',f'survey_{sample}']
        report_task=makeTask(f'report_{sample}',logdir='./log',jobname=config['projectID']+f'_report_{sample}',command=command,runtype='local',db=db,dependence=dependence)
        task_dict[report_task['name']]=report_task
    run(task_dict,'slurm')
'''

if __name__=="__main__":
    parser = argparse.ArgumentParser(description = 'Program to analysis Survey.')
    parser.add_argument('-wd', type=str, help='workdir dirctory', required=False,default='./')
    parser.add_argument('-map', type=str, help='sampleID\\tlibraryID', required=True)
    parser.add_argument('-projectID', type=str, help='开题单号', default='XXXXXXXX')
    parser.add_argument('-contractID', type=str, help='合同号', default='XXXXXXXX')
    parser.add_argument('-address', type=str, help='客户地址', default='XXXXXXXX')
    parser.add_argument('-verbose', help='output directory ', default=False,action='store_true')
    parser.add_argument('-debug', help='debug ', default=False,action='store_true')
    args = parser.parse_args()
    try:
        if not os.path.exists(args.wd):
            os.mkdir(args.wd)
            os.chdir(args.wd)
        else:
            os.chdir(args.wd)
        if not os.path.exists('./log'):
            os.mkdir('./log')
    except:
        print("Cant create work dir!")
        sys.exit(1)
    if args.debug:
        handle.setLevel(logging.DEBUG)

    loger=logging.getLogger()
    loger.setLevel(logging.DEBUG)
    loger.addHandler(console)
    loger.addHandler(handle)

    db=managerDB(dbPath='./log/sqlite3.db')
    config={'sample':{},'library':{},'projectID':args.projectID,'contractID':args.contractID,'address':args.address}
    with open(args.map,"r") as f:
        for line in f:
            sample,library = line.strip().split("\t")
            config['library'][library]=sample
            config['sample'][sample]=library
    
    main(config,db)


