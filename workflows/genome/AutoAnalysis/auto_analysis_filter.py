import os 
import time
import json
import subprocess
import re
import sys
sys.path.append("/PERSONALBIO/Work/Genome/G04/work/shenl/bin/GeneCloud/pythonModule/autoanalysis/")
sys.path.append("/PERSONALBIO/Work/Genome/G04/work/shenl/bin/GeneCloud/pythonModule/taskManager")

import db
from lims import lims,psnProject

from submit import pbsMission

from log.mail import *

from summary import getSummary

from taskManager.submit import pbsMission

import logging

formatter = logging.Formatter('%(asctime)s %(process)d %(levelname)s %(message)s')
formatter.datefmt="%Y-%m-%d %H:%M:%S"
handle = logging.FileHandler('/PERSONALBIO/Work/Genome/G04/AutoAnalysis/autolog.txt')
#handle.setLevel(logging.INFO)
handle.setFormatter(formatter)
handle.setLevel(logging.DEBUG)
loger=logging.getLogger()
loger.setLevel(logging.DEBUG)
loger.addHandler(handle)


analysisDir="/PERSONALBIO/Work/Genome/G04/AutoAnalysis/Survey"
reportDir="/PERSONALBIO2/G_Report/"+time.strftime("G_%Y/G_%m/", time.localtime())
reportIP="G_Report@192.168.1.193"



def getFilterProject(status='待分析'):
    localDb=db.DB()
    newFilterList=[]
    for task in localDb.getTask(f'SELECT * FROM ANALYSIS_TASK WHERE STATUE = "{status}"'):
        print(task)
        if localDb.getAnalysisType(task[0])[0][0] !='建库测序':
            continue
        if re.search('survey',task[5],re.I):
            #task.showInfo()
            newFilterList.append(task[0])
    localDb.closedb()    
    return(newFilterList)

def runFilter(task):
    localDb=db.DB()
    configFile=os.path.expanduser('~')+"/.lims/json/"+task+'.json'
    with open(configFile,"r") as f:
        configJson=json.load(f)
    wd=analysisDir+'/'+task
    if not os.path.exists(wd):
        os.mkdir(wd)
        os.system('cp ' + configFile + " " + wd )
    with open(f'{wd}/map','w') as w:
        for sample in configJson['sample']:
            w.write("{}\t{}\n".format(sample,configJson['sample'][sample]['libraryID']))
    with open(f'{wd}/{task}.sh','w') as w:
        w.write("python3 /PERSONALBIO/Work/Genome/G04/work/shenl/bin/AutoAnalysis/filter.py -wd ./ -map map -projectID {projectID} -contractID {contractID} -address {address} ".format(**configJson['project']))
    localDb.addStartTime(task,time.strftime("%Y-%m-%d-%H:%M:%S", time.localtime()))
    os.chdir(wd)
    sendMail=mailList['沈立']
    bioMail=mailList[configJson['project']['bioInfo']]
    supportMail=mailList['support']
    pbsJob=pbsMission(job=f'{task}.sh',jobname=f'{task}.Survey.main',logdir='./',queue='Batch3')
    pbsJob.submit()
    if pbsJob.status=='failed':
        localDb.changeStatue(task,'提交失败')
        loger.info('job {} is failed when submitted to cluster'.format(task))
        sendFailedMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',wd,summary='submit survey failed!')
    else:
        localDb.changeStatue(task,'分析中')
        loger.info('job {} is submitted to cluster with jobID {}'.format(task,pbsJob.jobid))
        sendRunningMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',pbsJob.jobid,wd)
    localDb.closedb()

def checkFilter(task):
    localDb=db.DB()
    if localDb.getTask(f'SELECT STATUE FROM ANALYSIS_TASK WHERE TASKID = "{task}"') [0][0] != '分析中':
        loger.debug('job {} 不是分析中项目，可能已经由其他进程处理'.format(task))
        return()
    wd=analysisDir+'/'+task
    configFile=os.path.expanduser('~')+"/.lims/json/"+task+'.json'
    with open(configFile,"r") as f:
        configJson=json.load(f)
    bioMail=mailList[configJson['project']['bioInfo']]
    supportMail=mailList['support']
    summary=getSummary(wd+'/log/sqlite3.db')
    if os.path.exists(f'{wd}/{task}.Survey.main.successed'):
        localDb.changeStatue(task,'分析完成')
        loger.info('job {} 已分析完成'.format(task))
        sendFinishedMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',wd)
    elif os.path.exists(f'{wd}/{task}.Survey.main.failed'):
        localDb.changeStatue(task,'运行失败')
        loger.info('job {} 运行失败'.format(task))
        sendFailedMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',wd,summary=summary,notes='只过滤项目只支持普通二代文库，HIC和3代文库请手动运行')
        return()
    else:
        loger.debug('job {} 还在运行中'.format(task))
        return()
    if cpResult(task) :
        sendFailedMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',wd,summary='scp result to 193 Faild ')
        localDb.changeStatue(task,'拷贝失败')
        loger.info('job {} 数据拷贝失败，已通知相应工程师'.format(task))
    else:
        localDb.changeStatue(task,'拷贝完成')
        sendCompletedMail(bioMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',customer=configJson['project']['customer'],salesman=configJson['project']['salesman'],bioInfo=configJson['project']['bioInfo'],reportDir=reportDir+'/'+configJson['project']['contractID']+'/'+configJson['project']['projectID'])
        sendCompletedMail(supportMail,configJson['project']['contractID'],configJson['project']['projectID'],'survey',customer=configJson['project']['customer'],salesman=configJson['project']['salesman'],bioInfo=configJson['project']['bioInfo'],reportDir=reportDir+'/'+configJson['project']['contractID']+'/'+configJson['project']['projectID'])
        loger.info('job {} 数据拷贝成功，请到193服务器验证'.format(task))
        localDb.addEndTime(task,time.strftime("%Y-%m-%d-%H:%M:%S", time.localtime()))


def cpResult(task):
    wd=analysisDir+'/'+task
    configFile=os.path.expanduser('~')+"/.lims/json/"+task+'.json'
    with open(configFile,"r") as f:
        configJson=json.load(f)
    if os.path.exists(f'{wd}/scp_tmp'):
        os.system(f'rm -r {wd}/scp_tmp')
    reportResult=\
r'''
set -euxo pipefail 

cd {wd}
mkdir -p scp_tmp/{contractID}/{projectID}
mkdir -p  scp_tmp/{contractID}/{projectID}/1_RawData
mkdir -p  scp_tmp/{contractID}/{projectID}/2_HQData
realpath 1_RawData/*.fq.gz   |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/1_RawData
realpath 1_RawData/*.md5     |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/1_RawData
realpath 1_RawData/*.summary |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/1_RawData
realpath 1_RawData/fastQC    |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/1_RawData


realpath 2_HQData/*fq.gz        |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/2_HQData
realpath 2_HQData/*md5          |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/2_HQData
realpath 2_HQData/*summary      |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/2_HQData


realpath Report/ |xargs -i ln -s {{}} scp_tmp/{contractID}/{projectID}/

'''
    linkCommand=''
    for sample in configJson['sample']:
        linkCommand += reportResult.format(sample=sample,contractID=configJson['project']['contractID'],projectID=configJson['project']['projectID'],wd=wd)
    with open(f'{wd}/log/cpResult.sh','w') as w:
        w.write(linkCommand)
        w.write(f'rsync -rtvpL {wd}/scp_tmp/ {reportIP}:{reportDir}')
    subp=subprocess.Popen(f'sh {wd}/log/cpResult.sh',shell=True,stdout=open(f'{wd}/log/cpResult.stdout','w'),stderr=open(f'{wd}/log/cpResult.stderr','w'),encoding='utf-8')
    subp.wait()
    return(subp.poll())

if __name__ == '__main__':
    waitingList=getFilterProject('待分析')
    for task in waitingList:
        runFilter(task)
    runningList=getFilterProject('分析中')
    for task in runningList:
        checkFilter(task)



