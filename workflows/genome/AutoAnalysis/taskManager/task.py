import yaml 

import sys
sys.path.append("/PERSONALBIO/work/genome/g04/bin/AutoAnalysis/taskManager")
from utils import expand, iteratorTagsInDict
import copy
import os
import subprocess
#from multiprocessing import Pool
import logging
import time
import submit
import sqlite3
import re
loger=logging.getLogger()


class Workflow(object):
    def __init__(self,task=None,config=None,debuge=False):
        self.taskInit=task
        self.config=config
        self.task_dict={}
        self.task_list=[]
        self.task_running=[]
        self.task_finished=[]
        self.task_failed=[]
        #self.pools=Pool(processes=3)
    def initTasks(self):
        for task in self.taskInit:
            realtask=self.taskInit[task]
            realtask['name']=task
            if 'iteratorTags' in realtask:
                tmpconfigs=[self.config]
                for tag in realtask['iteratorTags']:
                    tmpconfigs=iteratorTagsInDict(tmpconfigs,tag)
                for tmpconfig in tmpconfigs:
                    tmptask=copy.deepcopy(realtask)
                    tmptask['name']=tmptask['name']+"_"+"_".join([tmpconfig[tag] for tag in realtask['iteratorTags'] ])
                    self.maketasks(tmptask,tmpconfig)
            else:
                self.maketasks(realtask,self.config)
    def maketasks(self,task,config):
        newtask=Task(task,config)
        print(newtask.name)     
        self.task_dict[newtask.name]=newtask
        self.task_list.append(newtask.name)
    def run(self):
        while True:
            for currentName in self.task_list:
                currentTask=self.task_dict[currentName]
                if currentTask.status == "waiting":
                    if self.readyToRun(currentTask):
                        if currentTask.status == 'dependencefailed' :
                            self.task_failed.append(currentTask)
                        else:
                            currentTask.run()
                        
                elif currentTask.status == "running":
                    currentTask.check()
                elif currentTask.status == "finished":
                    self.task_finished.append(currentTask)
                elif currentTask.status == 'failed':
                    self.task_failed.append(currentTask)
            if self.allDone():
                break
        self.report()
    def readyToRun(self,task):
        if not getattr(task,"dependence",None):
            return(True)
        dependence=[]
        if isinstance(task.dependence,str):
            dependence.append(getattr(task,"dependence",None))
        else :
            dependence.extend(getattr(task,"dependence",None))
        print("check {} is ready to run".format(task.name))
        print("dependence for {} is {}".format(task.name,dependence))
        if any([ self.task_dict[parentTask].isfailed() for parentTask in dependence]):
            print("same dependence for {} is failed".format(task.name))
            task.status="dependencefailed"
            return(True)
        if all([ self.task_dict[parentTask].isfinished() for parentTask in dependence]):
            print("dependence for {} is finished".format(task.name))
            return(True)
        return False
    def allDone(self):
        if all([ self.task_dict[Task].isDone() for Task in self.task_dict]):
            return(True)
    def report(self):
        pass
#先出一个可以使用的版本，再优化，不要想太多
class Task(object):
    def __init__(self,task=None,config=None,debuge=False,reStartTime=0):
        self.status="waiting"
        self.runType="local"
        self.command=task.pop('command')
        submitConfig={}
        if 'submitConfig' in config or 'submitConfig' in task:
            self.runType='pbs'
            if 'submitConfig' in config :
                if config['submitConfig'].get('type', default=None) :
                    self.runType=config['submitConfig'].get('type', default=None)
            else:
                config['submitConfig']={}
            if 'submitConfig' in task :
                if task['submitConfig'].get('type', default=None) :
                    self.runType=task['submitConfig'].get('type', default=None)
            else:
                task['submitConfig']={}
            submitConfig=submit.clusterConfig[self.runType]
            submitConfig.update(config['submitConfig'])
            submitConfig.update(task.pop('submitConfig'))
        for tag in task:
            tmpYaml=yaml.dump(task[tag])
            if '{' in tmpYaml and not 'expand(' in tmpYaml:
                task[tag] = yaml.load(tmpYaml.format(**config))
            setattr(self,tag,setParameter(task[tag]))
        self.restart=reStartTime
        self.command=self.command.format(**self.__dict__,**config)

    def run(self,logdir=None):
        if not logdir:
            logdir=self.getLogDir()
        sh=logdir+"/"+self.name+'_'+time.strftime("%Y%m%d%H%M%S", time.localtime())+".sh"
        with open(sh,'w') as f:
            f.write(self.command)
        self.status="running"
        if self.runType=='local':
            self.runLocal(sh)
        else:
            self.runCluster(sh)
        
    def runLocal(self,command):
        subp=subprocess.Popen(f'sh {command}',shell=True,stderr=open(f"{command}.e",'w'),stdout=open(f"{command}.o","w"),encoding="utf-8")
        subp.wait()
        if subp.poll() != 0:
            self.status="failed"
        else :
            self.status='finished'
    def runCluster(self,command):
        if not 'jobname' in self.submitConfig:
            self.submitConfig['jobname']=self.name
        if self.runType=='pbs':
            self.cluster=submit.pbsMission(**self.submitConfig)
        elif self.runType=="lsf":
            self.cluster=submit.pbsMission(**self.submitConfig)
        self.cluster.submit()
        if self.cluster.submitfailed():
            self.status='failed'

    def getLogDir(self):
        prefix=self.name
        dir="./log/"+prefix
        if not os.path.exists(dir):
            os.system("mkdir -p "+dir)
        return(dir)
    def check(self):
        pass
    def isfailed(self):
        return(self.status.endswith("failed"))
    def isfinished(self):
        return(self.status == "finished")
    def isDone(self):
        return(self.isfailed() or self.isfinished())
def setParameter(data):
    if type(data) == "dict":
        return(parameter(data))
    else:
        return(data)     

class parameter(object):
    def __init__(self,data=None,config=None):
        self.__values=None
        self.__list=[]
        if type(data) == list:
            for i,value in enumerate(data):
                if value.startswith("expand"):
                    self.__list.append(eval(value))
                else:
                    self.__list.append(value)
        elif type(data) == dict:    
            for tag in data:
                if  isinstance(data[tag],str) and data[tag].startswith("expand"):
                    data[tag]= eval(data[tag])
                setattr(self,tag,data[tag])
        else :
            self.__values=data
    def __getitem__(self, key):
        if len(self.__list) > 0:
            return self.__list[key]
        elif self.__values :
            return self.__values 
        else :
            return(self.__getattribute__(key))
    def __str__(self):
        if len(self.__list) > 0:
            return " ".join([str(x) for x in self.__list])
        elif self.__values :
            return self.__values 
        else :
            raise(TypeError)
    def getvalue(self):
        return(self.__list)

def changeTaskStatus(task,status,db):
    task['status']=status
    db.changeStatue(task['name'],status)

def runLocal(task,db):
    task['localJob']=subprocess.Popen('sh {command}'.format(command=task['sh']),shell=True,stderr=open("{command}.e".format(command=task['sh']),'w'),stdout=open("{command}.o".format(command=task['sh']),"w"),encoding="utf-8")
    #sub.wait()
    #loger.info('local job {} exit code {}'.format(task['name'],sub.poll()))
    status = 'running'
    #if sub.poll() !=0 :
    #    status='failed'
    changeTaskStatus(task,status,db)
    startTime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
    db.addStartTime(task['name'],startTime)

def runPBS(task,db):
    logdir=os.path.dirname(task['sh'])
    pbsJob=submit.pbsMission(job=task['sh'],jobname=task['jobname'],logdir=logdir,**task['submitConfig'])
    pbsJob.submit()
    task['clusterJob']=pbsJob
    checkSubmit(task,db)


def runLSF(task,db):
    logdir=os.path.dirname(task['sh'])
    lsfdJob=submit.lsfMission(job=task['sh'],jobname=task['jobname'],logdir=logdir,**task['submitConfig'])
    lsfdJob.submit()
    task['clusterJob']=lsfdJob
    checkSubmit(task,db)

def runSLURM(task,db):
    logdir=os.path.dirname(task['sh'])
    slurmJob=submit.slurmMission(job=task['sh'],jobname=task['jobname'],logdir=logdir,**task['submitConfig'])
    slurmJob.submit()
    task['clusterJob']=slurmJob
    checkSubmit(task,db)

def checkSubmit(task,db):
    clusterJob=task['clusterJob']
    if clusterJob.status=='failed':
        changeTaskStatus(task,'failed',db)
        loger.info('job {} is failed when submitted to cluster'.format(task['name']))
    else:
        changeTaskStatus(task,'running',db)
        loger.info('job {} is submitted to cluster with jobID {}'.format(task['name'],clusterJob.jobid))
        startTime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
        db.addStartTime(task['name'],startTime)
        db.addEndTime(task['name'],'')
        clusterJob.status='waiting'



def runTask(task,db,block=False):
    loger.info('job {} is running in module {}'.format(task['name'],task['runType']))
    if task['runType']=='local':
        runLocal(task,db)
    elif task['runType']=='pbs':
        runPBS(task,db)
    elif task['runType']=='lsf':
        runLSF(task,db)
    elif task['runType']=='slurm':
        runSLURM(task,db)
    else:
        loger.warning("runtype for {} is not one of local,pbs,lsf,slurm".format(task['runType']))
        changeTaskStatus(task,'failed',db)
    time.sleep(1)
def getUserJob(type):
    command = ''
    if type=="lsf":
        command = "bjobs -w " #+"-u " + os.getlogin()
    elif type == "pbs":
        command = "bjobs"  #+ " -u " + os.getlogin() 此bjobs是用qstat封装的sh脚本，非pbs原生支持的命令
    elif type == "slurm":
        command = "squeue|sed 's/^ *//'"  #+ " -u " + os.getlogin() 此bjobs是用qstat封装的sh脚本，非pbs原生支持的命令
    clusterStat=subprocess.Popen(command,shell=True,stdout=subprocess.PIPE)
    clusterStat.wait()
    if clusterStat.poll()==0:
        jobs=[re.split(r'\s+',x.decode().strip()) for x in clusterStat.stdout.readlines()]
        jobstatues={}
        for x in jobs:
            jobstatues[x[0]]=x[2] if type in ['pbs','lsf'] else x[4]
        return(jobstatues)
    else:
        return([])

def checkJob(task,clusterJobs=None,db=None):
    if task['runType'] == 'local':
        checkLocalJob(task,db)
    elif task['runType'] in ['pbs','lsf','slurm']:
        checkClusterJob(task,clusterJobs,db)
    if task['status'] == 'failed' and task['redo'] < 3:
        loger.info("find failed jobs {} ,with redo time {}".format(task['name'],task['redo']))
        task['redo']+=1
        changeTaskStatus(task,'waiting',db)

def checkLocalJob(task,db):
    if task['localJob'].poll() != None :
        status='finished'
        if task['localJob'].poll() !=0 :
            status='failed'
        else:
            os.system('touch '+os.path.dirname(task['sh'])+'/'+task['jobname']+'.successed')
        changeTaskStatus(task,status,db)
        endTime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
        db.addEndTime(task['name'],endTime)

def checkClusterJob(task,clusterJobs,db):
    loger.debug("check status for {} , jobID is {} ".format(task['name'],task['clusterJob'].jobid))
    if clusterJobs == []:
        return(False)
    elif clusterJobs :
        if not task['clusterJob'].jobid in clusterJobs:
            if task['clusterJob'].check():
                changeTaskStatus(task,task['clusterJob'].status,db)
            else:
                loger.debug('clusterJob {} for {} is finished, but didnt create sucessce or failed file, maybe job is killed or storage space if full !'.format(task['clusterJob'].jobid,task['name']))
                changeTaskStatus(task,'failed',db)
            loger.info('clusterJob {} for {} is finished!'.format(task['clusterJob'].jobid,task['name']))
            endTime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
            db.addEndTime(task['name'],endTime)
        else:
            loger.debug('status of clusterJob {} for {} is {}!'.format(task['clusterJob'].jobid,task['name'],clusterJobs[task['clusterJob'].jobid]))
            if clusterJobs[task['clusterJob'].jobid] == 'PEND' or clusterJobs[task['clusterJob'].jobid] == 'PD':
                task['clusterJob'].status='waiting'
            elif clusterJobs[task['clusterJob'].jobid] in ['RUN',"R"] and not task['clusterJob'].running():
                startTime=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())
                db.addStartTime(task['name'],startTime)
                task['clusterJob'].status='running'


def checkDependence(task,task_dict,db):
    dependence=[]
    if 'dependence' in task:
        dependence=task['dependence']
    detail={}
    for preTask in dependence:
        detail[task_dict[preTask]['name']] = task_dict[preTask]['status']

    loger.debug('checkDependence for {} , detail: {}'.format(task['name'],detail))
    checkResult=all([ not task_dict[preTask]['status'] in ['waiting','running']  for preTask in dependence ])
    if not checkResult:
        #如果依赖任务等待/运行中，当前任务切换为waiting
        changeTaskStatus(task,'waiting',db)
    if any([ task_dict[preTask]['status'].endswith('failed')  for preTask in dependence ]):
        checkResult=False
        changeTaskStatus(task,'dependencefailed',db)
        loger.debug('checkDependence for {} , at least one dependence task is failed'.format(task['name']))
    if task_dict[task['name']]['status']  == 'waiting':
        loger.debug('checkDependence for {} , result is {} '.format(task['name'],checkResult))
    return(checkResult)

def checkLocalJobNum(task_dict,localMax):
    localNum=0
    for task in task_dict.values():
        if task['status'] == 'running' and task['runType']=='local':
            localNum+=1
    return(localNum < localMax)

def checkSubmitJobNum(task_dict,submitMax):
    submitNum=0
    for task in task_dict.values():
        if task['status'] == 'running' and task['runType']!='local':
            submitNum+=1
    return(submitNum < submitMax)

def checkJobNum(task_dict,runType,submitMax,localMax):
    if runType == 'local':
        return(checkLocalJobNum(task_dict,localMax))
    else :
        return(checkSubmitJobNum(task_dict,submitMax))


def allDone(task_dict):
    return(all([ not task_dict[preTask]['status'] in ['waiting','running']  for preTask in task_dict ]))

def allFinished(task_dict):
    return(all([  task_dict[preTask]['status'] == 'finished'  for preTask in task_dict ]))

def outputYaml(task_dict,f):
    '''
    需要删除掉task_dict中的非基础数据对象，主要是clusterJobs和subprocess
    '''
    tmp_task_dict=copy.deepcopy(task_dict)
    for task in tmp_task_dict:
        try:
            tmp_task_dict[task].pop('clusterJob')
            tmp_task_dict[task].pop('localJob')
        except:
            pass
    yaml.dump(tmp_task_dict,f)

def run(task_dict,db,cluster=None,submitMax=60,localMax=4,yamlFile=None):
    #首先遍历一遍所有任务，如果其依赖任务变成waiting，那么自己也进入waiting状态
    [ checkDependence(task_dict[taskname],task_dict,db)  for taskname in task_dict]
    while True:
        userJob=None
        taskstatus={}
        if cluster:
            userJob=getUserJob(cluster)
            loger.debug("running jobs in cluster : {} ".format(userJob))
        for taskname in task_dict:
            #完成或者失败的任务没有必要反复检查
            if task_dict[taskname]['status'] == 'finished' or task_dict[taskname]['status'].endswith('failed'):
                continue
            loger.debug(f'get task {taskname}'+ " " + task_dict[taskname]['status'])
            if checkDependence(task_dict[taskname],task_dict,db) and task_dict[taskname]['status'] == 'waiting':
                if checkJobNum(task_dict,task_dict[taskname]['runType'],submitMax,localMax):
                    loger.info(f"going to run {taskname}")
                    runTask(task_dict[taskname],db)
                continue
            elif task_dict[taskname]['status'] == 'running':
                loger.debug(f'find running job {taskname}')
                checkJob(task_dict[taskname],userJob,db)
            else:
                continue
            loger.debug("status for {} is {}".format(taskname ,task_dict[taskname]['status']))
            taskstatus[taskname]=task_dict[taskname]['status']
        if yamlFile:
            with open(yamlFile,'w') as f:
                outputYaml(task_dict,f)
        if allDone(task_dict):
            loger.info('no task in waiting/running status, pipline will shutdown')
            loger.debug('all task status is {}'.format(taskstatus))
            break
        time.sleep(60)
    return(allFinished(task_dict))

    
