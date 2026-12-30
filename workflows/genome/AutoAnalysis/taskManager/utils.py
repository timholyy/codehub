
import subprocess
import os
import re
import copy


def expand(expression,**kwargs ):
    result=''
    formatValue=set(re.findall(r"{(.+?)}",expression))
    tmpkwargs=[kwargs]
    for args in formatValue:
        print(tmpkwargs)
        tmpkwargs=iteratorTagsInDict(tmpkwargs,args)
    print(tmpkwargs)
    for tmpkwarg in tmpkwargs:
        result=result + expression.format(**tmpkwarg) + " "
    return(result)

def iteratorTagsInDict(configs,tag):
    tmpconfig=[]
    for config in configs:
        for value in config[tag]:
            realconfig=copy.deepcopy(config)
            if type(value) == list or type(value) == tuple or type(value) == dict:
                print("Error for config->{tag} is {value} ,not scalar value ".format(tag=tag,value=value))
                exit(1)
            realconfig[tag]=value
            if 'name' in realconfig:
                realconfig['name']=realconfig['name']+'_'+value
            tmpconfig.append(realconfig)
    return(tmpconfig)

def checkJob(running,finished,type):
    command = ''
    if type=="lsf":
        command = "bjobs -w -u " + os.getlogin()
    elif type == "pbs":
        command = "qstat -u " + os.getlogin()
    while True :
        clusterStat=subprocess.Popen(command,shell=True,stdout=subprocess.PIPE)
        clusterStat.wait()
        jobs=[x.decode().strip().split(" ")[0].replace(".admin","") for x in clusterStat.stdout.readlines()]
        while True :
            job=running.get()
            if job.jobid in jobs :
                running.put(job)
            else:
                finished.put(job)


def makeTask(name,logdir='./log',jobname=None,command='',runtype='local',dependence=[],submitConfig={},jobstatus=None,db=None):
    jobname= jobname if jobname else name
    if not os.path.exists(logdir):
        os.mkdir(logdir)
    status=""
    try:
        if db.addRecord(name,runtype,STATUS=status) or not os.path.exists(f'{logdir}/{jobname}.sh'):
            with open(f'{logdir}/{jobname}.sh','w') as w:
                w.write("set -euxo pipefail \n")
                w.write(command)
            status='waiting'
            db.changeStatue(name,'waiting')
        elif db.getStatus(name) == 'running' or db.getStatus(name).endswith('failed') : # or not os.path.exists(f'{logdir}/{jobname}.successed'):
            status='waiting'
            db.changeStatue(name,'waiting')
        else:
            status = db.getStatus(name)
    except:
        pass
    
    if jobstatus:
        status=jobstatus
        db.changeStatue(name,jobstatus)

    taskInfo={
        'name':name,
        'jobname':jobname,
        'status':status,
        'dependence':dependence,
        'runType':runtype,
        'sh':f'{logdir}/{jobname}.sh',
        'submitConfig':submitConfig,
        'redo':0
    }
    return(taskInfo)
