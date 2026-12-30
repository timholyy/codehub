import subprocess
import os
import re


clusterConfig={
    'lsf':{
        'queue':'psnpublic',
        'ncpu':1,
        'resouce':'span(hosts=1)'
    },
        'pbs':{
        'queue':'Batch1',
        'ncpu':1
    }
}



class clusterMission(object):
    def __init__(self,job,jobname,queue,logdir="./",resouce="span(hosts=1)",ncpu=1,node=None):
        self.job=job
        self.queue=queue
        self.resource=resouce 
        self.ncpu=ncpu
        self.node=node
        self.jobname=jobname
        self.status=None
        self.logdir=logdir
        self.command=None
        self.subprocess=None
        self.jobid=None
        if not os.path.exists(self.logdir):
            os.system(f"mkdir -p {self.logdir}")
    def run(self):
        #print(self.command)
        subp=subprocess.Popen(self.command,shell=True,stdout=subprocess.PIPE,encoding="utf-8")
        subp.wait()
        if subp.poll() !=0:
            print("submit {} with none zore code, error msg:\n{}".format(self.job,subp.communicate()[0]))
            self.status="submitfaild"
        else:
            self.jobid=subp.communicate()[0]
    def finished(self):
        return(self.status == "finished")
    def failed(self):
        return(self.status == "failed")
    def running(self):
        return(self.status == "running")
    def waiting(self):
        return(self.status == "waiting")
    def submitfaild(self):
        return(self.status == "submitfailed")

class slurmMission(clusterMission):
    def __init__(self,job,jobname,queue,logdir="./",ncpu=1,walltime=None,mem=None):
        super(slurmMission,self).__init__(job=job,jobname=jobname,queue=queue,logdir=logdir,ncpu=ncpu)
        if mem == None: mem = "{}G".format(ncpu * 6)
        self.mem=mem
        if walltime ==None: walltime="9-0:0:0"
        self.time=walltime
        self.status = "waiting"

    def submit(self):
        with open(f'{self.logdir}/{self.jobname}.slurm','w') as w:
            w.write(
f'''#!/bin/bash
#SBATCH -J {self.jobname}
#SBATCH -o {self.logdir}/{self.jobname}.%j.o
#SBATCH -e {self.logdir}/{self.jobname}.%j.e
#SBATCH -p {self.queue}
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c {self.ncpu}
#SBATCH --mem {self.mem}
#SBATCH -t {self.time}
sh {self.job} && touch {self.logdir}/{self.jobname}.successed || touch {self.logdir}/{self.jobname}.failed
'''
            )
        self.command=f"sbatch  {self.logdir}/{self.jobname}.slurm"
        self.run()
        if not self.submitfaild():
            searchOb=re.search(r"Submitted batch job (\d+)",self.jobid,re.M)
            if searchOb:
                self.jobid=searchOb.group(1)
            else :
                self.status="failed"
    def check(self):
        if os.path.exists(f'{self.logdir}/{self.jobname}.successed'):
            self.status="finished"
            return(True)
        elif os.path.exists(f'{self.logdir}/{self.jobname}.failed'):
            self.status="failed"
            return(True)
        else:
            return(False)
class lsfMission(clusterMission):
    def __init__(self,job,jobname,queue,logdir="./",resouce="span(hosts=1)",ncpu=1):
        super(lsfMission,self).__init__(job=job,jobname=jobname,queue=queue,logdir=logdir,ncpu=ncpu)
        self.status = "waiting"
    def submit(self):
        with open(f'{self.logdir}/{self.jobname}.lsf','w') as w:
            w.write(
f'''#BSUB -J {self.jobname}
#BSUB -o {self.logdir}/{self.jobname}.%J.o
#BSUB -e {self.logdir}/{self.jobname}.%J.e
#BSUB -q {self.queue}
#BSUB -R {self.resouce}
#BSUB -n {self.ncpu}
sh {self.job} 
'''
            )
        self.command=f"bsub < {self.logdir}/{self.jobname}.lsf"
        self.run()
        if not self.submitfaild():
            searchOb=re.search(r"Job <(\d+)>",self.jobid,re.M)
            if searchOb:
                self.jobid=searchOb.group(1)
            else :
                self.status="failed"
    def check(self):
        if os.path.exists(f'{self.logdir}/{self.jobname}.{self.jobid}.o'):
            with open(f'{self.logdir}/{self.jobname}.{self.jobid}.o','r') as f:
                f.readline()
                if f.readline().strip().endswith('Done'):
                    self.status="finished"
                else:
                    self.status="failed"
            return(True)
        else:
            return(False)

class pbsMission(clusterMission):
    def __init__(self,job,jobname,queue,logdir="./",resouce="span(hosts=1)",ncpu=1,node=1):
        super(pbsMission,self).__init__(job=job,jobname=jobname,queue=queue,logdir=logdir,ncpu=ncpu,node=node)
        self.status = "waiting"
    def submit(self):
        with open(f'{self.logdir}/{self.jobname}.pbs','w') as w:
            w.write(
f'''#PBS -N {self.jobname}
#PBS -l nodes={self.node}:ppn={self.ncpu}
#PBS -q {self.queue}
#PBS -e {self.logdir}
#PBS -o {self.logdir}
hostname
sh {self.job} && touch {self.logdir}/{self.jobname}.successed || touch {self.logdir}/{self.jobname}.failed
'''
            )
        if os.path.exists(f"{self.logdir}/{self.jobname}.successed"):
            os.remove(f"{self.logdir}/{self.jobname}.successed")
        if os.path.exists(f"{self.logdir}/{self.jobname}.failed"):
            os.remove(f"{self.logdir}/{self.jobname}.failed")
        
        self.command=f"qsub -d $(pwd) < {self.logdir}/{self.jobname}.pbs"
        #print(self.command)
        self.run()
        if not self.submitfaild():
            searchOb=re.search(r"^(\d+)",self.jobid,re.M)
            if searchOb:
                self.jobid=searchOb.group(1)
            else :
                self.status="failed"
    def check(self):
        if os.path.exists(f'{self.logdir}/{self.jobname}.successed'):
            self.status="finished"
            return(True)
        elif os.path.exists(f'{self.logdir}/{self.jobname}.failed'):
            self.status="failed"
            return(True)
        else:
            return(False)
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
            jobId=running.get()
            if jobId in jobs :
                running.put(jobId)
            else:
                finished.put(jobId)