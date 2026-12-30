#!/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3

import os
import argparse
from log.db import managerDB
from prettytable import PrettyTable
import time

def showAll(dbPath="./log/sqlite3.db"):
    if os.path.exists(dbPath):
        db=managerDB(dbPath)
    else:
        print('no sqlite3 db exists! ' +dbPath)
        #sys.exit(1)
        return('')
    table = PrettyTable(['task','status','start','end','runtime(h)'])
    for task in sorted(db.showAllTask(show=False),key=lambda y:y[0]):
        name=task[0]
        nhours='-'
        if all( task[3:5]) :
            nhours=runtime(task[3],task[4])
        table.add_row([task[0],task[2],task[3],task[4],nhours])
    return(table)    
def runtime(start,end):
    return(round((time.mktime(time.strptime(end,"%Y-%m-%d %H:%M:%S"))- time.mktime(time.strptime(start,"%Y-%m-%d %H:%M:%S")))/3600,2))



if __name__=="__main__":
    parser = argparse.ArgumentParser(description = 'Program to  change task status.')
    parser.add_argument('-wd', type=str, help='workdir dirctory', required=False,default='./')
    parser.add_argument('-changeToFinished', type=str, help='change task to finished', required=False,default="")
    parser.add_argument('-changeToWaiting', type=str, help='change task to waiting', required=False,default="")
    parser.add_argument('-changeToFailed', type=str, help='change task to failed', required=False,default="")
    parser.add_argument('-listAll', action='store_true', help='list all task', default=False)
    args = parser.parse_args()

    if not any([args.changeToFinished,args.changeToWaiting,args.changeToFailed]) or args.listAll:
        print(showAll(dbPath=args.wd+"/log/sqlite3.db"))
    
    db=managerDB(dbPath=args.wd+'/log/sqlite3.db')

    taskToChange_dict={}
    if args.changeToFinished:
        for task in args.changeToFinished.split(","):
            if task=='' or db.isNewRecord(task):continue
            taskToChange_dict[task]='finished'
    if args.changeToWaiting:
        for task in args.changeToWaiting.split(","):
            if task=='' or db.isNewRecord(task):continue
            taskToChange_dict[task]='waiting'
    if args.changeToFailed:
        for task in args.changeToFailed.split(","):
            if task=='' or db.isNewRecord(task):continue
            taskToChange_dict[task]='failed'

    for task in taskToChange_dict:
        db.changeStatue(task,taskToChange_dict[task])

