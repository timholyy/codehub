#!/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3

import os
import sys 
import yaml
import re
from prettytable import PrettyTable
import time


from log.db import managerDB




def showDetail(dbPath="./log/sqlite3.db"):
    if os.path.exists(dbPath):
        db=managerDB(dbPath)
    else:
        print('no sqlite3 db exists! ' +dbPath)
        #sys.exit(1)
        return('')
    sample=set()
    summary={}
    for task in db.showAllTask(show=False):
        name=task[0]
        task_match=re.findall(r'(\w+?)_(.+)',name)
        if task_match :
            sample.add(task_match[0][1])
            summary.setdefault(task_match[0][0],{})
            summary[task_match[0][0]].update( {task_match[0][1]:task[2]})
        else:
            summary[name]=task[2]
    samples=[x for x in sample]
    samples.sort()
    table = PrettyTable(['']+samples)
    for task in summary:
        rowtable=[task]
        for sample in samples:
            if sample in summary[task]:
                rowtable.append(summary[task][sample])
            elif type(summary[task]) == str :
                rowtable.append(summary[task])
            else:
                rowtable.append(None)
        table.add_row(rowtable)
    return(table)    

def getSummary(dbPath="./log/sqlite3.db"):
    if os.path.exists(dbPath):
        db=managerDB(dbPath)
    else:
        print('no sqlite3 db exists! ' +dbPath)
        #sys.exit(1)
        return('')
    status=set()
    summary={}
    for task in db.showAllTask(show=False):
        name=task[0]
        task_match=re.sub(r'_.*','',name)
        if task_match :
            summary.setdefault(task_match,{})
            summary[task_match].setdefault(task[2],0)
            summary[task_match][task[2]]+=1
            status.add(task[2])
    status=[x for x in status]
    status.sort()
    table = PrettyTable(['']+status)
    print(summary)
    for task in summary:
        rowtable=[task]
        for statue in status:
            rowtable.append(summary[task].get(statue,0))
        table.add_row(rowtable)
    return(table)    
   
def showfailed(dbPath="./log/sqlite3.db"):
    if os.path.exists(dbPath):
        db=managerDB(dbPath)
    else:
        print('no sqlite3 db exists! ' +dbPath)
        #sys.exit(1)
        return('')
    table = PrettyTable(['task','status'])
    for task in db.showAllTask(show=False):
        name=task[0]
        if task[2].endswith('failed') :
            table.add_row([task[0],task[2]])
    return(table)    
    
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


def showDAG(yamlFile="./log/config.yml",dbPath='./log/sqlite3.db'):
    import networkx as nx
    import matplotlib.pyplot as plt
    sys.path.append('/PERSONALBIO/Work/Genome/G04/.local/lib/python3.7/site-packages/pygraphviz')
    if os.path.exists(dbPath):
        db=managerDB(dbPath)
    else:
        print('no sqlite3 db exists! ' +dbPath)
        #sys.exit(1)
        return('')
    if os.path.exists(yamlFile):
        tasks=yaml.load(open(yamlFile,'r'), Loader=yaml.FullLoader)
    else:
        print('no yaml file exists! ' +yamlFile)
        #sys.exit(1)
        return('')
    class node(object):
        def __init__(self,name):
            self.name=name
            self.status={'finished':0,'waiting':0,'failed':0}
            self.dependence=set()
        def add_dependence(self,dep):
            self.dependence.add(dep)
        def add_status(self,status):
            if status not in ['finished','failed']:
                status='waiting'
            if status in self.status:
                self.status[status]+=1
        def __str__(self):
            return(self.name+"\n("+'|'.join([str(x) for x in self.status.values()])+")")
            #return(self.name)
    class net(object):
        def __init__(self):
            self.nodes={}
            self.dag=nx.MultiDiGraph()
        def add_node(self,name):
            if not name in self.nodes:
                self.nodes[name]=node(name)
        def add_node_dependence(self,name,dep):
            self.nodes[name].add_dependence(dep)
        def add_node_status(self,name,status):
            self.nodes[name].add_status(status)
        def add_edge(self):
            for node in self.nodes.values():
                self.dag.add_node(str(node),fillcolor=None)
            for node in self.nodes.values():    
                for dep in node.dependence:
                    self.dag.add_edge(str(self.nodes[dep]),str(node))
        
    task_net=net()
    for task in tasks.values():
        name=task['name']
        task_match=re.sub(r'_.*','',name)
        task_net.add_node(task_match)
        if task_match :
            for dep in task['dependence']:
                dep_match=re.sub(r'_.*','',dep)
                task_net.add_node_dependence(task_match,dep_match)
    for task in db.showAllTask(show=False):
        name=task[0]
        task_match=re.sub(r'_.*','',name)
        if task_match :
            if task_match in task_net.nodes:
                task_net.add_node_status(task_match,task[2])
    task_net.add_edge()
    pos = nx.nx_agraph.graphviz_layout(task_net.dag, prog='dot')
    plt.rcParams['figure.figsize']=( 10,10)
    nx.draw(task_net.dag, with_labels=True,pos=pos,font_size=9,node_size=1000,style="dashed",node_shape='s')
    plt.savefig('DAG.png',dpi=1000)


def runtime(start,end):
    return(round((time.mktime(time.strptime(end,"%Y-%m-%d %H:%M:%S"))- time.mktime(time.strptime(start,"%Y-%m-%d %H:%M:%S")))/3600,2))


if __name__=="__main__":
    usage=\
"""
python3 {} [showSummary,showDetail,showFailed,showAll,showDAG]

""".format(sys.argv[0])

    if any([x in sys.argv for x in ['-h','-help','--help']]) :
        print(usage)
    if len(sys.argv) < 2 or sys.argv[1] == 'showSummary' :
        print(getSummary())
    elif sys.argv[1] == "showFailed":
        print(showfailed())
    elif sys.argv[1] == 'showDetail':
        print(showDetail())
    elif sys.argv[1] == 'showAll':
        print(showAll())
    elif sys.argv[1] == 'showDAG':
        showDAG()
