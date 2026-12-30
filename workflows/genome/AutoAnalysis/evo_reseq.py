#!/PERSONALBIO/work/genome/g00/software/local/bin/python3

import os
import sys
import yaml
from time import localtime , strftime

from library.findLibraryData import *

#from taskManager import submit

from command.evoCommand import *

import argparse
import logging

from log.db import managerDB

from taskManager.task import run,changeTaskStatus
from taskManager.utils import makeTask

os.environ['PATH']  =   os.environ['PATH'] + ':/opt/gridview/pbs/dispatcher/bin/' + ':/PERSONALBIO/Work/Genome/G04/.local/lsf_cmd'

formatter = logging.Formatter('%(asctime)s %(levelname)s %(message)s')
formatter.datefmt="%Y-%m-%d %H:%M:%S"
handle = logging.FileHandler('./log.{}.txt'.format(strftime("%Y%m%d%H%M%S", localtime())))
handle.setLevel(logging.INFO)
handle.setFormatter(formatter)
console = logging.StreamHandler()
console.setLevel(logging.INFO)
console.setFormatter(formatter)

loger=logging.getLogger()



def main(task_dict,db=None,yamlFile=None):
    if not run(task_dict,db,'slurm',yamlFile=yamlFile):
        loger.error('same jobs were failed, command exit with code 1 , please check!')
        sys.exit(1)

def creatJobs(config,db=None):
    if not os.path.exists('./raw_fastq.txt'):
        rawPath='/PERSONALBIO/Work/Genome/Datum/' if config['projectID'].startswith('GPL') else '/PERSONALBIO/Work/Mg/Datum/'
        findLibraryData(rawPath,config['projectID'],config['library'],"./")
        loger.info("create raw_fastq.txt !")
    else:
        loger.info("use exist raw_fastq.txt !")
    if not os.path.exists('./log'):
        os.mkdir('./log')
    task_dict={}
    if not os.path.exists('./0_Reference/split_bed'):
        os.mkdir('./0_Reference/split_bed')
        os.system("cd ./0_Reference/split_bed && /PERSONALBIO/work/genome/g04/bin/Reseq/group_to_bed.py ../Genome.dict  60")
    loger.info("reading splited bed file!")
    chrList=[]
    for bed in os.listdir('./0_Reference/split_bed'):
        chrList.append(bed[0:-4])


    loger.info("initial reference jobs!")
    reference_task=makeTask('reference',logdir='./log/reference',jobname=config['projectID']+'_reference',command=referenceCommand.format(split_num=60),runtype='slurm',submitConfig={'queue':'Batch1'},db=db)
    task_dict[reference_task['name']]=reference_task

    loger.info("initial rawdata fastqc hqdata fastqsummary mapping markdup realign sv cnv jobs!")

    rawdata_task=makeTask('rawdata',logdir='./log/rawdata',jobname=config['projectID']+'_rawdata',command=rawDataCommand,runtype='slurm',submitConfig={'queue':'Batch1'},db=db)
    task_dict[rawdata_task['name']]=rawdata_task
    for sample in config['sample']:
        #fastqc_task=makeTask(f'fastqc_{sample}',logdir='./log/fastqc',jobname=config['projectID']+f'_fastqc_{sample}',command=fastqcCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=['rawdata'],db=db)
        #task_dict[fastqc_task['name']]=fastqc_task

        hqdata_task=makeTask(f'hqdata_{sample}',logdir='./log/hqdata',jobname=config['projectID']+f'_hqdata_{sample}',command=hqdataCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=['rawdata'],db=db)
        task_dict[hqdata_task['name']]=hqdata_task

        #fastqsummary_task=makeTask(f'fastqsummary_{sample}',logdir='./log/fastqSummary',jobname=config['projectID']+f'_fastqsummary_{sample}',command=fastqsummaryCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=[f'hqdata_{sample}'],db=db)
        #task_dict[fastqsummary_task['name']]=fastqsummary_task

        fastqmd5_task=makeTask(f'fastqmd5_{sample}',logdir='./log/fastqmd5',jobname=config['projectID']+f'_fastqmd5_{sample}',command=fastqmd5Command.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1'},dependence=[f'hqdata_{sample}'],db=db)
        task_dict[fastqmd5_task['name']]=fastqmd5_task

        mapping_task=makeTask(f'mapping_{sample}',logdir='./log/mapping',jobname=config['projectID']+f'_mapping_{sample}',command=mappingCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1','ncpu':5},dependence=[f'hqdata_{sample}','reference'],db=db)
        task_dict[mapping_task['name']]=mapping_task

        if config['GBS']:
            realign_task=makeTask(f'realign_{sample}',logdir='./log/realign',jobname=config['projectID']+f'_realign_{sample}',command=realignGBSCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'markdup_{sample}'],db=db)
            task_dict[realign_task['name']]=realign_task
            
        else:
            markdup_task=makeTask(f'markdup_{sample}',logdir='./log/markdup',jobname=config['projectID']+f'_markdup_{sample}',command=markdupCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'mapping_{sample}'],db=db)
            task_dict[markdup_task['name']]=markdup_task

            realign_task=makeTask(f'realign_{sample}',logdir='./log/realign',jobname=config['projectID']+f'_realign_{sample}',command=realignCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'markdup_{sample}'],db=db)
            task_dict[realign_task['name']]=realign_task

        mapstat_task=makeTask(f'mapstat_{sample}',logdir='./log/mapstat',jobname=config['projectID']+f'_mapstat_{sample}',command=mapStatCommand.format(sample=sample),runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'realign_{sample}'],db=db)
        task_dict[mapstat_task['name']]=mapstat_task

    

    loger.info("initial variant jobs")
    dependence=[ f"realign_{x}" for x in config['sample']]
    for chr in chrList:
        callvariant_task=makeTask(f'callvariant_{chr}',logdir='./log/callvariant',jobname=config['projectID']+f'_callvariant_{chr}',command=callVariantCommand.format(chr=chr),runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=dependence+['reference'],db=db)
        task_dict[callvariant_task['name']]=callvariant_task

    concat_task=makeTask(f'concat',logdir='./log/concat',jobname=config['projectID']+f'_concat',command=concatCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'callvariant_{chr}' for chr in chrList],db=db)
    task_dict[concat_task['name']]=concat_task
        
    vcfstat_task=makeTask(f'vcfstat',logdir='./log/vcfstat',jobname=config['projectID']+f'_vcfstat',command=vcfStatCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[vcfstat_task['name']]=vcfstat_task

    annovar_task=makeTask(f'annovar',logdir='./log/annovar',jobname=config['projectID']+f'_annovar',command=annovarCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[annovar_task['name']]=annovar_task


    pca_task=makeTask(f'pca',logdir='./log/pca',jobname=config['projectID']+f'_pca',command=pcaCommand,runtype='slurm',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[pca_task['name']]=pca_task

    tree_task=makeTask(f'tree',logdir='./log/tree',jobname=config['projectID']+f'_tree',command=treeCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[tree_task['name']]=tree_task

    structure_task=makeTask(f'structure',logdir='./log/structure',jobname=config['projectID']+f'_structure',command=structureCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[structure_task['name']]=structure_task

    for num in range(1,11):
        admixture_task=makeTask(f'admixture_{num}',logdir='./log/structure',jobname=config['projectID']+f'_admixture_{num}',command=admixtureCommand.format(i=num),runtype='slurm',submitConfig={'queue':'Batch3','ncpu':4},dependence=[f'structure' ],db=db)
        task_dict[admixture_task['name']]=admixture_task

    structureplot_task=makeTask(f'structureplot',logdir='./log/structure',jobname=config['projectID']+f'_structureplot',command=structureplotCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'admixture_{num}' for num in range(1,11)],db=db)
    task_dict[structureplot_task['name']]=structureplot_task


    diversity_task=makeTask(f'diversity',logdir='./log/diversity',jobname=config['projectID']+f'_diversity',command=diversityCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[diversity_task['name']]=diversity_task

    tajimad_task=makeTask(f'tajimad',logdir='./log/tajimad',jobname=config['projectID']+f'_tajimad',command=tajimadCommand,runtype='slurm',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[tajimad_task['name']]=tajimad_task

    ld_task=makeTask(f'ld',logdir='./log/ld',jobname=config['projectID']+f'_ld',command=ldCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[ld_task['name']]=ld_task


    gmatrix_task=makeTask(f'gmatrix',logdir='./log/gmatrix',jobname=config['projectID']+f'_gmatrix',command=gmatrixCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'structure' ],db=db)
    task_dict[gmatrix_task['name']]=gmatrix_task

    ibs_task=makeTask(f'ibs',logdir='./log/ibs',jobname=config['projectID']+f'_ibs',command=ibsCommand,runtype='slurm',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'structure' ],db=db)
    task_dict[ibs_task['name']]=ibs_task

    treemix_task=makeTask(f'treemix',logdir='./log/treemix',jobname=config['projectID']+f'_treemix',command=treemixCommand,runtype='slurm',submitConfig={'queue':'Batch3','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[treemix_task['name']]=treemix_task

    sweep_task=makeTask(f'sweep',logdir='./log/sweep',jobname=config['projectID']+f'_sweep',command=sweepCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'concat' ],db=db)
    task_dict[sweep_task['name']]=sweep_task

    roh_task=makeTask(f'roh',logdir='./log/roh',jobname=config['projectID']+f'_roh',command=rohCommand,runtype='slurm',submitConfig={'queue':'Batch1','ncpu':2},dependence=[f'concat' ],db=db,jobstatus='finished')
    task_dict[roh_task['name']]=roh_task

    dependence=[ task for task in task_dict]
    report_task=makeTask('report',logdir='./log/report',jobname=config['projectID']+f'_report',command=reportCommand.format(**config),runtype='local',db=db,dependence=dependence)
    task_dict[report_task['name']]=report_task

    return(task_dict)
    #if not run(task_dict,'slurm'):
    #    loger.error('same jobs were failed, command exit with code 1 , please check!')
    #    sys.exit(1)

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
    parser.add_argument('-GBS', type=str, help='GBS：简化文库', default=False,action='store_true')
    parser.add_argument('-map', type=str, help='sampleID\\tlibraryID', required=True)
    parser.add_argument('-projectID', type=str, help='开题单号', default='XXXXXXXX')
    parser.add_argument('-contractID', type=str, help='合同号', default='XXXXXXXX')
    parser.add_argument('-address', type=str, help='客户地址', default='XXXXXXXX')
    parser.add_argument('-initOnly', help='only init the project，not run', default=False,action='store_true')
    parser.add_argument('-verbose', help='verbose', default=False,action='store_true')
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
    loger.setLevel(logging.DEBUG)
    loger.addHandler(console)
    loger.addHandler(handle)

    if not os.path.exists('./Map.png'):
        os.system('python3 /PERSONALBIO/work/genome/g04/bin/Evo/plotMap.py '+args.map)

    db=managerDB(dbPath='./log/sqlite3.db')
    config={'sample':{},'library':{},'projectID':args.projectID,'contractID':args.contractID,'address':args.address}
    config['GBS']= args.GBS
    loger.info("loading sample infomation！")
    with open(args.map,"r") as f:
        pop=open('pop_map',"w")
        for line in f:
            data = line.strip().split("\t")
            config['library'][data[1]] = data[0]
            config['sample'][data[0]] = data[1]
            if len(data) < 3 :
                loger.error('map file is less than 3 column')
                sys.exit(1)
            pop.write("\t".join([data[0],data[2]])+"\n")
        pop.close()
    tasks=creatJobs(config,db)
    if args.initOnly:
        sys.exit(0)
    main(tasks,db)


'''
    if not os.path.isfile('log/config.yml'):
        tasks=creatJobs(config,db)
        with open('log/config.yml','w') as f:
            #[ tasks[task].pop('sqlite3') for task in tasks]
            yaml.dump(tasks,f)
    else:
        tasks=yaml.load(open('log/config.yml','r'), Loader=yaml.FullLoader)
        for task in tasks:
            if tasks[task]['status'] == 'failed':
                changeTaskStatus(tasks[task],'waiting',db)
                tasks[task]['redo']=0
'''