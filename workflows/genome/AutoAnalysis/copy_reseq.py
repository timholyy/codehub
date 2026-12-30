#!/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/python3

import os
import sys

from library.findLibraryData import *

from taskManager import submit

from command.reseqCommand import *

import argparse
import logging

from log.db import managerDB

from taskManager.task import *
from taskManager.utils import makeTask

os.environ['PATH']  = '/PERSONALBIO/Publicsoftware/python/Python-3.7.0/bin/:' + os.environ['PATH'] + ':/opt/gridview/pbs/dispatcher/bin/' + ':/PERSONALBIO/Work/Genome/G04/.local/lsf_cmd'

formatter = logging.Formatter('%(asctime)s %(levelname)s %(message)s')
formatter.datefmt="%Y-%m-%d %H:%M:%S"
handle = logging.FileHandler('./log.txt')
handle.setLevel(logging.INFO)
handle.setFormatter(formatter)
console = logging.StreamHandler()
console.setLevel(logging.INFO)
console.setFormatter(formatter)

loger=logging.getLogger()


def main(task_dict,db=None,yamlFile=None):
    if not run(task_dict,db,'pbs',yamlFile=yamlFile):
        loger.error('same jobs were failed, command exit with code 1 , please check!')
        sys.exit(1)



def creatJobs(config,db=None):
    if not os.path.exists('./raw_fastq.txt'):
        rawPath='/PERSONALBIO/Work/Genome/Datum/' if config['projectID'].startswith('GPL') else '/PERSONALBIO/Work/Mg/Datum/'
        findLibraryData(rawPath,config['projectID'],config['library'],"./")
        loger.info("create raw_fastq.txt !")
    if not os.path.exists('./log'):
        os.mkdir('./log')
    task_dict={}

    loger.info("initial reference jobs!")
    split_num=10 
    if config['variantModel'] == 'all' :
        split_num = 40
    elif config['projectID'].startswith('Mg') :
        split_num=1
    elif len(config['library']) < 20 :
        split_num=30
    elif len(config['library']) < 60 :
        split_num=5
    else:
        split_num = 2 


    reference_task=makeTask('reference',logdir='./log/reference',jobname=config['projectID']+'_reference',command=referenceCommand.format(annoType=config['speciesType'],split_num=split_num),runtype='pbs',submitConfig={'queue':'Batch1'},db=db)
    task_dict[reference_task['name']]=reference_task
    if not run(task_dict,db,'pbs'):
        loger.error('same jobs were failed, command exit with code 1 , please check!')
        sys.exit(1)

    loger.info("reading splited bed file!")
    chrList=[]
    for bed in os.listdir('./0_Reference/split_bed'):
        chrList.append(bed[0:-4])


    loger.info("initial rawdata fastqc hqdata fastqsummary mapping markdup realign sv cnv jobs!")

    rawdata_task=makeTask('rawdata',logdir='./log/rawdata',jobname=config['projectID']+'_rawdata',command=rawDataCommand,runtype='local',db=db)
    task_dict[rawdata_task['name']]=rawdata_task
    for sample in config['sample']:
        fastqc_task=makeTask(f'fastqc_{sample}',logdir='./log/fastqc',jobname=config['projectID']+f'_fastqc_{sample}',command=fastqcCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch1'},dependence=['rawdata'],db=db)
        task_dict[fastqc_task['name']]=fastqc_task

        hqdata_task=makeTask(f'hqdata_{sample}',logdir='./log/hqdata',jobname=config['projectID']+f'_hqdata_{sample}',command=hqdataCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch1'},dependence=['rawdata'],db=db)
        task_dict[hqdata_task['name']]=hqdata_task

        fastqsummary_task=makeTask(f'fastqsummary_{sample}',logdir='./log/fastqSummary',jobname=config['projectID']+f'_fastqsummary_{sample}',command=fastqsummaryCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch1'},dependence=[f'hqdata_{sample}'],db=db)
        task_dict[fastqsummary_task['name']]=fastqsummary_task

        mapping_task=makeTask(f'mapping_{sample}',logdir='./log/mapping',jobname=config['projectID']+f'_mapping_{sample}',command=mappingCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'hqdata_{sample}','reference'],db=db)
        task_dict[mapping_task['name']]=mapping_task

        markdup_task=makeTask(f'markdup_{sample}',logdir='./log/markdup',jobname=config['projectID']+f'_markdup_{sample}',command=markdupCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'mapping_{sample}'],db=db)
        task_dict[markdup_task['name']]=markdup_task

        realign_task=makeTask(f'realign_{sample}',logdir='./log/realign',jobname=config['projectID']+f'_realign_{sample}',command=realignCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':4},dependence=[f'markdup_{sample}'],db=db)
        task_dict[realign_task['name']]=realign_task

        sv_task=makeTask(f'sv_{sample}',logdir='./log/sv',jobname=config['projectID']+f'_sv_{sample}',command=svCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'realign_{sample}'],db=db)
        task_dict[sv_task['name']]=sv_task

        cnv_task=makeTask(f'cnv_{sample}',logdir='./log/cnv',jobname=config['projectID']+f'_cnv_{sample}',command=cnvCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'realign_{sample}'],db=db)
        task_dict[cnv_task['name']]=cnv_task

    
    allBam=False
    if config['variantModel'] == 'all':
        loger.info("change variantModel to all , will run gatk with all sample togther")
        samples=['Total']
        allBam=True
    else :
        samples=config['sample']
    
    projectType='G'
    if config['projectID'].startswith('MgPL'):
        projectType='Mg'

    loger.info("initial variant jobs")
    for sample in samples:
        bamtag='*' if allBam else sample
        for chr in chrList:
            dependence=[f"realign_{sample}"] if not allBam else [ f"realign_{x}" for x in config['sample']]
            callvariant_task=makeTask(f'callvariant_{chr}_{sample}',logdir='./log/callvariant',jobname=config['projectID']+f'_callvariant_{chr}_{sample}',command=callVariantCommand.format(sample=sample,bamtag=bamtag,type=projectType,chr=chr),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=dependence+['reference'],db=db)
            task_dict[callvariant_task['name']]=callvariant_task

        concat_task=makeTask(f'concat_{sample}',logdir='./log/concat',jobname=config['projectID']+f'_concat_{sample}',command=concatCommand.format(sample=sample,type=projectType),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'callvariant_{chr}_{sample}' for chr in chrList],db=db)
        task_dict[concat_task['name']]=concat_task
        
        vcfstat_task=makeTask(f'vcfstat_{sample}',logdir='./log/vcfstat',jobname=config['projectID']+f'_vcfstat_{sample}',command=vcfStatCommand.format(sample=sample),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'concat_{sample}' ],db=db)
        task_dict[vcfstat_task['name']]=vcfstat_task

        annovar_task=makeTask(f'annovar_{sample}',logdir='./log/annovar',jobname=config['projectID']+f'_annovar_{sample}',command=annovarCommand.format(sample=sample,annoType=config['speciesType']),runtype='pbs',submitConfig={'queue':'Batch2','ncpu':2},dependence=[f'concat_{sample}' ],db=db)
        task_dict[annovar_task['name']]=annovar_task
    for sample in config['sample']:
        concat=f'concat_Total' if config['variantModel'] == 'all' else f'concat_{sample}'
        variantName='Total' if config['variantModel'] == 'all' else sample
        circos_task=makeTask(f'circos_{sample}',logdir='./log/circos',jobname=config['projectID']+f'_circos_{sample}',command=circosCommand.format(sample=sample,variantName=variantName),runtype='pbs',submitConfig={'queue':'Batch1','ncpu':2},dependence=[concat,f'cnv_{sample}',f'sv_{sample}' ],db=db)
        task_dict[circos_task['name']]=circos_task


    dependence=[ task for task in task_dict]
    report_task=makeTask('report',logdir='./log/report',jobname=config['projectID']+f'_report',command=reportCommand.format(**config),runtype='local',db=db,dependence=dependence)
    task_dict[report_task['name']]=report_task
    return(task_dict)
'''
    config['date']=time.strftime("%Y年%m月%d日", time.localtime())
    with open('project.txt',"w") as w:
        w.write(projectText.format(sampleNumber=len(config['sample'].keys()),**config))
    for sample in config['sample']:
        
        command=reportCommand.format(sample=sample,date=time.strftime("%Y年%m月%d日", time.localtime()),address=config['address'])
        dependence=['rawdata',f'fastqc_{sample}',f'hqdata_{sample}',f'ntStat_{sample}',f'fastqsummary_{sample}',f'survey_{sample}']
        report_task=makeTask(f'report_{sample}',logdir='./log',jobname=config['projectID']+f'_report_{sample}',command=command,runtype='local',db=db,dependence=dependence)
        task_dict[report_task['name']]=report_task
    run(task_dict,'pbs')
'''

if __name__=="__main__":
    parser = argparse.ArgumentParser(description = 'Program to analysis Survey.')
    parser.add_argument('-wd', type=str, help='workdir dirctory', required=False,default='./')
    parser.add_argument('-map', type=str, help='sampleID\\tlibraryID', required=True)
    parser.add_argument('-projectID', type=str, help='开题单号', default='XXXXXXXX')
    parser.add_argument('-contractID', type=str, help='合同号', default='XXXXXXXX')
    parser.add_argument('-address', type=str, help='客户地址', default='XXXXXXXX')
    parser.add_argument('-variantModel', help='use single/all sample to call variant', default='single')
    parser.add_argument('-speciesType', help='euk or prot ', default='euk')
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

    db=managerDB(dbPath='./log/sqlite3.db')
    config={'sample':{},'library':{},'projectID':args.projectID,'contractID':args.contractID,'address':args.address,'variantModel':args.variantModel,'speciesType':args.speciesType}
    loger.info("loading sample infomation!")
    with open(args.map,"r") as f:
        for line in f:
            sample,library = line.strip().split("\t")
            config['library'][library]=sample
            config['sample'][sample]=library
    if not os.path.isfile('log/config.yml'):
        tasks=creatJobs(config,db)
        with open('log/config.yml','w') as f:
            #[ tasks[task].pop('sqlite3') for task in tasks]
            yaml.dump(tasks,f)
    else:
        tasks=yaml.load(open('log/config.yml','r'), Loader=yaml.FullLoader)

    if args.initOnly:
        sys.exit(0)
    
    main(tasks,db,yamlFile='log/config.yml')

