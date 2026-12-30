import argparse
import os
import sys
from pickle import FALSE
import threading
import shutil
import datetime
import json
import time
import csv
import subprocess
# sys.path.append('/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3')
sys.path.append('/PERSONALBIO/work/singlecell/s04/proj_doing/Test/Cat')
from utils import *

cpslurm = "cp.slurm"
run_cmds=open("all.commands",'w')
os.system('mkdir log')
RootDir=os.path.abspath('./')
scriptdir = "/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_VDJ/stdpipeVDJ.v1.0"
seuratdir = "/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3"

def step1(species):
    genome_config="/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_VDJ/stdpipeVDJ.v1.0/multi.json"
    db_dic=json.load(open(genome_config))
    geneexpression=db_dic[species]['gene-expression']
    vdj=db_dic[species]['vdj']
    feature=db_dic[species]['feature']
    return geneexpression,vdj   

def PrepareCsv(indir,species,sample_info,immune,pid):
    sample_info_dic={}
    e = [];v=[];dd = []
    vv = []
    if not os.path.exists(indir+"/CellrangerOut/"):
        os.makedirs(indir+"/CellrangerOut/")
    os.chdir(indir+"/CellrangerOut/")
    genome_config="/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_VDJ/stdpipeVDJ.v1.0/multi.json"
    db_dic=json.load(open(genome_config))
    geneexpression=db_dic[species]['gene-expression']
    vdj=db_dic[species]['vdj']
    feature=db_dic[species]['feature']
    
    with open("config.csv", 'w', newline='') as file:
        writer = csv.writer(file)
        list = ['[gene-expression]'],\
        ['reference', step1(species)[0]],\
        ['include-introns','false'], \
        [], \
        ['[vdj]'],\
        ['reference', step1(species)[1]],\
        [],\
        ['[libraries]'],\
        ['fastq_id','fastqs','lanes','feature_types','subsample_rate']
        writer.writerows(list)
        
    for line in open("../"+sample_info):
         if not line.startswith("sample"):
                line=line.strip().split()
                sample_info_dic[line[0]]=line[1]
                
    for i in sample_info_dic.keys():
        e.append(i + ','+RootDir + '/1.raw_data/'+i+','+'1|2'+','+ 'Gene Expression,')
        if immune=='TCR': 
            v.append(i + '-T,'+RootDir + '/1.raw_data/'+i+'-T,'+'1|2'+','+ 'VDJ-T,')
        elif immune=="BCR":
            v.append(i + '-B,'+RootDir + '/1.raw_data/'+i+'-B,'+'1|2'+','+ 'VDJ-B,')
        elif immune=='ALL':
            v.append(i + '-T,'+RootDir + '/1.raw_data/'+i+'-T,'+'1|2'+','+ 'VDJ-T,')
            v.append(i + '-B,'+RootDir + '/1.raw_data/'+i+'-B,'+'1|2'+','+ 'VDJ-B,')

    dd = e +v
    print(dd)
    
    for i in dd:
        cc = [i,]
        print(cc)
        vv.append(cc)

    with open('new.csv', 'w', newline='') as csvfile:
        writer  = csv.writer(csvfile)
        writer.writerows(vv)

    cmdrun='/PERSONALBIO/work/singlecell/s01/.conda/envs/py4/bin/Rscript {}/put.R {}'.format(scriptdir,indir)
    pslurm='preparecsv.slurm'
    slurmdep(pslurm,'preparecsv',cmdrun,pid,1,"500M",batch)
    
    cmd=f'sbatch {pslurm}'
    pid = execCmd(cmd)
    os.chdir(indir)
    return pid


def RunMulti(indir,pid,sample_info_dic,ncore):
    pids = []
    os.chdir(indir+"/CellrangerOut/")
    for sample in sample_info_dic.keys():
        csv= indir+"/CellrangerOut/"+sample + '.csv'
        cmdrun="/PERSONALBIO/work/singlecell/s00/software/cellranger-6.0.0/bin/cellranger multi --id={} --csv={}  --localcores {}".format(sample,csv,ncore)
        mslurm="multi."+sample+".slurm"
        slurmdep(mslurm,"multi",cmdrun,pid,ncore,"80G",batch)
        cmd=f'sbatch {mslurm}'
        pidm = execCmd(cmd)
        pids.append(pidm)
    os.chdir(indir)
    return pids

def PrePareCellranger(pid,indir,sample_info_dic):
    cmdrun = ""
    for sample in sample_info_dic.keys():
        if(not os.path.exists(os.path.join(indir,"summary","02_cellranger",sample))):
            os.makedirs(os.path.join(indir,"summary","02_cellranger",sample))
        srun = "cp -r "+os.path.join(indir,"CellrangerOut",sample,"outs/per_sample_outs") + " "+ os.path.join(indir,"summary","02_cellranger",sample)+";"
        cmdrun=cmdrun+srun
    slurmdep(cpslurm,"copy",cmdrun,":".join(list(map(str,pid))),1,"50M",batch)
    cmd1="sbatch {}".format(cpslurm)
    outid = execCmd(cmd1)
    return(outid)
    
def RunSeurat(species,mt,mt_cut,pid,cellranger,gather,workdir,double):
    os.chdir(workdir)
    cmdrun = ''
    nsample = len(open(workdir+"/sample.txt",'r').readlines())
    srun = "cp /PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3/seurat.R summary/seurat.R;"
    srun2 ="source {}/cp.sh ;cd summary; Rscript {}/seurat.R -t {} -m {} -f {} -g {} -i ".format(scriptdir,seuratdir,species,mt,mt_cut,gather)
    cmdrun = srun + srun2
    if double:
            cmdrun = cmdrun + "-d;"
    stslurm="st.slurm"
    slurmdep(stslurm,"seurat",cmdrun,pid,1,str(nsample*20)+"G",batch)
    run = "sbatch {};".format(stslurm)
    outid = execCmd(run)
    return outid

def RunVDJ(indir,pid,sample_info_dic):
    cmdrun="source activate /PERSONALBIO/work/singlecell/s01/.conda/envs/py4;Rscript {}/vdj.R -i {}".format(scriptdir,indir)
    vdjslurm="vdj.slurm"
    slurmdep(vdjslurm,"vdj",cmdrun,pid,1,str(len(sample_info_dic.keys())*10)+"G",batch)
    cmd = "sbatch {}".format(vdjslurm)
    pid = execCmd(cmd)
    return pid

def Format(pid,immunetype,species,nsample,partner):
    cmdrun="source {}/format.sh  {} {} {} {}".format(scriptdir,species,nsample,partner,immunetype)
    formatslurm="format.slurm"
    slurmdep(formatslurm,"format",cmdrun,pid,1,str(20)+"M",batch)
    cmd = "sbatch {}".format(formatslurm)
    pid = execCmd(cmd)
    return pid

def main():
    parser = argparse.ArgumentParser(description='Process some integers.')
    parser.add_argument('--sample_info', type=str,default="sample_info.txt",help='sample info')
    parser.add_argument('--sample', type=str,default="sample.txt",help='sample txt')
    parser.add_argument('--datamanage', required=True,default='/PERSONALBIO/work/datamanage/Datum/singlecell/2023/',type=str,
                        help='library data path')
    parser.add_argument('--species',required=True,type=str,
                        default='hsa',
                        help='choose species,related to genome and database to use ')
    parser.add_argument('--cellranger',action='store_true',default=False,
                        help='whether only run cellranger analysis')
    parser.add_argument('--nointron',action='store_true',default=False,
                        help='whether only run cellranger analysis')
    parser.add_argument('--double',action='store_true',default=False,
                        help='whether only run cellranger analysis')
    parser.add_argument('--batch',type=str,
                       default='Batch3',
                       help='batch node')
    parser.add_argument('--mt',type=str,
                        default='^MT',
                        help='Single cell mt gene pattern')
    parser.add_argument('--mt_cut',type=str,default='20',
                        help='Single cell mt gene cut off value')
    parser.add_argument('--gather',type=str,
                        default='harmony',
                        help='remove batch method')
    parser.add_argument('--contract',required=True,type=str,
                       help='batch node')
    parser.add_argument('--workdir',required=True,type=str,
                       help='work directory') 
    parser.add_argument('--partner',type=str,
                       default='xxxxxx',
                       help='委托单位')
    parser.add_argument('--immune',type=str,
                        default='ALL',
                        help='immune library type ALL or BCR or TCR')
    parser.add_argument('--step', type=str,
                        help = '1:catfastq,2:cellranger,3:seurat,4:result/report',default="1,2,3,4")
    
    args = parser.parse_args()
    global batch
    batch = args.batch
    ncore = 12

    fpid = 1
    cpid = [2]
    ppid = 3
    vpid = 4
 
    sample_info_dic={}
    for line in open(args.sample_info):
        if not line.startswith("sample"):
            line=line.strip().split()
            sample_info_dic[line[0]]=line[1]

    if '1' in args.step:
        fpid = CatFastqPython(args.datamanage,args.contract,os.path.abspath(args.workdir),args.sample,batch)
        runQC(os.path.abspath(args.workdir),batch,fpid)
    if '2' in args.step:
        step1(args.species)
        pid2=PrepareCsv(os.path.abspath(args.workdir),args.species,args.sample_info,args.immune,fpid)
        cpid = RunMulti(os.path.abspath(args.workdir),pid2,sample_info_dic,ncore)
        ppid = PrePareCellranger(cpid,os.path.abspath(args.workdir),sample_info_dic)
    if '3' in args.step: 
        spid = RunSeurat(args.species,args.mt,args.mt_cut,ppid,args.cellranger,args.gather,os.path.abspath(args.workdir),args.double) 
        vpid = RunVDJ(os.path.abspath(args.workdir),spid,sample_info_dic)
    if '4' in args.step:
        Format(":".join(list(map(str,[vpid,ppid,fpid]))),args.immune,args.species,len(sample_info_dic.keys()),args.partner)

if __name__ == '__main__':
    main() 
