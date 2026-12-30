# coding:utf-8
# A scripts to run ATAC
import sys
import argparse
import os
from pickle import FALSE
import threading
import shutil
import datetime
import json
import time
import subprocess
from pathlib import Path

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.append(SCRIPT_DIR)
from utils import *

# Constant
GENOME_CONFIG = "/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_ATAC/stdpipe_ATAC.v1/atac.ref.json"
CELLRANGER_ATAC = "/PERSONALBIO/work/singlecell/s00/software/cellranger-atac-2.1.0/bin/cellranger-atac"
AGG_SLURM = "Agg.slurm"
ANALYSIS_SLURM = "Analysis.slurm"
FORMAT_SLURM = "Format.slurm"

def run_cellranger(sample_info, data_dir, species, pid, batch):
    genome_dic = json.load(open(GENOME_CONFIG))
    db_choose = genome_dic[species]['dir']
    # parse sample info
    sample_file = os.path.abspath(sample_info)
    data_dir = os.path.abspath(data_dir)
    sample_info_dic = {}
    cmds,pids = [],[]
    for line in open(sample_file):
        if not line.startswith("sample"):
            line = line.strip().split()
            sample_info_dic[line[0]] = line[1]
            cmdrun = f"{CELLRANGER_ATAC} count --localcores 12 --id={line[0]} --fastqs={data_dir} --sample={line[0]} --reference={db_choose}"
            crslurm = "cr."+line[0]+".slurm"
            slurmdep(ffile=crslurm, jobname="Count", pid=pid, cmd=cmdrun,coren=12, mem=f"{len(sample_info_dic)*20}G", batch=batch)
            cmd = "sbatch {}".format(crslurm)
            pids.append(execCmd(cmd))
            cmds.append(cmd)
    return (pids, sample_info_dic)


def check_dir(sample_info_dic):
    check_flag = True
    for sample in sample_info_dic.keys():
        if os.path.exists("{}/outs".format(sample)):  # check cellranger outs results
            pass
        else:
            check_flag = False
    return (check_flag)

def run_cellranger_aggr(sample_info_dic, species, pid, batch):
    # generate aggr csv
    genome_dic = json.load(open(GENOME_CONFIG))
    db_choose = genome_dic[species]['dir']
    aggr_out = open("Aggr.csv", 'w')
    aggr_out.write("library_id,fragments,cells\n")
    for sample in sample_info_dic.keys():
        frag_dir = os.path.abspath(
            "{}/outs/fragments.tsv.gz".format(sample))
        cell_dir = os.path.abspath(
            "{}/outs/singlecell.csv".format(sample))
        aggr_out.write("{},{},{}\n".format(sample, frag_dir, cell_dir))
    aggr_out.close()
    cmdrun = "{} \
            aggr --id=Aggr --csv=Aggr.csv --reference={}".format(CELLRANGER_ATAC, db_choose)
    slurmdep(ffile=AGG_SLURM, jobname="Aggr", cmd=cmdrun, coren=6,
             mem=f"{len(sample_info_dic)*20}G", pid=pid, batch=batch)
    cmd = "sbatch {}".format(AGG_SLURM)
    outid = execCmd(cmd)
    return outid

# def format_file(pid, species, nsample, partner, batch):
#     cmdrun = "cp /PERSONALBIO/work/singlecell/s00/software/script/1.source/format.sh . && bash format.sh " + \
#         species+" "+str(nsample)+" "+partner
#     slurmdep(FORMAT_SLURM, "format", cmdrun, pid, 1, "300M", batch)
#     cmd = "sbatch {}".format(FORMAT_SLURM)
#     outid = execCmd(cmd)
#     return outid

# 将需要反馈的cellranger结果拷贝到summary文件夹
def run_format_file(workdir,pid, species, nsample, partner, batch):
    cmdrun=""
    dir_parts = workdir.parts
    dir_to = workdir.joinpath(dir_parts[-2],dir_parts[-1])
    dir_to.mkdir(parents=True, exist_ok=True)
    if workdir.joinpath("summary").joinpath("QC").exists():
        cmdrun += f"ln -s {workdir}/QC {dir_to}/summary ; "
    if workdir.joinpath("raw_data").exists():
        cmdrun += f"md5sum 1.raw_data/*/* > 1.raw_data/md5.txt && ln -s {workdir}/1.raw_data {dir_to};"
    cmdrun += f"ln -s {workdir}/summary {dir_to};"
    slurmdep(FORMAT_SLURM, "Format", cmdrun, pid, 1, "100M", batch)
    outid = execCmd(f"sbatch {FORMAT_SLURM}")
    return outid

def PrePareCellranger(pid, sample_info_dic, batch, workdir):
    cmdrun = ""
    workdir.joinpath("CellrangerOut").mkdir(parents=True, exist_ok=True)
    if workdir.joinpath("Aggr").exists():
        workdir.joinpath("summary/02_cellranger/Aggr").mkdir(parents=True, exist_ok=True)
        cmdrun += f"mv {workdir}/Aggr {workdir}/CellrangerOut ; "
        cmdrun += f"mv {workdir}/CellrangerOut/Aggr/outs/* {workdir}/summary/02_cellranger/Aggr && rm -rf {workdir}/summary/02_cellranger/Aggr/analysis ; "
    for sample in sample_info_dic.keys():
        workdir.joinpath("summary",'02_cellranger',sample).mkdir(parents=True, exist_ok=True)
        # shutil.move(sample,'CellrangerOut')
        cmdrun += f"mv {sample} CellrangerOut && "
        cmdrun += "mv {0}/cloupe.cloupe \
            {0}/web_summary.html \
            {0}/*.h5 {0}/*bc_matrix  \
            {0}/fragments.tsv.gz* \
            {0}/peak_annotation.tsv \
            {0}/*bam.bam* {0}/singlecell.csv {1} ; ".format(f"{workdir}/CellrangerOut/{sample}/outs", f"{workdir}/summary/02_cellranger/{sample}")

    cmdrun += "cp sample_info.txt summary/sample_info.txt;"
    cmdrun += "cp sample.txt summary/sample.txt"

    slurmdep(FORMAT_SLURM, "Copy", cmdrun, pid, 1, "100M", batch)
    outid = execCmd(f"sbatch {FORMAT_SLURM}")
    return outid

def run_step_analysis(workdir, sample_info_dic, groupcompare, pid, sample_info, species, batch):
    cmdrun=f"Rscript \
            {SCRIPT_DIR}/signac.R \
            --input_path summary --sample_info {sample_info} \
            --species {species} --output_path summary --groupcompare {groupcompare}"
    slurmdep(ANALYSIS_SLURM, "Signac", cmdrun, pid, 1,
             f"{(len(sample_info_dic)*40)}G", batch)
    outid = execCmd(f"sbatch {ANALYSIS_SLURM}")

    return outid


def main():
    parser = argparse.ArgumentParser(description='Process some integers.')

    parser.add_argument('--sample_info', type=str, default="sample_info.txt", required=True,
                        help='sample info')
    parser.add_argument('--sample', type=str,
                        default="sample.txt", help='sample txt')
    parser.add_argument('--datamanage', required=True, default='/PERSONALBIO/work/datamanage/Datum/singlecell', type=str,
                        help='library data path')
    parser.add_argument('--species', required=True, type=str,
                        default='hsa',
                        help='choose species,related to genome and database to use ')
    parser.add_argument('--batch', required=True, type=str,
                        default='Batch3',
                        help='batch node')
    parser.add_argument('--partner', required=True, type=str,
                        default='xxxxxx',
                        help='委托单位')
    parser.add_argument('--contract', required=True, type=str,
                        help='合同号')
    parser.add_argument('--workdir', required=True, type=str,
                        help='work directory')
    parser.add_argument('--groupcompare', default="F", required=False, type=str,
                        help='groupcompare')
    parser.add_argument(
        '--step', type=str, help='1:catfastq,2:cellranger,3:seurat,4:result/report', default="1,2,3,4")
    args = parser.parse_args()
    # 解析参数
    WORK_DIR = Path(args.workdir).absolute()
    nsample = len(open(args.sample, 'r').readlines())
    pid1, pid2, pid3, pid4, pid5 = 1, 2, [3], 4, 5
    sample_info_dic = {}
    for line in open(args.sample_info):
        if not line.startswith("sample"):
            line = line.strip().split()
            sample_info_dic[line[0]] = line[1]
    # time.sleep(10)
    # check_flag=check_dir(sample_info_dic)
    # while check_flag == False:
    #     print("Cellranger results have not been parpred...")
    #     time.sleep(50*60)
    #     check_flag=check_dir(sample_info_dic)

    if '1' in args.step:
        # cat library fastq data
        pid1 = CatFastqPython(datamanage=args.datamanage, contract=args.contract,
                              workdir=WORK_DIR, sample=args.sample, batch=args.batch)
        print(f"PID1:{pid1}")
        # run QC
        pid2 = RunQC(WORK_DIR, args.batch, pid1)
        print(f"PID2:{pid2}")
    if '2' in args.step:
        pid3, sample_info_dic = run_cellranger(args.sample_info, Path(
            WORK_DIR).joinpath("1.raw_data"), args.species, pid=pid1, batch=args.batch)
        print(f"PID3:{pid3}")
        # if nsample > 1:
        #     pid4 = run_cellranger_aggr(
        #         sample_info_dic, args.species, pid=":".join(list(map(str, list(pid3)))), batch=args.batch)
        #     print(f"PID4:{pid4}")
        pid4 = PrePareCellranger(":".join(list(map(str, list(pid3)))), sample_info_dic, args.batch, WORK_DIR)
        print(f"PID4:{pid4}")
    if '3' in args.step:
        pid5 = run_step_analysis(sample_info_dic, species=args.species,
                                 sample_info_dic=sample_info_dic,
                                 groupcompare=args.groupcompare, sample_info=args.sample_info, 
                                 pid=pid4, batch=args.batch)
    print(f"PID5:{pid5}")
    if '4' in args.step:
        pids = [pid1, pid2]
        pids.extend(pid3)
        pids.extend([pid4, pid5])
        run_format_file(workdir=WORK_DIR,pid=":".join(list(map(str, pids))),
                    species=args.species, nsample=nsample, partner=args.partner, batch=args.batch)
    print(f"PIDS:{pids}")
if __name__ == '__main__':
    main()

# sample_info='sample_info.txt'
# sample='sample.txt'
# datamanage='01_Rawdata'
# species='hsa'
# contract='PN20230703026'
# partner='XXX'
# workdir='./'
# groupcompare='compare_group.tsv'
# pid1 = CatFastqPython(datamanage, contract,workdir, sample, "Batch3")