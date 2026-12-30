# coding:utf-8
# A scripts to run ATAC
from utils import *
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

sys.path.append('/PERSONALBIO/work/singlecell/s04/proj_doing/Test/Cat')

# Constant
GENOME_CONFIG = "/PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe_ATAC/stdpipe_ATAC.v1/atac.ref.json"
CELLRANGER_ATAC = "/PERSONALBIO/work/singlecell/s00/software/cellranger-atac-2.1.0/bin/cellranger-atac"
qcslurm = "qc.slurm"
agslurm = "ag.slurm"
stslurm = "st.slurm"
cpslurm = "cp.slurm"
formatslurm = "format.slurm"

run_cmds = open("all.commands", 'w')


def run_cellranger(sample_info, data_dir, species, pid, batch):
    genome_config = GENOME_CONFIG
    genome_dic = json.load(open(genome_config))
    db_choose = genome_dic[species]['dir']
    # parse sample info
    sample_file = os.path.abspath(sample_info)
    data_dir = os.path.abspath(data_dir)
    sample_info_dic = {}
    cmds = []
    for line in open(sample_file):
        if not line.startswith("sample"):
            line = line.strip().split()
            sample_info_dic[line[0]] = line[1]
            cmdrun = "{} count \
                --localcores 6 --id={} --fastqs={} --sample={} --reference={}"\
                .format(CELLRANGER_ATAC, line[0], data_dir, line[0], db_choose)
            crslurm = "cr."+line[0]+".slurm"
            slurmdep(ffile=crslurm, jobname="crcount", pid=pid, cmd=cmdrun,
                     coren=6, mem=f"{len(sample_info_dic)*20}G", batch=batch)

            cmd = "sbatch {}".format(crslurm)
            cmds.append(cmd)
            run_cmds.write("{}\n".format(cmd))
    threads = []
    for cmd in cmds:
        th = threading.Thread(target=execCmd, args=(cmd,))
        th.start()
        time.sleep(20)
        threads.append(th)

    # waiting threading down
    for th in threads:
        th.join()
    return (threads, sample_info_dic)


def run_format_file(sample_info_dic):
    if os.path.exists("CellrangerOut"):
        pass
    else:
        os.mkdir("CellrangerOut")
    for sample in sample_info_dic.keys():
        if os.path.exists("{}/{}".format("CellrangerOut", sample)):
            pass
        else:
            shutil.move(sample, "CellrangerOut")


def check_dir(sample_info_dic):
    check_flag = True
    for sample in sample_info_dic.keys():
        if os.path.exists("{}/outs".format(sample)):  # check cellranger outs results
            pass
        else:
            check_flag = False
    return (check_flag)

# library_id,molecule_h5,batch
# LV123,/opt/runs/LV123/outs/molecule_info.h5,v2_lib


def run_cellranger_aggr(sample_info_dic, species, pid, batch):
    # generate aggr csv
    genome_config = GENOME_CONFIG
    genome_dic = json.load(open(genome_config))
    db_choose = genome_dic[species]['dir']
    aggr_out = open("aggr.csv", 'w')
    aggr_out.write("library_id,fragments,cells\n")
    for sample in sample_info_dic.keys():
        frag_dir = os.path.abspath(
            "./CellrangerOut/{}/outs/fragments.tsv.gz".format(sample))
        cell_dir = os.path.abspath(
            "./CellrangerOut/{}/outs/singlecell.csv".format(sample))
        aggr_out.write("{},{},{}\n".format(sample, frag_dir, cell_dir))
    aggr_out.close()
    cmdrun = "{} \
            aggr --id=aggr --csv=aggr.csv --reference={}".format(CELLRANGER_ATAC, db_choose)
    slurmdep(ffile=agslurm, jobname="aggr", cmd=cmdrun, coren=6,
             mem=f"{len(sample_info_dic)*20}G", pid=pid, batch=batch)
    cmd = "sbatch {}".format(agslurm)
    run_cmds.write("{}\n".format(cmd))
    outid = execCmd(cmd)
    return outid


def run_step_analysis(sample_info_dic, pid, sample_info, species, batch):
    if os.path.exists("summary/02_cellranger"):
        pass
    else:
        os.makedirs("summary/02_cellranger")
    cmdrun = ""
    for sample in sample_info_dic.keys():
        if os.path.exists("summary/02_cellranger/{}".format(sample)):
            pass
        else:
            os.makedirs("summary/02_cellranger/{}".format(sample))
        srun = "cp -r  \
               CellrangerOut/{}/outs/cloupe.cloupe  CellrangerOut/{}/outs/web_summary.html  \
               CellrangerOut/{}/outs/filtered_feature_bc_matrix  \
               CellrangerOut/{}/outs/filtered_feature_bc_matrix.h5 summary/02_cellranger/{};".format(
               sample, sample, sample, sample, sample)
        cmdrun = cmdrun+srun
    slurmdep(cpslurm, "copy", cmdrun, pid, 1, str(
        len(sample_info_dic)*20)+"G", batch)
    cmd1 = "sbatch {}".format(cpslurm)
    outid = execCmd(cmd1)
    shutil.copyfile("sample_info.txt", "summary/sample_info.txt")
    # shutil.copyfile("/PERSONALBIO/work/singlecell/s00/software/script/1.source/seurat.R","summary/seurat.R")
    cmdrun = "Rscript /PERSONALBIO/work/singlecell/s05/czscript/scATAC/1.signac/SignacV1.R \
            --input_path {} --sample_info {} --species {}".format("./", sample_info, species)
    slurmdep(stslurm, "SignacV1", cmdrun, outid, 1,
             str(len(sample_info_dic)*20)+"G", batch)
    cmd2 = "sbatch {}".format(stslurm, stslurm)
    run_cmds.write("{}\n".format(cmd2))
    outid = execCmd(cmd2)

    return outid


def format_file(pid, species, nsample, partner, batch):
    cmdrun = "cp /PERSONALBIO/work/singlecell/s00/software/script/1.source/format.sh . && bash format.sh " + \
        species+" "+str(nsample)+" "+partner
    slurmdep(formatslurm, "format", cmdrun, pid, 1, "300M", batch)
    cmd = "sbatch {}".format(formatslurm)
    outid = execCmd(cmd)

# 将需要反馈的cellranger结果拷贝到summary文件夹


def PrePareCellranger(pid, sample_info_dic, batch):
    cmdrun = ""
    if os.path.exists("CellrangerOut"):
        pass
    else:
        srun = "mkdir -p CellrangerOut;"
        cmdrun = cmdrun+srun
        for sample in sample_info_dic.keys():
            srun = "mv {} CellrangerOut;".format(sample)
            cmdrun = cmdrun+srun

    if os.path.exists("summary/02_cellranger"):
        pass
    else:
        srun = "mkdir -p summary/02_cellranger;"
        cmdrun = cmdrun+srun

    for sample in sample_info_dic.keys():
        srun = "mkdir -p summary/02_cellranger/{};".format(sample)
        cmdrun = cmdrun+srun
        cmdrun = cmdrun+srun
        srun = "cp -r \
               CellrangerOut/{0}/outs/cloupe.cloupe  CellrangerOut/{0}/outs/web_summary.html  \
               CellrangerOut/{0}/outs/filtered_feature_bc_matrix  CellrangerOut/{0}/outs/molecule_info.h5 \
               CellrangerOut/{0}/outs/filtered_feature_bc_matrix.h5 CellrangerOut/{0}/outs/raw_feature_bc_matrix.h5 \
               summary/02_cellranger/{0};".format(sample)
        cmdrun = cmdrun+srun
    srun = "cp sample_info.txt summary/sample_info.txt;"
    cmdrun = cmdrun+srun
    slurmdep(cpslurm, "copy", cmdrun, ":".join(
        list(map(str, pid))), 1, "50M", batch)
    cmd1 = "sbatch {}".format(cpslurm)
    outid = execCmd(cmd1)
    return (outid)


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
    parser.add_argument(
        '--step', type=str, help='1:catfastq,2:cellranger,3:seurat,4:result/report', default="1,2,3,4")
    args = parser.parse_args()

    nsample = len(open(Path(args.workdir).joinpath(
        args.sample), 'r').readlines())
    pid1, pid2, pid3, pid4, pid5, pid6 = 1, 2, [3], 4, 5, 6
    sample_info_dic = {}
    for line in open(Path(args.workdir).joinpath(args.sample_info)):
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
        pid1 = CatFastqPython(args.datamanage, args.contract,
                              args.workdir, args.sample, args.batch)
        # run QC
        pid2 = runQC(args.workdir, args.batch, pid1)
    if '2' in args.step:
        pid3, sample_info_dic = run_cellranger(args.sample_info, Path(
            args.workdir).joinpath("1.raw_data"), args.species, pid=pid1, batch=args.batch)
        pid4 = PrePareCellranger(pid3, sample_info_dic, args.batch)
        if nsample > 1:
            pid5 = run_cellranger_aggr(
                sample_info_dic, args.species, pid=pid4, batch=args.batch)
    if '3' in args.step:
        pid6 = run_step_analysis(sample_info_dic, species=args.species,
                                 sample_info=args.sample_info, pid=pid5, batch=args.batch)
    if '4' in args.step:
        format_file(":".join(list(map(str, [pid1, pid2, pid3, pid4, pid5, pid6]))),
                    args.species, nsample, args.partner, batch=args.batch)


if __name__ == '__main__':
    main()
