import os
import subprocess
import datetime
from pathlib import Path

def slurm(ffile,jobname,cmd,coren,mem,batch):
    fp = open(ffile,"w")
    fp.writelines("#!/bin/bash\n")
    fp.writelines("#SBATCH   -p {}\n".format(batch))
    fp.writelines("#SBATCH -N 1\n")
    fp.writelines("#SBATCH -n 1\n")
    fp.writelines("#SBATCH -c {}\n".format(coren))
    fp.writelines("#SBATCH --mem={}\n".format(mem))
    fp.writelines("#SBATCH   --job-name={}\n".format(jobname))
    fp.writelines("#SBATCH   --output={}.%j.out\n".format(jobname))
    fp.writelines("#SBATCH   --error={}.%j.err\n".format(jobname))
    fp.writelines("#SBATCH   --parsable\n")
    fp.writelines(cmd)
    fp.close()

def slurmdep(ffile,jobname,cmd,pid,coren,mem,batch):
    fp = open(ffile,"w")
    fp.writelines("#!/bin/bash\n")
    fp.writelines("#SBATCH   -p {}\n".format(batch))
    fp.writelines("#SBATCH -N 1\n")
    fp.writelines("#SBATCH -n 1\n")
    fp.writelines("#SBATCH -c {}\n".format(coren))
    fp.writelines("#SBATCH --mem={}\n".format(mem))
    fp.writelines("#SBATCH   --job-name={}\n".format(jobname))
    fp.writelines("#SBATCH   --output={}.%j.out\n".format(jobname))
    fp.writelines("#SBATCH   --error={}.%j.err\n".format(jobname))
    fp.writelines("#SBATCH   --parsable\n")
    fp.writelines("#SBATCH   --dependency=afterok:{}:+5\n".format(pid))
    fp.writelines(cmd)
    fp.close()


def execCmd(cmd):
    try:
        print("命令{}开始运行{}".format(cmd, datetime.datetime.now()))
        pid=int(str(subprocess.check_output(cmd, shell=True),'utf-8').replace("\n",""))
        print(f"pid is {pid}")
        print("命令{}结束运行{}".format(cmd, datetime.datetime.now()))
        return pid
    except:
        print("{}\t运行失败".format(cmd))

def RunQC(workdir,batch,pid):
    workdir.joinpath("QC").mkdir(parents=True, exist_ok=True)
    cmdrun=f"/PERSONALBIO/work/singlecell/s00/software/FastQC/fastqc -t 6 -o {workdir}/QC {workdir}/1.raw_data/*/*gz"
    slurmdep(f"{workdir}/RunQC.slurm","RunQC",cmdrun,pid,6,"6G",batch)
    outid = execCmd(f"sbatch {workdir}/RunQC.slurm")
    return outid

def CatFastqPython(datamanage,contract,workdir,sample,batch):
    import numpy as np
    import pandas as pd
    import re
    import os
    def get_fastqs(path, contract, library):
        res = list()
        for root, dirs, files in os.walk(path):
            if re.match(re.compile(f".*{contract}.*"),root):
                for f in files:
                    for i in library:
                        if re.match(re.compile(f".*{i}.*"),f):
                            res.append(os.path.join(root, f))
        return res

    def get_library(path,librarys):
        for i in librarys:
            r = re.search(pattern=f"{i}",string=path)
            if r:
                return i
    # 分为R1、R2、R3、I1、I2
    def get_read(paths,r=None,i=None):
        lgl = list()
        for path in paths:
            if r:
                if re.search(pattern=r"_R{0}.*f.*q(\.gz)?$".format(r), string = path):
                    lgl.append(True) # 匹配10X LRX01383-1_S0_L003_I1_001.fastq.gz
                elif re.search(pattern=r"_{0}\.f.*q(\.gz)?$".format(r), string = path):
                    lgl.append(True) # 匹配华大 E200011496_L01_LRX01299_1.fq.gz
                else:
                    lgl.append(False)
            if i:
                if re.search(pattern=r"_{0}_\d+.f.*q(\.gz)?$".format(i), string = path):
                    lgl.append(True)
                else:
                    lgl.append(False)
        p = np.array(paths)[lgl]
        order = np.array([get_library(x,info.Library.to_list()) for x in p]).argsort()
        return p[order]

    def get_cat(frame,read):
        cat = list()
        for i in np.unique(frame.index):
            if isinstance(frame.loc[i,read], str):
                cat1 = frame.loc[i,read]
            else:
                cat1 = " ".join(frame.loc[i,read])
            cat.append(f"cat {cat1} > 1.raw_data/{i}/{i}_S1_L001_{read}_001.fastq.gz")
        return cat

    info = pd.read_csv(Path(workdir).joinpath(sample),names=["Sample","Library"],sep='\t')
    info.sort_values('Library',inplace=True)
    p = get_fastqs(path=datamanage, contract=contract, library=info.Library.to_list())

    r1,r2,r3,i1,i2 = get_read(p,r="1"),get_read(p,r="2"),get_read(p,r="3"),get_read(p,i="I1"),get_read(p,i="I2")
    df = pd.DataFrame(dict(Library=[get_library(x,info.Library.to_list()) for x in r1],R1=r1,R2=r2))
    df2 = pd.merge(info,df,on="Library")
    df2.index=df2.Sample

    def cat_cmd(frame, seq, read):
        if seq.size > 0:
            frame.loc[:,read] = seq
            return get_cat(frame,read)
        else:
            return list()

    cat_cmds = list()
    cat_cmds += cat_cmd(df2, i1, "I1")
    cat_cmds += cat_cmd(df2, i2, "I2")
    cat_cmds += cat_cmd(df2, r1, "R1")
    cat_cmds += cat_cmd(df2, r2, "R2")
    cat_cmds += cat_cmd(df2, r3, "R3")

    df2.to_csv(Path(workdir).joinpath("raw_fastq.txt"),index=False,header=False,sep='\t')
    pd.DataFrame(dict(Cat=cat_cmds)).to_csv(Path(workdir).joinpath("merge.sh"),index=False,header=False,sep='\t')

    for sample in info.Sample.to_list():
        os.system('mkdir -p {}/1.raw_data/{}'.format(workdir,sample))

    slurm(f'{workdir}/PrepareFastq.slurm','PrepareFastq','sh merge.sh',2,"100M",batch)
    outpid = execCmd(f'sbatch {workdir}/PrepareFastq.slurm')
    return outpid
