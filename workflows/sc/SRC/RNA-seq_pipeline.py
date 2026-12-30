#coding:utf-8
import argparse
import os
import subprocess
import datetime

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
        print(pid)
        print("命令{}结束运行{}" .format(cmd, datetime.datetime.now()))
        return pid
    except:
        print("{}\t运行失败".format(cmd))

def CatFastqPerl(datamanage,contract,workdir,sampleinfo,batch):
    sample_type={}
    downdir=datamanage + '*/' + contract+ '/'+'*'
    cmd = ''
    scmd1 = '/PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/perl \
           /PERSONALBIO/work/singlecell/s00/software/script/1.source/stdpipe/stdpipeV3/ClassifyRawdataToSampleID.pl \
           -m {} -r "{}" -o {} >rawfastq.sh;'.format(sampleinfo,str(downdir),workdir)
    cmd = cmd + scmd1
    for line in open(sampleinfo):
        if not line.startswith("sample"):
            line=line.strip().split()
            sample_type[line[0]]=line[1]
    os.system('mkdir -p {}/1.raw_data'.format(workdir))

    nn = r''' awk -F "\t" '{print "cat " $3 ">>1.raw_data/"$1"_S1_L001_R1_001.fastq.gz";print "cat " $4 ">>1.raw_data/"$1"_S1_L001_R2_001.fastq.gz" }' '''
    scmd2 = '{}  raw_fastq.txt > merge.sh && sh merge.sh'.format(nn)
    cmd = cmd + scmd2

    fqslurm = '{}/PrepareFastq.slurm'.format(workdir)
    slurm(fqslurm,'PrepareFastq',cmd,2,"100M",batch)
    sbatch ='sbatch {}'.format(fqslurm)
    pid = execCmd(sbatch)
    return pid

def runQC(workdir,batch,pid):
    data_dir=os.path.abspath(workdir)
    cmdrun="/PERSONALBIO/work/singlecell/s00/software/FastQC/fastqc -j /PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/java -t 6 -o QC {}/1.raw_data/*gz".format(data_dir)
    qcslurm = "{}/qc.slurm".format(workdir)
    slurmdep(qcslurm,"runQC",cmdrun,pid,6,"6G",batch)
    cmd="mkdir QC && sbatch {}".format(qcslurm)
    execCmd(cmd)

def runRNAseqCount(workdir,batch,pid,genomerefpath,gtfpath,symbolname):
    cmd1="mkdir Fastp_report\n \
          mkdir -p summary/Log_final_out\n \
          cd 1.raw_data\n \
          ls *_R1_001.fastq.gz|while read id;\n \
          do\n \
          /PERSONALBIO/work/singlecell/s04/software/fastp/fastp -w 30 -i ${id%%_R1*}_R1_001.fastq.gz -I ${id%%_R1*}_R2_001.fastq.gz -o ${id%%_R1*}_R1.clean.fastq -O ${id%%_R1*}_R2.clean.fastq -j "
    cmd2="{}".format(workdir)
    cmd3="/Fastp_report/${id%%_R1*}_fastp_report.json -h "
    cmd4="{}".format(workdir)
    cmd5="/Fastp_report/${id%%_R1*}_fastp_report.html -R ${id%%_R1*}\n \
         /PERSONALBIO/work/singlecell/s00/software/script/1.source/cellranger-7.1.0/lib/bin/STAR --runThreadN 10 --quantMode TranscriptomeSAM GeneCounts --genomeDir "
    cmd6="{}".format(genomerefpath)
    cmd7=" --readFilesIn ${id%%_R1*}_R1.clean.fastq ${id%%_R1*}_R2.clean.fastq --outFileNamePrefix ${id%%_R1*}\n \
          /PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/samtools view -b -S ${id%%_R1*}Aligned.out.sam -o ${id%%_R1*}.bam\n \
          /PERSONALBIO/work/singlecell/s00/software/miniconda3/envs/stdpipe/bin/samtools sort ${id%%_R1*}.bam > ${id%%_R1*}_sort.bam\n \
          rm -rf ${id%%_R1*}_R1.clean.fastq\n \
          rm -rf ${id%%_R1*}_R2.clean.fastq\n \
          rm -rf ${id%%_R1*}Aligned.out.sam\n \
          rm -rf ${id%%_R1*}Aligned.toTranscriptome.out.bam\n \
          rm -rf ${id%%_R1*}Log.out\n \
          rm -rf ${id%%_R1*}Log.progress.out\n \
          rm -rf ${id%%_R1*}ReadsPerGene.out.tab\n \
          rm -rf ${id%%_R1*}SJ.out.tab\n \
          done\n"
    cmd8="/PERSONALBIO/work/singlecell/s04/software/subread-2.0.6-Linux-x86_64/bin/featureCounts -T 10 -p -g {} -C -a {} -o {}/counts.txt *_sort.bam\n".format(symbolname,gtfpath,workdir)
    cmd9="mv *Log.final.out {}/summary/Log_final_out/".format(workdir)
    cmd=cmd1+cmd2+cmd3+cmd4+cmd5+cmd6+cmd7+cmd8+cmd9
    RNAseqCountslurm="{}/RNAseqCount.slurm".format(workdir)
    slurmdep(RNAseqCountslurm,"RNAseqCount",cmd,pid,6,"35G",batch)
    sbatch="sbatch {}".format(RNAseqCountslurm)
    execCmd(sbatch)

def main():
    parser = argparse.ArgumentParser(description='Process some integers.')

    parser.add_argument('--sample', type=str,
                        default="sample.txt",help='sample txt')
    parser.add_argument('--datamanage', required=True,
                        default='/PERSONALBIO/work/datamanage/Datum/singlecell/2023/',type=str,
                        help='fastq data path')
    parser.add_argument('--contract',required=True,type=str,
                       help='contract')
    parser.add_argument('--batch',required=True,type=str,
                        default='Batch3',
                        help='batch node')
    parser.add_argument('--workdir',required=True,type=str,
                        default='./',
                        help='work directory')
    parser.add_argument('--genomerefpath',required=True,type=str,
                        help='STAR genome reference index path')
    parser.add_argument('--gtfpath',required=True,type=str,
                        help='GTF file path')
    parser.add_argument('--symbolname',required=True,type=str,
                        default='gene_id',
                        help='ID identifier in GTF')

    args = parser.parse_args()
    global batch
    batch = args.batch
    
    cpid = CatFastqPerl(args.datamanage,args.contract,args.workdir,args.sample,batch)
    runQC(args.workdir,batch,cpid)
    runRNAseqCount(args.workdir,batch,cpid,args.genomerefpath,args.gtfpath,args.symbolname)

if __name__ == '__main__':
    main()