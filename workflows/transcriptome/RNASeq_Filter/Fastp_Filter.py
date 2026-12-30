import optparse
import json
import os,sys
from collections import defaultdict
import glob
import multiprocessing as mp 

sample_info=defaultdict(lambda : defaultdict(list))
scriptDir=os.path.dirname(os.path.realpath(__file__))

FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/RawdataQC/RNASeq_Filter/"

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)

def raw_info(raw_fatq_file):
    with open(raw_fatq_file,'r') as raw:
        for line in raw.readlines():
            lines = line.strip().split("\t")
            sample= lines[0]
            lib = lines[1]
            R1 = lines[2]
            R2 = lines[3]
            sample_info[sample]["lib"]=lib
            sample_info[sample]["R1"].append(R1)
            sample_info[sample]["R2"].append(R2)
        return sample_info

def fastp_Filter(sample,output_dir):
    ##合并数据
    R1_cat_cmd = "cat {}  > {}/Raw_Data/{}_R1.fastq.gz".format("   ".join(sample_info[sample]["R1"]),output_dir,sample)
    R2_cat_cmd = "cat {}  > {}/Raw_Data/{}_R2.fastq.gz".format("   ".join(sample_info[sample]["R2"]),output_dir,sample)
    os.system(R1_cat_cmd)
    os.system(R2_cat_cmd)
    filter_cmd=f'fastp -i {output_dir}/Raw_Data/{sample}_R1.fastq.gz -I {output_dir}/Raw_Data/{sample}_R2.fastq.gz -o  {output_dir}/Clean_cutData/{sample}_clean_R1.fq.gz -O {output_dir}/Clean_cutData/{sample}_clean_R2.fq.gz -3 -W 5  -q 20 -u 30 -l 50 -g --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -e 20  -j {output_dir}/Clean_cutData/{sample}.json -h {output_dir}/Clean_cutData/{sample}.html && cd {output_dir}/Raw_Data/  && fastq_stat {sample}_R1.fastq.gz {sample}_R2.fastq.gz  {sample}.fastq_stat &&  md5sum {sample}_R1.fastq.gz > {sample}_R1.fastq.gz.md5  && md5sum {sample}_R2.fastq.gz > {sample}_R2.fastq.gz.md5  && cd {output_dir}/Clean_cutData/  && fastq_stat {sample}_clean_R1.fq.gz {sample}_clean_R2.fq.gz  {sample}.fastq_stat &&  md5sum {sample}_clean_R1.fq.gz > {sample}_clean_R1.fq.gz.md5  && md5sum {sample}_clean_R2.fq.gz  > {sample}_clean_R2.fq.gz.md5 '
    print(filter_cmd)
    os.system(filter_cmd)
    
    #return filter_cmd

def main(raw_fatq_file,output_dir,project_name):
    sample_info=raw_info(raw_fatq_file)
    make_dir(output_dir+"/SH")
    make_dir(output_dir+"/Raw_Data")
    make_dir(output_dir+"/Clean_cutData")
    # v1
    # filter_script=output_dir+"/SH/fastp_Filter.sh"
    # with open (filter_script,"w") as f:
    #     for sample in sample_info.keys():
    #         script=fastp_Filter(sample,output_dir)
    #         f.write(script+"\n")
    # #cmd=f"Quick_Bsub.pl  -i  {filter_script} -q psnpublic -p 2 -name fastp_Filter -o {output_dir}/LOG"
    # cmd=f"Quick_Sbatch.pl  -i  {filter_script} -n 2 -m 6G -J {project_name}.fastp_Filter.sh -o {output_dir}/LOG"
    # print(cmd)
    # os.system(cmd)
    #v2 
    pool_size=4
    pool = mp.Pool(pool_size)
    samples=sample_info.keys()
    # 使用进程池并行处理样本
    for sample in samples:
        pool.apply_async(fastp_Filter, args=(sample,output_dir))
    # 关闭进程池
    pool.close()
    # 等待所有进程完成
    pool.join()
    #gz_md5_raw(f"{output_dir}/Raw_Data",project_name,sample_info)
    #gz_md5_clean(f"{output_dir}/Clean_cutData",project_name,sample_info)
    os.system(f'perl {scriptDir}/merge_summary.pl -clean {output_dir}/Clean_cutData -raw {output_dir}/Raw_Data -o  {output_dir}/Clean_cutData')
    os.system(f'rm -f {output_dir}/Clean_cutData/*fastq_stat.summary')
    

def gz_md5_raw(dir_path,project_name,sample_info):
    dir=os.path.expanduser(dir_path) #将home 等路径转为绝对路径
    dir=os.path.abspath(dir) #将相对路径转为绝对路径，保证路径为绝对路径
    #files = glob.glob(os.path.join(dir, '*.gz'))
    md5_fastq_stat=open(f'{dir}/md5_fastq_stat.sh','w')
    for sample in sample_info.keys():
        R1_file=f'{sample}_R1.fastq.gz'
        R2_file=f'{sample}_R2.fastq.gz'
        md5_fastq_stat.write(f'cd {dir} && fastq_stat {R1_file} {R2_file}  {sample}.fastq_stat && md5sum {R1_file} > {R1_file}.md5  &&  md5sum {R2_file} > {R2_file}.md5 \n')
    md5_fastq_stat.close()
    cmd=f"Quick_Sbatch.pl  -i {dir}/md5_fastq_stat.sh -n 3 -m 1G -J {project_name}.fastq_stat.sh -o {dir}/LOG"
    print(cmd)
    os.system(cmd)
        
def gz_md5_clean(dir_path,project_name,sample_info):
    dir=os.path.expanduser(dir_path) #将home 等路径转为绝对路径
    dir=os.path.abspath(dir) #将相对路径转为绝对路径，保证路径为绝对路径
    #files = glob.glob(os.path.join(dir, '*.gz'))
    md5_fastq_stat=open(f'{dir}/md5_fastq_stat.sh','w')
    for sample in sample_info.keys():
        R1_file=f'{sample}_clean_R1.fq.gz'
        R2_file=f'{sample}_clean_R2.fq.gz'
        md5_fastq_stat.write(f'cd {dir} && fastq_stat {R1_file} {R2_file}  {sample}.fastq_stat &&  md5sum {R1_file} > {R1_file}.md5  && md5sum {R2_file} > {R2_file}.md5\n')
    md5_fastq_stat.close()
    cmd=f"Quick_Sbatch.pl  -i {dir}/md5_fastq_stat.sh -n 3 -m 1G -J {project_name}.fastq_stat.sh -o {dir}/LOG"
    print(cmd)
    os.system(cmd)

        # sample_R1_file=glob.glob(os.path.join(dir, '_R1.fastq.gz'))
        # sample_R2_file=glob.glob(os.path.join(dir, '_R1.fastq.gz'))
        # if len(sample_R1_file)>1 or len(sample_R2_file) >1 :
        #     print("文件名称有问题")
    # for file in files:
    #     file_name=os.path.basename(file)
    #     md5_fastq_stat.write(f'cd {dir} && md5sum {file_name} > {file_name}.md5 ')
        
        #os.system(f"cd {dir} && md5sum {file_name} > {file_name}.md5")
    

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")  
    parser.add_option('-n','--project_name',  
                    action='store',dest='project_name',  
                    help='project_name')
    parser.add_option('-r','--raw_fastq',  
                    action='store',dest='raw_fastq',  
                    help='raw_fastq.txt [default:%default]')
    parser.add_option('--only_rRNA',  
                    action='store_true',default=False,dest='only_rRNA',  
                    help='only rRNA')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='outdir  [default:%default]')
 
    options,args=parser.parse_args()  
    if not options.raw_fastq or not options.project_name:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    project_name = options.project_name
    output_dir=os.path.abspath(os.path.expanduser(options.output))
    make_dir(output_dir)
    
    #计算下机数据核糖体，用的老脚本
    rRNA_result_Command=f"perl {FilterscriptDir}/RNASeq_Filter.pl -raw {options.raw_fastq} -clean 100 -o {output_dir}/ -only_rRNA 1 \n"
    os.system(rRNA_result_Command)
    # with open(f'{output_dir}/only_rRNA.sh','w') as fw:
    #     fw.write(rRNA_result_Command)
    # sbatch_cmd=f"Quick_Sbatch.pl  -i {output_dir}/only_rRNA.sh -n 3 -m 20G -J {project_name}.onlyrRNA.sh -o {output_dir}/LOG"
    # print(sbatch_cmd)
    # os.system(sbatch_cmd)
    if (not options.only_rRNA):
        # output_dir=os.path.abspath(os.path.expanduser(options.output))
        main(options.raw_fastq,output_dir,project_name)
        #gz_md5(f"{output_dir}/Raw_Data")
        #gz_md5(f"{output_dir}/Clean_cutData")

