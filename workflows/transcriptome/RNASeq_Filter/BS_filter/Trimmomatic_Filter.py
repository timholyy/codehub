import optparse
import json
import os,sys
from collections import defaultdict

sample_info=defaultdict(lambda : defaultdict(list))
scriptDir=os.path.dirname(os.path.realpath(__file__))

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

def Trimmomatic_Filter(sample,output_dir):
    ##合并数据
    R1_cat_cmd = "cat {}  > {}/Raw_Data/{}_R1.fastq.gz".format("   ".join(sample_info[sample]["R1"]),output_dir,sample)
    R2_cat_cmd = "cat {}  > {}/Raw_Data/{}_R2.fastq.gz".format("   ".join(sample_info[sample]["R2"]),output_dir,sample)
    os.system(R1_cat_cmd)
    os.system(R2_cat_cmd)
    filter_cmd=f"java -jar /PERSONALBIO/work/transcriptome/t00/software/biosoftware/Trinity/trinityrnaseq-v2.15.1/trinity-plugins/Trimmomatic-0.36/\
trimmomatic-0.36.jar PE -threads 10 -phred33 {output_dir}/Raw_Data/{sample}_R1.fastq.gz {output_dir}/Raw_Data/{sample}_R2.fastq.gz\
 {output_dir}/Clean_cutData/{sample}_clean_R1.fq.gz {output_dir}/Clean_cutData/{sample}.unpaired_r1.fq.gz {output_dir}/Clean_cutData/{sample}_clean_R2.fq.gz\
 {output_dir}/Clean_cutData/{sample}.unpaired_r2.fq.gz ILLUMINACLIP:primer.fa:2:30:10:3:True LEADING:3 TRAILING:3 MINLEN:100 HEADCROP:10 SLIDINGWINDOW:5:20"
    print(filter_cmd)
    return filter_cmd

def main(raw_fatq_file,output_dir):
    sample_info=raw_info(raw_fatq_file)
    make_dir(output_dir+"/SH")
    make_dir(output_dir+"/Raw_Data")
    make_dir(output_dir+"/Clean_cutData")
    filter_script=output_dir+"/SH/Trimmomatic_Filter.sh"
    with open (filter_script,"w") as f:
        for sample in sample_info.keys():
            script=Trimmomatic_Filter(sample,output_dir)
            f.write(script+"\n")
    #cmd=f"Quick_Bsub.pl  -i  {filter_script} -q psnpublic -p 2 -name Trimmomatic_Filter -o {output_dir}/LOG"
    cmd=f"Quick_Sbatch.pl  -i  {filter_script} -n 4 -m 10G -J Trimmomatic_Filter -o {output_dir}/LOG"
    print(cmd)
    os.system(cmd)


if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")     
    parser.add_option('-r','--raw_fastq',  
                    action='store',dest='raw_fastq',  
                    help='raw_fastq.txt [default:%default]')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='outdir  [default:%default]')
 
    options,args=parser.parse_args()  
    if not options.raw_fastq:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    main(options.raw_fastq,options.output)
