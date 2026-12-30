import optparse
import json
import os,sys
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))
question_sample={}
sample_info=defaultdict(lambda : defaultdict(list))
remove_rRNA={}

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


def rRNA_info(rRNA_file):
    with open(rRNA_file,'r') as fi:
        for line in fi.readlines():
            #lines=line.strip().split("\t")
            if line.strip().startswith("sample"):
                head=line.strip().split("\t")
            else:
                lines = line.strip().split("\t")
                sample= lines[0]
                rRNA_proportion=lines[3]
                if float(rRNA_proportion) < 10:
                    pass
                else:
                    info_sample=sample_group_info[sample]
                    if float(data["sample"][info_sample]["sequencedData"]) *(100-float(rRNA_proportion))/100 > float(data["sample"][info_sample]["exceptData"]) *0.95:
                        remove_rRNA[sample]=1
                    else:
                        question_sample.update({sample:[data["sample"][info_sample]["sequencedData"],
                                                        data["sample"][info_sample]["exceptData"],
                                                        str(float(data["sample"][info_sample]["sequencedData"]) *(100-float(rRNA_proportion))/100)]})#下机数据，期望数据，去掉核糖体剩余大概数据
                        print("The proportion of ribosomes in this sample  " + sample + "   is too high, please feedback\n")
        return remove_rRNA,question_sample
def rRNA_remove(sample,output_dir):
    ##合并数据
    R1_cat_cmd = "cat {}  > {}/remove_rRNA/RawData/{}_R1.fastq.gz".format("   ".join(sample_info[sample]["R1"]),output_dir,sample_info[sample]["lib"])
    R2_cat_cmd = "cat {}  > {}/remove_rRNA/RawData/{}_R2.fastq.gz".format("   ".join(sample_info[sample]["R2"]),output_dir,sample_info[sample]["lib"])
    os.system(R1_cat_cmd)
    os.system(R2_cat_cmd)
    remove_rRNA_cmd= "bowtie2 -x /PERSONALBIO/work/transcriptome/Datum/Database/silva/silva.fa \
    -p 12 -1  {}/remove_rRNA/RawData/{}_R1.fastq.gz -2 {}/remove_rRNA/RawData/{}_R2.fastq.gz  \
    --un-conc-gz {}/remove_rRNA/remove_rRNA_RawData/{}.R%.fastq.gz -S  /dev/null".format(output_dir,sample_info[sample]["lib"],output_dir,sample_info[sample]["lib"],output_dir,sample_info[sample]["lib"])
    print(remove_rRNA_cmd)
    return remove_rRNA_cmd
    #os.system(remove_rRNA_cmd)


#创建新的raw_fastq.txt 文件
if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")  
    parser.add_option('-j','--json',  
                    action='store',dest='json',  
                    help='project info file, in json formate')    
    parser.add_option('--raw_fastq',  
                    action='store',dest='raw_fastq',  
                    help='raw_fastq_raw.txt [default:%default]')
    parser.add_option('--rRNA',  
                    action='store',dest='rRNA',  
                    help='Ribosome Mapping results file:rRNA_rate.xls [default:%default]')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='outout file  [default:%default]')
 
    options,args=parser.parse_args()  
    if not options.json or not options.raw_fastq or not options.rRNA :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    options.output=os.path.realpath(options.output)

    data_json=open(options.json,"r",encoding='utf-8')
    data=json.load(data_json)
    data_json.close()
    sample_group_info_json=open(f"{options.output}/../sample_group_info.json","r",encoding='utf-8')
    sample_group_info=json.load(sample_group_info_json)
    sample_group_info_json.close()

    if not os.path.exists(options.raw_fastq):
         sys.exit(1)
    else:
        sample_info=raw_info(options.raw_fastq)
    remove_rRNA,question_sample=rRNA_info(options.rRNA)



    if len(question_sample) > 0:
        with open(f'{options.output}/rRNA_Too_High.txt',"w") as fw:
            fw.write("样本\t下机数据\t期望数据\t去掉核糖体剩余大概数据\n")
            for sample in question_sample:
                fw.write(sample + "\t"+"\t".join(question_sample[sample]) +"\n")
        # os.system("touch {}/rRNA_Too_High.txt".format(options.output))
        #sys.exit(1)
    elif len(remove_rRNA) > 0:
        new_rawfastq_file=open(options.output+"/raw_fastq.txt",'w')
        os.makedirs(options.output+"/remove_rRNA/RawData")
        os.makedirs(options.output+"/remove_rRNA/remove_rRNA_RawData")
        remove_rRNA_script=options.output+"/remove_rRNA/rRNA.sh"
        with open (remove_rRNA_script,"w") as remove_rRNA_SH:
            for remove_rRNA_sample in remove_rRNA.keys():
                sample_rRNA_script=rRNA_remove(remove_rRNA_sample,options.output)
                remove_rRNA_SH.write(sample_rRNA_script+"\n\n")
        #remove_rRNA_script_cmd="Quick_Bsub.pl  -i  {} -q psnpublic -p 2".format(remove_rRNA_script)
        remove_rRNA_script_cmd="Quick_Sbatch.pl  -i  {} -p Batch3 -n 6 -m 40G".format(remove_rRNA_script)
        os.system(remove_rRNA_script_cmd)
        for sample in sample_info.keys():
            if sample in remove_rRNA.keys():
                remove_rRNA_R1=options.output + "/remove_rRNA/remove_rRNA_RawData/"+sample_info[sample]["lib"]+".R1.fastq.gz"
                remove_rRNA_R2=options.output + "/remove_rRNA/remove_rRNA_RawData/"+sample_info[sample]["lib"]+".R2.fastq.gz"
                new_rawfastq_sample="\t".join([sample,sample_info[sample]["lib"],remove_rRNA_R1,remove_rRNA_R2]) +"\n"
                new_rawfastq_file.write(new_rawfastq_sample)
            else:
                if len(sample_info[sample]["R1"]) >1 :
                    for buce in range(len(sample_info[sample]["R1"])):
                        new_rawfastq_sample="\t".join([sample,sample_info[sample]["lib"],sample_info[sample]["R1"][buce],sample_info[sample]["R2"][buce]]) +"\n"
                        new_rawfastq_file.write(new_rawfastq_sample)
                else:
                    new_rawfastq_sample="\t".join([sample,sample_info[sample]["lib"],sample_info[sample]["R1"][0],sample_info[sample]["R2"][0]]) +"\n"
                    new_rawfastq_file.write(new_rawfastq_sample)
    else:
        os.system("cp  {}  {}/raw_fastq.txt".format(options.raw_fastq,options.output))
    




                
