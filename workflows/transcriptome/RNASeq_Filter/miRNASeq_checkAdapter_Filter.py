import json
import optparse  
import os
import glob
import sys
import time
import re
from collections import defaultdict
import itertools
import gzip 

scriptDir=os.path.dirname(os.path.realpath(__file__))

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)

def adapter_choose(sample_adapter):
    adapter_dict={}
    for adapter in sample_adapter.keys():
        adapter_total_base=0 #计算第一种接头去接头后总base长度
        for seq_len,seq_num in sample_adapter[adapter].items():
            if seq_len == "all_seq":
                continue
            else:
                adapter_total_base+=int(seq_len) * seq_num
        adapter_dict[adapter]=adapter_total_base
    return min(adapter_dict,key=adapter_dict.get)


def get_adapter_info(sample,input,n_seq):
    adapte1="AGATCGGAA"
    adapte2="TGGAATTC"
    adapte3="AACTGTAGGCACCATCAAT"
    sample_adapter= defaultdict(dict)
    with gzip.open(input, 'rb') as f:
        #content = f.readlines()
        all_seq_count=n_seq
        # print(all_seq_count)
        # 统计有接头序列的序列数
        for line in  itertools.islice(f, 1,n_seq*4,4):
            #print(line.decode("utf-8"))
            seq = line.decode("utf-8").strip() # 提取序列
            # print(seq)
            for adapter  in [adapte1,adapte2,adapte3]:
                if adapter in seq:# 判断是否包含接头序列
                    seq_length=len(re.sub(f'{adapter}.*',"",seq))
                    sample_adapter[adapter].setdefault(seq_length,0)
                    sample_adapter[adapter][seq_length]=sample_adapter[adapter][seq_length]+1
                    sample_adapter[adapter].setdefault("all_seq",0)
                    sample_adapter[adapter]["all_seq"]=sample_adapter[adapter]["all_seq"]+1
        #print(sample_adapter)
    # for first_adapter in sample_adapter.keys():
    #     for second_adapter in sample_adapter.keys():
    # if len(sample_adapter.keys()==0):
    #     print(f"请手动确定接头序列!")
    #     return("No adapter")
    # elif len(sample_adapter.keys()==1):
    #     adapter=list(sample_adapter.keys())[0]
    #     if sample_adapter[adapter]["all_seq"]/all_seq_count >0.5:
    #         return(adapter)
    #     else:
    #         print(f"请手动确定接头序列!")
    #         return("No adapter")
    # elif len(sample_adapter.keys()==2):
    #     first_adapter,second_adapter = list(sample_adapter.keys())
    #     if (sample_adapter[first_adapter]["all_seq"]/all_seq_count >0.5 and sample_adapter[second_adapter]["all_seq"]/all_seq_count >0.5) :
    #         adapter=adapter_choose(sample_adapter)
    #         print(f"This adapter is\t{adapter}")
    #         return(adapter)
    #     elif (sample_adapter[first_adapter]["all_seq"]/all_seq_count >0.5):
    #         print(f"This adapter is\t{first_adapter}")
    #         return(first_adapter)
    #     elif (sample_adapter[second_adapter]["all_seq"]/all_seq_count >0.5):
    #         print(f"This adapter is\t{first_adapter}")
    #         return(second_adapter)
    #     else:
    #         print(f"请手动确定接头序列!")
    #         return("No adapter")
    # else:
    adapters=sample_adapter.copy().keys()
    for adapter in adapters: #上面写的有点啰嗦了，可以直接用这个
        if (sample_adapter[adapter]["all_seq"]/all_seq_count <=0.5):
            del sample_adapter[adapter]
    if(len(sample_adapter.keys())==0):
        print(f"{sample} 请手动确定接头序列!")
        return("No adapter")
    else:
        print(f"This {sample} adapter  may have the following types:\t"+"\t".join(sample_adapter.keys()))
        choose_adapter = adapter_choose(sample_adapter)
        print(f"This {sample} adapter is\t{choose_adapter}")
        return(choose_adapter)
            
    # if (sample_adapter[adapte1]["all_seq"]/all_seq_count >0.5 and sample_adapter[adapte2]["all_seq"]/all_seq_count >0.5 and sample_adapter[adapte3]["all_seq"]/all_seq_count >0.5):
    #     min_adapter=adapter_choose(sample_adapter)
    #     print(f"序列中有三种接头,分别为:{first_adapter}\t{second_adapter}")
    #     return(min_adapter)
    # else:
    #     for first_adapter,second_adapter in  list(itertools.combinations(sample_adapter.keys(),2)):
    #         if (first_adapter == second_adapter):
    #             continue
    #         else:
    #             if (sample_adapter[first_adapter]["all_seq"]/all_seq_count >0.5 and sample_adapter[second_adapter]["all_seq"]/all_seq_count >0.5) :
    #                 print(f"序列中有两种接头,分别为:{first_adapter}\t{second_adapter}")
    #                 first_adapter_total_base=0 #计算第一种接头去接头后总base长度
    #                 for seq_len,seq_num in sample_adapter[first_adapter].items():
    #                     if seq_len == "all_seq":
    #                         continue
    #                     else:
    #                         first_adapter_total_base+=int(seq_len) * seq_num
    #                 second_adapter_total_base=0 #计算第二种接头去接头后总base长度
    #                 for seq_len,seq_num in sample_adapter[second_adapter].items():
    #                     if seq_len == "all_seq":
    #                         continue
    #                     else:
    #                         second_adapter_total_base+=int(seq_len) * seq_num
    #                 if (first_adapter_total_base < second_adapter_total_base) :
    #                     print(f"This adapter is\t{first_adapter}")
    #                     return(first_adapter)
    #                 else:
    #                     print(f"This adapter is\t{second_adapter}")
    #                     return(second_adapter)
    #                 #print(f"{first_adapter_total_base}\t{second_adapter_total_base}")
    #             elif (sample_adapter[first_adapter]["all_seq"]/all_seq_count >0.5):
    #                 print(f"This adapter is\t{first_adapter}")
    #                 return(first_adapter)
    #             elif (sample_adapter[second_adapter]["all_seq"]/all_seq_count >0.5):
    #                 print(f"This adapter is\t{first_adapter}")
    #                 return(second_adapter)
    #             else:
    #                 print(f"请手动确定接头序列!")
    #                 return("No adapter")
                    
if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-i','--input',  
                    action='store',dest='input',  
                    help='Sample\traw_fastq.R1.gz')
    parser.add_option('-j','--json',  
                    action='store',dest='json',  
                    help='project json determine if it is bioo kit')
    parser.add_option('-n','--n_seq',  
                    action='store',dest='n_seq', type="int", default = 100000,  
                    help='Extraction sequence number judgment adapter')
    parser.add_option('--min',  
                    action='store',dest='min', type="int", default = 18,  
                    help='Minimum segment length')
    parser.add_option('--max',  
                    action='store',dest='max', type="int", default = 36,  
                    help='Max segment length')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    options,args=parser.parse_args()  
    if not options.input:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    outdir=os.path.realpath(options.output)
    make_dir(outdir)
    print(options.input)
    #all_sample_file=[]
    sample_adapter_info={}
    #all_sample_file=glob.glob(f"{options.input}/*fastq")
    fw=open(f"{outdir}/sample_adapter_info.txt","w")
    with open(f"{options.input}","r") as fi:
        for line in fi:
            lines=line.strip().split("\t")
            sample=lines[0]
            input_file=lines[1]
            adapter=get_adapter_info(sample,input_file,options.n_seq)
            fw.write(f'{sample}\t{adapter}\n')
            sample_adapter_info.setdefault(sample,adapter)
    fw.close()
    print(set(sample_adapter_info.values()))
    if "No adapter" in sample_adapter_info.values():
        print("这个项目有样本的接头无法判断，具体请看sample_adapter_info.txt 文件")
    elif (len(set(sample_adapter_info.values())) >1 ):
        print("这个项目样本有多重类型的接头，具体请看sample_adapter_info.txt 文件")
    elif (len(set(sample_adapter_info.values())) ==1 ):
        adapter_fw=open(f"{outdir}/adapte.txt","w")
        adapter=list(sample_adapter_info.values())[0]
        if adapter == "AGATCGGAA" :
            adapter_fw.write("诺唯赞自建库动物Vazyme：\tAGATCGGAA")
            filterCommand=f"python {scriptDir}/miRNASeqFilter.py -o {outdir} --min {options.min} --max {options.max} -a {adapter} -c {options.input}"
        elif adapter == "AACTGTAGGCACCATCAAT":
            adapter_fw.write("外泌体或生命互联Qiagen\tAACTGTAGGCACCATCAAT")
            filterCommand=f"python {scriptDir}/miRNASeqFilter.py -o {outdir} --min {options.min} --max {options.max} -a {adapter} -c {options.input}"
        elif adapter == "TGGAATTC":
            project_info=json.load(open(f"{options.json}",'r'))
            if re.search(r"外包",project_info["project"]["projectInfo"]):
                adapter_fw.write("联川Qiagen\tTGGAATTC")
                filterCommand=f"python {scriptDir}/miRNASeqFilter.py -o {outdir} --min {options.min} --max {options.max} -a {adapter} -c {options.input}"
            else:
                adapter_fw.write("植物Bioo\tTGGAATTCTCGGGTGCCAAGG")
                filterCommand=f"sh /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/biookit_miRNAfilter.sh -m {options.min} -M {options.max} -a TGGAATTCTCGGGTGCCAAGG -c {options.input} -o {outdir} && sh {scriptDir}/reads_count.summary.sh {outdir}"
        adapter_fw.close()
        os.system(filterCommand)
        print(filterCommand)
            
        
    else:
        print("分析报错，无法判断接头")

    
