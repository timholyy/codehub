import optparse
import json
import os,sys
from collections import defaultdict

def make_dir(dir):
    if not os.path.exists(dir):
        os.makedirs(dir)
        
def classify_summary(outdir,*file):
    classify_summary_res=defaultdict(dict)
    fi_w=open(outdir+"/all.classify.summary","w")
    fi_w.write("classification\t")
    for sample_clasify in file:
        sample_dir=os.path.dirname(sample_clasify)
        sample=os.path.basename(sample_dir)
        fi_w.write(sample+"\t")
        with open(sample_clasify,"r") as fi:
            for line in fi.readlines():
                if line.strip().startswith("classification"):
                    pass
                else:
                    lines=line.strip().split("\t")
                    classify_summary_res[lines[0]][sample]=lines[1]
    fi_w.write("\n")
    for k in classify_summary_res :
        fi_w.write(k)
        [fi_w.write("\t"+classify_summary_res[k][i]) for i in classify_summary_res[k] ]
        fi_w.write("\n")
    fi_w.close()

def cluster_summary(outdir,*file):
    fi_w=open(outdir+"/all.classify.summary","w")
                    
                    
                

scriptDir=os.path.dirname(os.path.realpath(__file__))
IsoSeqScriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/IsoSeq"

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")  
    parser.add_option('-i','--sample_iso_dir',  
                    action='store',dest='sample_iso_dir',  
                    help='01_IsoSeq/Iso_sample')    
    parser.add_option('-s','--Iso_sample',  
                    action='store',dest='Iso_sample',  
                    help='sample1,sample2,sample2 [default:%default]')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='outout file  [default:%default]')
 
    options,args=parser.parse_args()  
    if not options.sample_iso_dir or not options.Iso_sample:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    make_dir(options.output)
    options.output=os.path.realpath(options.output)
    
    make_dir(options.output+"/ccs")
    #make_dir(options.output+"/classify")
    
    #ccs_statistic
    for isoseq_sample in options.Iso_sample.split(","):
        make_dir(options.output+"/classify/"+isoseq_sample)
        roi_summary_command=f'perl {IsoSeqScriptDir}/roi_summary/roi_summary.pl {isoseq_sample}:{options.sample_iso_dir}/{isoseq_sample}/01_CCS/{isoseq_sample}.ccs.bam -o  {options.output}/ccs/'
        print(roi_summary_command)
        os.system(roi_summary_command)
        classify_cmd=f'perl {scriptDir}/Isoseq3_stat/ccs_classify_stat.pl -refine {options.sample_iso_dir}/{isoseq_sample}/03_Refine/ -lima {options.sample_iso_dir}/{isoseq_sample}/ -o {options.output}/classify/{isoseq_sample}'
        print(classify_cmd)
        os.system(classify_cmd)
        Cluster_cmd=f'sh {scriptDir}/all.HQ.summary.sh {options.sample_iso_dir}/{isoseq_sample}/04_Cluster  {isoseq_sample}'
        print(Cluster_cmd)
        os.system(Cluster_cmd)

    classify_file=[f'{options.output}/classify/{i}/classify_summary.txt' for i in options.Iso_sample.split(",") ]
    classify_summary(options.output,*classify_file)
    ROI_HQ_summary_cmd=f'sh {scriptDir}/summary.sh  {options.output}'
    print(ROI_HQ_summary_cmd)
    os.system(ROI_HQ_summary_cmd)
    
   
