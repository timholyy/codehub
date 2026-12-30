import json
import optparse  
import os
import glob
import sys
import time
import pandas as pd

scriptDir=os.path.dirname(os.path.realpath(__file__))

def mRNA_and_lncRNA(output,projectInfo):
    if not os.path.exists(output+"/Filter/Raw_Data"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/Raw_cutData")
        sys.exit(1)
    if not os.path.exists(output+"/Filter/Clean_cutData"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/Clean_cutData")
        sys.exit(1)
    if not os.path.exists(output+"/Filter/FastQC"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/FastQC")
        sys.exit(1)

    if not os.path.exists(output+"/report"):
        os.makedirs(output+"/report")
    if not os.path.exists(output+"/report_tmp"):
        os.makedirs(output+"/report_tmp")
    summaryFiles=sorted(glob.glob(output+"/Filter/Clean_cutData/*summary"))
    raw=open(output+"/report_tmp/rawdata_info.txt","w",encoding='utf-8') 
    clean=open(output+"/report_tmp/cleandata_info.txt","w",encoding='utf-8')

    for summary in summaryFiles:
        #print("find summary"+summary)
        f= open(summary,"r",encoding='utf-8') 
        f.readline()
        lines=f.readline().strip().split("\t")
        #print(lines)
        if int(lines[2]) < float(projectInfo["sample"][lines[0]]["exceptData"])*1e9 *0.9:
            print(f'{lines[0]} Insufficient data')
        if int(lines[2]) > float(projectInfo["sample"][lines[0]]["sequencedData"])*1e9 *1.05:
            print(f'{lines[0]} has a huge amount of data')
            os.system(f'touch {output}/rawfastq_error')
            #sys.exit(1)
        raw.write("\t".join([lines[x] for x in [0,1,2,11,5,10,12]])+"\n")
        clean.write("\t".join([lines[x] for x in [0,13,14,25,26]])+"\n")

    lib=open(output+"/report_tmp/library_info.txt","w",encoding='utf-8')
    lib.write("Sample\tLib. Name\tLib. Insert Size\tSequencing Platform\tSequencing Mode\n")
    for s in sorted(projectInfo["sample"]):
        lib.write("\t".join([s,projectInfo["sample"][s]["libraryID"],"380bp","Illumina","Paired-end,2×150bp"])+"\n")

    report_variable="""[array]
samples={}
[variable]
FastQC_dir=./Filter/FastQC
FilterSummary_dir=./Filter/Clean_cutData/
tmpdir=./report_tmp/
""".format(",".join(sorted(projectInfo["sample"].keys())))
    var=open(output+"/report_tmp/variable_cfg.ini","w",encoding='utf-8') 
    var.write(report_variable)

def DNA_meath(output,projectInfo):
    if not os.path.exists(output+"/Filter/Raw_Data"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/Raw_cutData")
        sys.exit(1)
    if not os.path.exists(output+"/Filter/Clean_cutData"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/Clean_cutData")
        sys.exit(1)
    if not os.path.exists(output+"/Filter/FastQC"):
        print("cant find Raw_cutData in input directory "+options.output+"/Filter/FastQC")
        sys.exit(1)

    if not os.path.exists(output+"/report"):
        os.makedirs(output+"/report")
    if not os.path.exists(output+"/report_tmp"):
        os.makedirs(output+"/report_tmp")

    os.system(f"cp {output}/Filter/Stat/*_info.txt {output}/report_tmp")

    lib=open(output+"/report_tmp/library_info.txt","w",encoding='utf-8')
    lib.write("Sample\tLib. Name\tLib. Insert Size\tSequencing Platform\tSequencing Mode\n")
    for s in sorted(projectInfo["sample"]):
        lib.write("\t".join([s,projectInfo["sample"][s]["libraryID"],"380bp","Illumina","Paired-end,2×150bp"])+"\n")

    report_variable="""[array]
samples={}
[variable]
FastQC_dir=./Filter/FastQC
FilterSummary_dir=./Filter/Clean_cutData/
tmpdir=./report_tmp/
""".format(",".join(sorted(projectInfo["sample"].keys())))
    var=open(output+"/report_tmp/variable_cfg.ini","w",encoding='utf-8') 
    var.write(report_variable)

def miRNA(output,projectInfo):
    if not os.path.exists(output+"/Filter"):
        print("cant find Filter in input directory "+options.output+"/Filter")
        sys.exit(1)

    if not os.path.exists(output+"/report"):
        os.makedirs(output+"/report")
    if not os.path.exists(output+"/report_tmp"):
        os.makedirs(output+"/report_tmp")

    report_variable="""[array]
samples={}
[variable]
miRNA_dir=./Filter/
tmpdir=./report_tmp/
""".format(",".join(sorted(projectInfo["sample"].keys())))
    var=open(output+"/report_tmp/variable_cfg.ini","w",encoding='utf-8') 
    var.write(report_variable)

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-j','--json',  
                    action='store',dest='json',  
                    help='project info file, in json formate')    
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
    options,args=parser.parse_args()  
    if not options.json:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    
    f=open(options.json,"r",encoding='utf-8') 
    projectInfo = json.load(f)
    f.close()

    libraryType="unkownType"
    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["libraryType"] == "真核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "Chip-seq文库":
            libraryType="CHIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "RIP-Seq文库":
            libraryType="RIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "circRNA":
            libraryType="CircRNA"
        elif projectInfo["sample"][s]["libraryType"] == "small RNA文库":
            libraryType="miRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "全基因组甲基化":
            libraryType="DNA_meath"
        elif projectInfo["sample"][s]["libraryType"] == "LncRNA文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "真核链特异性转录组文库":
            libraryType="lncRNASeq"
        else:
            libraryType="mRNASeq"

    if libraryType=="miRNASeq":
        miRNA(options.output,projectInfo)
    elif libraryType=="DNA_meath":
        DNA_meath(options.output,projectInfo)
    else:
        mRNA_and_lncRNA(options.output,projectInfo)

    exceptData={}
    for s in sorted(projectInfo["sample"]):
        exceptData.setdefault(projectInfo["sample"][s]["exceptData"],0)
        exceptData[projectInfo["sample"][s]["exceptData"]]+=1
    data=projectInfo["project"]
    data["date"]=time.strftime("%Y/%m/%d", time.localtime())
    data["sampleNumber"]=len(projectInfo["sample"])
    data["except"]=",".join(exceptData.keys())

    support=pd.read_table(f"{scriptDir}/support_info.txt",header=None,sep="\t",index_col=0)
    support_info=support.to_dict()[1]
    projectText="""项目编号	{contractID}
开题单号	{projectID}
项目类型	建库测序
物种名	-
样本形式	原样
样本数目	{sampleNumber}
测序平台	illumina
数据量	{except}G/样本
分析项目	标准生物信息分析
分析者工号	PN320211864
完成日期	{date}
技术支持	transsuport@personalbio.cn""".format(**data)
    pro=open(options.output+"/report_tmp/project_info.txt","w",encoding='utf-8') 
    pro.write(projectText)


