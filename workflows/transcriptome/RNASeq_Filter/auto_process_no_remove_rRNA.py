import json
import optparse  
import os
import glob
import sys
import time

scriptDir=os.path.dirname(os.path.realpath(__file__))

RawFastqDir="/PERSONALBIO/work/datamanage/Datum/transcriptome/202*/*/"
FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/RawdataQC/RNASeq_Filter/"



def filterData(projectInfo,outDir):
    filterCommand="perl {}/RNASeq_Filter.pl -raw {}/raw_fastq.txt -clean 100 -o {}/Filter".format(FilterscriptDir,outDir,outDir)
    os.system(filterCommand)
    fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
    os.system(fastqcCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data//*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*gz* {}/CleanData/".format(outDir,outDir))

def filterMeth(projectInfo,outDir):
    filterCommand=f"python3 {scriptDir}/BS_filter/BS_Filter.py  -r {outDir}/raw_fastq.txt -o {outDir}/Filter"
    os.system(filterCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data/*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*_clean_*gz* {}/CleanData/".format(outDir,outDir))
    

def filterMirna(projectInfo,outDir):
    libraryFile=open(outDir+'/raw_fastq.txt','r')
    if not os.path.exists(outDir+"/RawData"):
        os.makedirs(outDir+"/RawData")
        for line in libraryFile.readlines():
            table=line.strip().split("\t")
            os.system("cat {} >> {}/RawData/{}.fastq.gz".format(table[2],outDir,table[0]))
    configFile=open(outDir+"/config.txt","w")
    for sample in sorted(projectInfo["sample"]):
        configFile.write(sample+"\t"+"{}/RawData/{}.fastq.gz".format(outDir,sample)+"\t" + projectInfo["sample"][sample]["libraryID"] +"\n")
    configFile.close()
    filterCommand="python {script_dir}/miRNASeqFilter.py -o {out}/Filter -a AGATCGGAA -c {out}/config.txt".format(script_dir=scriptDir,out=outDir)
    os.system(filterCommand)
    os.system("cp {out}/Filter/reads_count.summary {out}/Filter/summary.xls".format(out=outDir))
    if not os.path.exists(outDir+"/CleanData"):
        os.makedirs(outDir+"/CleanData")
    for sample in sorted(projectInfo["sample"]):
        os.system("mv {out}/Filter/{sample}.fq.gz {out}/CleanData/".format(out=outDir,sample=sample))
        os.system("cd {out}/CleanData/ && md5sum {sample}.fq.gz > {sample}.fq.gz.md5".format(out=outDir,sample=sample))
        os.system("cd {out}/RawData/ && md5sum {sample}.fastq.gz > {sample}.fastq.gz.md5".format(out=outDir,sample=sample))
    #os.system("rm {}/RawData/*fastq".format(outDir))
    #os.system("rm {}/Filter/*fq".format(outDir))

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
    options.output=os.path.realpath(options.output)
    libraryFile=open(options.output+"/library.txt","w")
    for sample in sorted(projectInfo["sample"]):
        libraryFile.write("\t".join([projectInfo['sample'][sample][x] for x in ("sampleID","libraryID","exceptData")])+"\n")
    libraryFile.close()
    contractID=projectInfo['project']['contractID']
    projectID=projectInfo['project']['projectID']
    os.system("perl "+scriptDir+"/ClassifyRawdataToSampleID.pl -r " + RawFastqDir + "/" + contractID + "/" + projectID +" -m "+options.output+"/library.txt -o "+options.output)
    preliminary_data_check_command=f'python3 {scriptDir}/data_check.py  -r {options.output}/raw_fastq.txt  -j {options.json} -o {options.output}/'
    if os.path.getsize(f"{options.output}/raw_fastq.txt") == 0 :
        print("Data has not been allocated, please check!!!")
        os.system(f'touch {options.output}/rawfastq_error')
        sys.exit(1)
    elif os.system(preliminary_data_check_command):
        sys.exit(1)
    libraryType="unkownType"
    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["libraryType"] == "真核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "Chip-seq文库":
            libraryType="CHIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "RIP-Seq文库":
            libraryType="RIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "原核链特异性转录组文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "原核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "circRNA":
            libraryType="CircRNA"
        elif projectInfo["sample"][s]["libraryType"] == "全基因组甲基化":
            libraryType="DNA_meath"
        elif projectInfo["sample"][s]["libraryType"] == "small RNA文库":
            libraryType="miRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "LncRNA文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "真核链特异性转录组文库":
            libraryType="lncRNASeq"
        else:
            libraryType="mRNASeq"

    if libraryType == "miRNASeq":
        filterMirna(projectInfo,options.output)
    else:
        preliminary_data_check_command=f'python3 {scriptDir}/data_check.py  -r {options.output}/raw_fastq.txt  -j {options.json} -o {options.output}/'
        if os.system(preliminary_data_check_command):
            sys.exit(1)
        if libraryType=="DNA_meath":
            pass
            #filterMeth(projectInfo,options.output)
        else:    
            filterData(projectInfo,options.output)

    os.system("python3 {}/autoReport.py -j {} -o {} ".format(scriptDir,options.json,options.output))
    if os.path.exists("/PERSONALBIO/work/transcriptome/t00/software/pipline/RnaSeqFilter_auto/"+libraryType):
        sig=os.system("perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/report/report_common_handle/report_common_handle.pl -i {out}/ -o {out}/report -v {out}/report_tmp/variable_cfg.ini -r /PERSONALBIO/work/transcriptome/t00/software/pipline/RnaSeqFilter_auto/{lib}".format(out=options.output,lib=libraryType));
        if sig == 0:
            os.system(f'sh {scriptDir}/add_company_info.sh  {options.json}  {options.output}')
            #os.system(f'sh {scriptDir}/Data_final_Check/fastq_stat.sh   {options.output}/Filter')
            #os.system(f'sh {scriptDir}/Data_final_Check/data_check.sh   {options.output}')
            if os.path.exists(f"{options.output}/data_check_error"):
                sys.exit(1)
            else:
                if libraryType != "miRNASeq":
                    os.system("cp {out}/Filter/rRNA/rRNA_rate.xls {out}/report/static/icon".format(out=options.output))
                if libraryType == "DNA_meath":
                    os.system("cp {out}/Filter/BS_conversion_rate/bs_conversion_rate.xls {out}/report/static/".format(out=options.output))
                    os.system("cp {out}/only_rRNA/rRNA/dup_rate.xls {out}/report/static/".format(out=options.output))
                os.system("touch {}/finish".format(options.output) )
