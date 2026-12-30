import json
import optparse  
import os
import glob
import sys
import time
import re
import pandas as pd
import getpass

user_name=getpass.getuser()
scriptDir=os.path.dirname(os.path.realpath(__file__))

RawFastqDir="/PERSONALBIO/work/datamanage/Datum/transcriptome/202*/*/"
FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/RawdataQC/RNASeq_Filter/"



def filterData(projectInfo,outDir,trim_data):
    # Cutadapter filter
    # if trim_data == "yes":
    #     filterCommand="perl {}/RNASeq_Filter.pl -raw {}/raw_fastq_new.txt -clean 100 -o {}/Filter".format(FilterscriptDir,outDir,outDir)
    # else:
    #     filterCommand="perl {}/RNASeq_Filter_notrim.pl -raw {}/raw_fastq_new.txt -clean 100 -o {}/Filter".format(FilterscriptDir,outDir,outDir)
    projectID=projectInfo['project']['projectID']
    filterCommand=f"python3  {scriptDir}/Fastp_Filter.py -r  {outDir}/raw_fastq_new.txt -o {outDir}/Filter -n {projectID}"
    #filterCommand=f"python3  {scriptDir}/Fastp_Filter_multiJob.py -r  {outDir}/raw_fastq_new.txt -o {outDir}/Filter -n {projectID}"
    print(filterCommand)
    os.system(filterCommand)
    fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
    os.system(fastqcCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data/*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*gz* {}/CleanData/".format(outDir,outDir))


def filterQuanData(projectInfo,outDir,trim_data):
    projectID=projectInfo['project']['projectID']
    filterCommand=f"perl /PERSONALBIO/work/transcriptome/t00/software/biosoftware/kcUMI_trim/process_kcUID.pl -i {outDir}/raw_fastq_new.txt -o {outDir}/Filter"
    print(filterCommand)
    os.system(filterCommand)
    fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
    os.system(fastqcCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data/*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*gz* {}/CleanData/".format(outDir,outDir))

def filterBGIData(projectInfo,outDir,trim_data):
    # if trim_data == "yes":
    #     filterCommand="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/BGI_filter/RNASeq_Filter.pl -raw {}/raw_fastq_new.txt -clean 100 -o {}/Filter".format(outDir,outDir)
    # else:
    #     filterCommand="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/RNASeq_Filter/BGI_filter/RNASeq_Filter_notrim.pl -raw {}/raw_fastq_new.txt -clean 100 -o {}/Filter".format(outDir,outDir)
    projectID=projectInfo['project']['projectID']
    filterCommand=f"python3 {scriptDir}/Fastp_Filter.py -r {outDir}/raw_fastq_new.txt -o {outDir}/Filter -n {projectID}"
    print(filterCommand)
    os.system(filterCommand)
    fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
    os.system(fastqcCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data/*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*gz* {}/CleanData/".format(outDir,outDir))

def filterMirna(projectInfo,outDir,json):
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
    configFile=open(outDir+"/bioo_config.txt","w")
    for sample in sorted(projectInfo["sample"]):
        configFile.write(sample+"\t"+"{}/RawData/{}.fastq.gz".format(outDir,sample)+"\t" + sample +"\t"+ sample +"\n")
    configFile.close()
    #filterCommand="python {script_dir}/miRNASeqFilter.py -o {out}/Filter -a AGATCGGAA -c {out}/config.txt".format(script_dir=scriptDir,out=outDir)
    #filterCommand="python {script_dir}/miRNASeqFilter.py -o {out}/Filter -a TGGAATTC -c {out}/config.txt".format(script_dir=scriptDir,out=outDir)
    #外泌体Qiagen：AACTGTAGGCACCATCAAT
    #filterCommand="python {script_dir}/miRNASeqFilter.py -o {out}/Filter --min 6 --max 120 -a AACTGTAGGCACCATCAAT -c {out}/config.txt".format(script_dir=scriptDir,out=outDir)
    #filterCommand="python {script_dir}/miRNASeqFilter.py -o {out}/Filter  -a AACTGTAGGCACCATCAAT -c {out}/config.txt".format(script_dir=scriptDir,out=outDir)
    #####Bioo试剂盒过滤
    #filterCommand="sh /PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/sRNA_tools/biookit_miRNAfilter.sh -m 18 -M 36 -a TGGAATTCTCGGGTGCCAAGG -c {out}/bioo_config.txt -o {out}/Filter".format(out=outDir)
    filterCommand=f"python3 {scriptDir}/miRNASeq_checkAdapter_Filter.py -i {outDir}/config.txt -j {json} -o {outDir}/Filter "
    os.system(filterCommand)
    if not os.path.exists(outDir+"/Filter/adapte.txt"):
        os.system(f'touch {outDir}/rawfastq_error')
        send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py  -j {json} -f {outDir}/Filter/sample_adapter_info.txt  -e \"miRNA接头有问题\" "' """
        # send_mail_command=f'python3 {scriptDir}/send_email.py  -j {json} -e "miRNA 接头有问题" -f {outDir}/Filter/sample_adapter_info.txt'
        # os.system(send_mail_command)
        sys.exit(1)
    os.system("cp {out}/Filter/reads_count.summary {out}/Filter/summary.xls".format(out=outDir))
    if not os.path.exists(outDir+"/CleanData"):
        os.makedirs(outDir+"/CleanData")
    for sample in sorted(projectInfo["sample"]):
        os.system("mv {out}/Filter/{sample}.fq.gz {out}/CleanData/".format(out=outDir,sample=sample))
        os.system("cd {out}/CleanData/ && md5sum {sample}.fq.gz > {sample}.fq.gz.md5".format(out=outDir,sample=sample))
        os.system("cd {out}/RawData/ && md5sum {sample}.fastq.gz > {sample}.fastq.gz.md5".format(out=outDir,sample=sample))

def filterMeth(projectInfo,outDir):
    filterCommand=f"python3 {scriptDir}/BS_filter/BS_Filter.py  -r {outDir}/raw_fastq_new.txt -o {outDir}/Filter"
    os.system(filterCommand)
    os.makedirs(outDir+"/RawData")
    os.makedirs(outDir+"/CleanData")
    os.system("ln -s {}/Filter/Raw_Data/*gz* {}/RawData/".format(outDir,outDir))
    os.system("ln -s {}/Filter/Clean_cutData/*_clean_*gz* {}/CleanData/".format(outDir,outDir))
    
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
        send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py   -j {options.json} -e \"数据还没下机单子就分配下来了，请及时联系生信处理\" "' """
        # send_mail_command=f'python3 {scriptDir}/send_email.py  -j {options.json} -e "数据还没下机单子就分配下来了，请及时联系生信处理" '
        # os.system(send_mail_command)
        sys.exit(1)
    elif os.system(preliminary_data_check_command):
        # send_mail_command=f'python3 {scriptDir}/send_email.py  -j {options.json} -e "下机数据有问题，请及时联系生信处理" '
        send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py  -j {options.json} -e \"下机数据有问题，请及时联系生信处理\" "' """
        # os.system(send_mail_command)
        sys.exit(1)
    libraryType="unkownType"
    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["libraryType"] == "真核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "Chip-seq文库":
            libraryType="CHIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "原核链特异性转录组文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "原核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "RIP-Seq文库":
            libraryType="RIPSeq"
        elif projectInfo["sample"][s]["libraryType"] == "circRNA":
            libraryType="CircRNA"
        elif projectInfo["sample"][s]["libraryType"] == "small RNA文库":
            libraryType="miRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "微量small RNA文库":
            libraryType="miRNASeq"
        elif re.search(r"全基因组甲基化",projectInfo["sample"][s]["libraryType"]):
            libraryType="DNA_meath"
        elif projectInfo["sample"][s]["libraryType"] == "LncRNA文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "真核链特异性转录组文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "微量转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "双链cDNA文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "精准定量转录组":
            libraryType="QuanSeq"
        else:
            libraryType="unkownType"

    if re.search(r"G clean data",projectInfo["project"]["projectInfo"]):
        trim_data="no"
    else:
        trim_data="yes"

    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["sequencePlatform"] == "NovaSeq":
            sequencePlatform="NovaSeq"
        elif projectInfo["sample"][s]["sequencePlatform"] == "BGI T7":
            sequencePlatform="BGI T7"
        else:
            sequencePlatform="NovaSeq"

    if libraryType == "miRNASeq":
        filterMirna(projectInfo,options.output,options.json)
    else:
        if re.search(r"风险建库",projectInfo["project"]["projectInfo"]):
            os.system(f'cp  {options.output}/raw_fastq.txt {options.output}/raw_fastq_new.txt')
        else:
            rRNA_result_Command="perl {}/RNASeq_Filter_cut1M.pl -raw {}/raw_fastq.txt -clean 100 -o {}/only_rRNA -only_rRNA 1 && sh {}/dup_stat.sh {}/only_rRNA/rRNA {}/only_rRNA/rRNA".format(FilterscriptDir,options.output,options.output,scriptDir,options.output,options.output)
            # with open(f'{options.output}/only_rRNA.sh','w') as fw:
            #     fw.write(rRNA_result_Command)
            # sbatch_cmd=f"Quick_Sbatch.pl  -i {options.output}/only_rRNA.sh -n 8 -m 30G -J {projectID}.onlyrRNA.sh -o {options.output}/LOG\n"
            #os.system(sbatch_cmd)
            os.system(rRNA_result_Command)
            remove_rRNA_Command="python3 {}/rRNA_remove.py  -j {} --raw_fastq {}/raw_fastq.txt --rRNA {}/only_rRNA/rRNA/rRNA_rate.xls -o {}".format(scriptDir,options.json,options.output,options.output,options.output)
            os.system(remove_rRNA_Command)
            preliminary_data_check_command=f'python3 {scriptDir}/data_check.py  -r {options.output}/raw_fastq_new.txt  -j {options.json} -o {options.output}/'
            if os.system(preliminary_data_check_command):
                #send_mail_command=f'python3 {scriptDir}/send_email.py  -j {options.json} -e "下机数据有问题，请及时联系生信处理" '
                send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py  -j {options.json} -e \"下机数据有问题，请及时联系生信处理\" "' """
                # os.system(send_mail_command)
                sys.exit(1)
        if libraryType=="DNA_meath":
            filterMeth(projectInfo,options.output)
        elif libraryType=="unkownType":
            print("libraryType is unkownType, please check!!!")
            os.system(f'touch {options.output}/rawfastq_error')
            send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py  -j {options.json} -e \"下机数据文库类型未知，请及时联系生信处理\" "' """
            #send_mail_command=f'python3 {scriptDir}/send_email.py  -j {options.json} -e "下机数据文库类型未知，请及时联系生信处理" '
            # os.system(send_mail_command)
            sys.exit(1)
        elif sequencePlatform=="BGI T7":
            filterBGIData(projectInfo,options.output,trim_data)
        elif libraryType=="QuanSeq":
            filterQuanData(projectInfo,options.output,trim_data)
        else:
            filterData(projectInfo,options.output,trim_data)
                #print("已经过滤完！")

    os.system("python3 {}/autoReport.py -j {} -o {} ".format(scriptDir,options.json,options.output))
    if os.path.exists(f"{options.output}/rawfastq_error"):
        print("There is a sample data volume that exceeds the offline data volume, please check!!!")
        send_mail_command=f"""ssh {user_name}@172.32.1.11 'bash -c "source ~/.bashrc && python3 {scriptDir}/send_email.py  -j {options.json} -e \"有样本分析数据量超过下机数据量，请及时联系生信处理\" "' """
        sys.exit(1)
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
                    os.system("cp /PERSONALBIO/work/transcriptome/Datum/Database/lamda_phage/Ref/ref.fa {out}/report/lamda_phage.fa".format(out=options.output))
                os.system("touch {}/finish".format(options.output) )
                #os.system("cat {}/raw_fastq.txt |cut -f3,4 |sed 's/\\t/\\n/' >> /PERSONALBIO/work/datamanage/Datum/transcriptome/okdir/t05/prjdone.ok".format(options.output) )
