import json
import optparse  
import os
import glob
import sys
import time
import pandas as pd
import numpy as np
import re


scriptDir=os.path.dirname(os.path.realpath(__file__))
RawFastqDir="/PERSONALBIO/work/datamanage/Datum/transcriptome/2023/*/"
FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//RawdataQC/RNASeq_Filter/"
NoRefscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/noref_pipline/New_pipeline/"


def filterData(projectInfo,clean_num,outDir):
    #filterCommand="perl {}/RNASeq_Filter.pl -raw {}/raw_fastq.txt -clean {} -o {}/Filter".format(FilterscriptDir,outDir,clean_num,outDir)
    filterCommand=f"python3  {FilterscriptDir}/Fastp_Filter.py -r {outDir}/raw_fastq.txt  -o {outDir}/Filter -n Fastp_Filter"
    print(filterCommand)
    os.system(filterCommand)
    fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
    os.system(fastqcCommand)
    print(fastqcCommand)
    
    
def excel_to_dict(excel_file):
    df_info=pd.read_excel(excel_file,sheet_name='样品分组表')
    df_info=df_info.dropna(how="all")
    df_info=df_info.replace('-', '_', regex=True)
    #获取分组表样本信息的index
    for content_index,content in enumerate(df_info.iloc[:,0].to_list()):
        if content:
            if re.search(r'一个样本默认只分析一次',str(content)):
                sample_index =content_index+2
                break
    df=df_info.iloc[sample_index:,0:7]
    df.columns=["raw_sample","analysis_sample","group","compare_number","control","Treat","venn_list"]
    df=df[df.raw_sample.notna()|df.control.notna()].fillna(method="ffill")
    if pd.isnull(df.iloc[0,2]):
        print("请检查分组表，组名可能有问题，没有合并单元格或者组名里面信息填写不完整")
        sys.exit(1)
    #可能结题名称与送样名称一致，这一列全部没有写，针对这种情况进行处理
    if df["venn_list"].isna().all():
        df=df.fillna(method="ffill",axis=1)
        df["venn_list"]=None
    else:
        df=df.fillna(method="ffill",axis=1)
    df = df.applymap(lambda x: str(x).strip())
    df["compare"]=df["control"]+"_vs_"+df["Treat"]
    #df = df.applymap(lambda x: str(x).strip())
    #dff=df.set_index("raw_sample").T.to_dict()
    dff=df.iloc[:,0:3].drop_duplicates().set_index("raw_sample").T.to_dict()
    df_compare=df.iloc[:,3:].drop_duplicates("compare",keep="first").set_index("compare").T.to_dict()
    compare={str(df_compare[i]["compare_number"]):i for i in df_compare}
    #venn_list
    #compare={str(dff[i]["compare_number"]):dff[i]["compare"] for i in dff}
    if not df["venn_list"].isna().all():
        venn_list=list(df["venn_list"].unique())
        outdir = os.path.dirname(os.path.abspath(excel_file))
        with open(f'{outdir}/venn_list','w') as fw:
            for line in  venn_list:
                lines=re.split(r',|，|、',line)
                fw.write("\t".join([compare[i.strip()] for i in lines if i.strip() in compare ])+"\n")           
        fw.close()          
    return dff,df_compare

    
if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-j','--json',  
                    action='store',dest='json',  
                    help='project info file, in json formate')   
    parser.add_option('-x','--excel',  
                    action='store',dest='excel',  
                    help='project info file, in excel formate') 
    parser.add_option('-s','--species',  
                    action='store',dest='species',  
                    help='species info ') 
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
 
    options,args=parser.parse_args()  
    if not options.json:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    time.sleep(30)
    dff,df_compare=excel_to_dict(options.excel)
    with open(options.output+"/sample_group_info.json", "w") as sample_group_info:
        sample_group_info.write(json.dumps({dff[sample]["analysis_sample"]:sample for sample in dff}, indent=2,sort_keys=True))
    
    f=open(options.json,"r",encoding='utf-8') 
    projectInfo = json.load(f)
    f.close()
    if len(set([dff[sample]["analysis_sample"] for sample in dff])) != len(set(projectInfo['sample'].keys())):
        print("下机数据样本数与分组表样本数不一致")
        sys.exit(1)
    options.output=os.path.realpath(options.output)
    libraryFile=open(options.output+"/library.txt","w")

    for sample in sorted(projectInfo["sample"]):
        clean_num=projectInfo['sample'][sample]["exceptData"]
        libraryFile.write(dff[sample]['analysis_sample']+"\t")
        libraryFile.write("\t".join([projectInfo['sample'][sample][x] for x in ("libraryID","exceptData")])+"\n")
    libraryFile.close()
    
    contractID=projectInfo['project']['contractID']
    projectID=projectInfo['project']['projectID']
    os.system("perl "+scriptDir+"/ClassifyRawdataToSampleID.pl -r " + RawFastqDir + "/" + contractID + "/" + projectID +" -m "+options.output+"/library.txt -o "+options.output)
    libraryType="unkownType"
    for s in sorted(projectInfo["sample"]):
        if projectInfo["sample"][s]["libraryType"] == "真核非链特异性转录组文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "Chip-seq文库":
            libraryType="mRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "small RNA文库":
            libraryType="miRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "LncRNA文库":
            libraryType="lncRNASeq"
        elif projectInfo["sample"][s]["libraryType"] == "真核链特异性转录组文库":
            libraryType="lncRNASeq"
        else:
            libraryType="mRNASeq"
    ##过滤
    if libraryType == "mRNASeq":
        if re.search(r"风险建库",projectInfo["project"]["projectInfo"]):
            os.system(f'cp {options.output}/raw_fastq_raw.txt   {options.output}/raw_fastq.txt')
        else:
            rRNA_result_Command="perl {}/RNASeq_Filter.pl -raw {}/raw_fastq_raw.txt -clean 100 -o {}/only_rRNA -only_rRNA 1".format(FilterscriptDir,options.output,options.output)
            os.system(rRNA_result_Command)
            remove_rRNA_Command="python3 {}/rRNA_remove.py  -j {} --raw_fastq {}/raw_fastq_raw.txt --rRNA {}/only_rRNA/rRNA/rRNA_rate.xls -o {}/".format(scriptDir,options.json,options.output,options.output,options.output)
            os.system(remove_rRNA_Command)
            if os.path.exists(options.output+"/rRNA_Too_High.txt"):
                sys.exit(1)
        if os.system(f"python3 {scriptDir}/data_check.py -r {options.output}/raw_fastq.txt  -j {options.json} -o {options.output}/"):
            print("Data Error!!!!!There is an issue with the initial inspection of the data taken off the machine.")
            sys.exit(1)
        filterData(projectInfo,clean_num,options.output)
    else:
        sys.exit(1)
    
    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["sequencePlatform"] == "NovaSeq":
            sequencePlatform="NovaSeq"
        elif projectInfo["sample"][s]["sequencePlatform"] == "BGI T7":
            sequencePlatform="BGI T7"
        else:
            sequencePlatform=projectInfo["sample"][s]["sequencePlatform"]

    #写RNASeq_library_info.txt 文件
    if not os.path.exists(options.output+"/Tables"):
        os.makedirs(options.output+"/Tables")
    lib=open(options.output+"/Tables"+"/RNASeq_library_info.txt","w")
    lib.write("Sample\tLib. Name\tLib. Insert Size\tSequencing Platform\tSequencing Mode\tExp.Name\n")
    for sample in sorted(projectInfo["sample"]):
        lib.write(dff[sample]['analysis_sample']+"\t")
        lib.write("\t".join([projectInfo["sample"][sample]["libraryID"],"380bp",projectInfo["sample"][sample]["sequencePlatform"],"Paired-end,2×150bp",sample])+"\n")
    lib.close()
    
    #将技术支持的信息导入进去
    support=pd.read_table(f"{scriptDir}/support_info.txt",header=None,sep="\t",index_col=0)
    support_info=support.to_dict()[1]
    
    #写project_info.txt
    data=projectInfo["project"]
    data["species"]=options.species
    data["date"]=time.strftime("%Y/%m/%d", time.localtime())
    data["sampleNumber"]=len(projectInfo["sample"])
    data["except"]=clean_num
    projectText="""项目编号	{contractID}
开题单号	{projectID}
项目类型	无参考基因组转录组测序
物种名	-
样本形式	原样
样本数目	{sampleNumber}
测序平台	illumina
数据量	{except}G/样本
分析项目	标准生物信息分析
分析者工号	P2021
完成日期	{date}
技术支持	{techSuport}""".format(**data)  + f'（{support_info[data["techSuport"]]}，transsuport@personalbio.cn）'
    pro=open(options.output+"/Tables/project_info.txt","w",encoding='utf-8')
    pro.write(projectText)
    pro.close()
    
    #写config.txt
    config_file=open(options.output+"/"+projectID+"_config.txt","w")
    config_file_head="""iterm_ID,{projectID}
#Annotation information
species,{species}
#sample information
""".format(**data)
    config_file.write(config_file_head)
    for sample in sorted(projectInfo["sample"]):
        analysis_sample=dff[sample]['analysis_sample']
        config_file.write("fastq,{0},{1}/Filter/Clean_cutData/{0}_clean_R1.fq.gz,{1}/Filter/Clean_cutData/{0}_clean_R2.fq.gz\n".format(analysis_sample,options.output))
    for sample in sorted(projectInfo["sample"]):
        analysis_sample=dff[sample]['analysis_sample']
        group=dff[sample]['group']
        config_file.write("group,"+analysis_sample+","+group+"\n")
    for compare in df_compare:
        control_treat=compare.split("_vs_")
        config_file.write("contract,"+control_treat[0]+","+control_treat[1]+"\n")
    config_file_tail="""
#Analysis pipline
Assembly,trinity,yes

Annotation,nr,yes
Annotation,eggnog_mapper2go,yes
Annotation,KEGG,yes
Annotation,eggNOG,yes
Annotation,swissprot,yes
Annotation,Pfam,yes
Annotation,merge_stat,yes

Expression,rsem,yes
Expression,fpkm,yes
Expression,DESeq,yes
Expression,enrichment,yes
Expression,heatmap,yes

Structure,ORF,yes
Structure,SSR,yes
Structure,SNP,yes

MapQC,PCA,yes
MapQC,coverage,yes
MapQC,density,yes
MapQC,saturation,yes
MapQC,correlation,yes

Additional,TF,yes
Additional,Network,yes
"""
    config_file.write(config_file_tail)
    config_file.close()
    
    #无参主流程分析
    NoRef_pipline_command="perl {0}/RNASeq_Denovo_Main_v9_slurm.pl -cfg {1}/{2}_config.txt -o {1}".format(NoRefscriptDir,options.output,projectID)
    with open(options.output+"/"+projectID+".NoRef_auto.sh","w") as fi:
        fi.write(NoRef_pipline_command)
    auto_quick_bsub=f'Quick_Sbatch.pl -i {options.output}/{projectID}.NoRef_auto.sh -p Batch2 -n 2 -o {options.output}/LOG'
    print(auto_quick_bsub)
    os.system(auto_quick_bsub)
    
    #Report
    report_command=f'python3 {scriptDir}/autoReport.py -c {options.output}/{projectID}_config.txt -o {options.output}'
    print(report_command)
    if os.system(report_command) ==0:    
        os.system(f'sh {scriptDir}/add_company_info.sh  {options.json}  {options.output}')
        if os.path.exists(f'{options.output}/venn_list'):
                os.system(f'sh {scriptDir}/venn.ready.sh {options.output}')
        os.system(f"touch {options.output}/finish")
        #os.system("user=`whoami`; cat {}/raw_fastq_raw.txt |cut -f3,4 |sed 's/\\t/\\n/' >> /PERSONALBIO/work/datamanage/Datum/transcriptome/okdir/$user/prjdone.ok".format(options.output) )
