#!/PERSONALBIO/work/transcriptome/t00/software/local/bin/python3.7
import json
import optparse  
import os
import glob
import sys
import time
import pandas as pd
import numpy as np
from collections import defaultdict
import sqlite3
import re


scriptDir=os.path.dirname(os.path.realpath(__file__))
RawFastqDir="/PERSONALBIO/work/datamanage/Datum/transcriptome/2023/*/"
FilterscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/RawdataQC/RNASeq_Filter/"
RefscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/"
NoRefscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/noref_pipline/New_pipeline/"


def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)
#过滤
# def filterData(projectInfo,clean_num,outDir):
#     filterCommand="perl {}/RNASeq_Filter.pl -raw {}/raw_fastq_new.txt -clean {} -o {}/Filter".format(FilterscriptDir,outDir,clean_num,outDir)
#     print(filterCommand)
#     os.system(filterCommand)
#     fastqcCommand="ls {}/Filter/Raw_Data/*gz | xargs  perl {}/run_fastqc.pl -o {}/Filter/FastQC".format(outDir,scriptDir,outDir)
#     os.system(fastqcCommand)
#     print(fastqcCommand)

#获取分组表的全部信息
def excel_to_dict(excel_file,genome_choose_not_strict=False):
    df_info=pd.read_excel(excel_file,sheet_name='样品分组表',dtype=str)
    df_info=df_info.dropna(how="all")
    df_info=df_info.replace('-', '_', regex=True)
    for content_index,content in enumerate(df_info.iloc[:,0].to_list()):
        if content:
            if re.search(r'一个样本默认只分析一次',str(content)):
                sample_index =content_index+2
            if re.search(r'^物种中文名',str(content)):
                species_ZhName_index=content_index
            if re.search(r'^参考基因组链接',str(content)):
                genome_index=content_index
    if re.search(r'参考基因组链接.*（有参转录组，必填，请在参考基因组列表中选择，有则写编号，无则写自己确认好的链接.*?：',df_info.iloc[genome_index,0]):
        
        GENOME_ID = re.search(r'参考基因组链接.+（有参转录组，必填，请在参考基因组列表中选择，有则写编号，无则写自己确认好的链接.*?：(.*)',df_info.iloc[genome_index,0]).group(1).strip()
        if re.search(r'^\d+$',GENOME_ID) or re.search(r'编号.*?(\d+)$',GENOME_ID):
            if GENOME_ID.isdigit():
                GENOME_ID2=GENOME_ID
            else:
                GENOME_ID2=re.search(r'编号.*?(\d+)$',GENOME_ID).group(1)
            print("参考基因组信息从参考基因组序号中获取。")
            conn=sqlite3.connect(f"{scriptDir}/Genome_info.db")
            c=conn.cursor()
            cursor=c.execute(f'select ZHONGWEN_NAME,LATIN_NAME,ENRICHMENTORG,GENOME_DIR from GENOME_INFO where GENOME_ID == "{GENOME_ID2}" ') ;
            cursor_res=cursor.fetchall()
            if len(cursor_res) == 0:
                refCfg=["Unknown","Unknown","",""]
            elif len(cursor_res) == 1:
                refCfg=list(cursor_res[0])
            else:
                refCfg=["Unknown","Unknown","",""]
            conn.close()
        else:
            refCfg=["Unknown","Unknown","",""]
            print("参考基因组信息无法从参考基因组序号中获取，请手动分析或者加参数-r 随机选择最佳的基因组进行分析")
            #print("参考基因组信息无法从参考基因组序号中获取，请手动分析")
    else:
        refCfg=["Unknown","Unknown","",""]
        print("参考基因组信息无法从参考基因组序号中获取，请手动分析或者加参数-r 随机选择最佳的基因组进行分析")
        
    
    if(refCfg == ["Unknown","Unknown","",""] and genome_choose_not_strict == True):
        if not genome_index and not species_ZhName_index and not sample_index:
            print("Please check the grouping table!!!!!!!")
            sys.exit(1)
        #获取样品分组表中的物种中文名，物种拉丁名，物种的基因组链接，只需要其中一个即可
        if re.search(r'物种中文名..(.*)',df_info.iloc[species_ZhName_index,0]):
            if pd.isna(df_info.iloc[species_ZhName_index,1]):
                species_ZhName=re.search(r'物种中文名..(.*)',df_info.iloc[species_ZhName_index,0]).group(1).strip()
            else:
                species_ZhName=df_info.iloc[species_ZhName_index,1].strip()    
        else:
            species_ZhName="Unknown"
        if re.search(r'物种拉丁文名..(.*)',df_info.iloc[species_ZhName_index,3]):
            if pd.isna(df_info.iloc[species_ZhName_index,4]):
                species_latin=re.search(r'物种拉丁文名..(.*)',df_info.iloc[species_ZhName_index,3]).group(1).strip()
            else:
                species_latin=df_info.iloc[species_ZhName_index,4].strip()
        else:
            species_latin="Unknown"
        refCfg=[species_ZhName,species_latin]
        species_genome_info=df_info.iloc[genome_index,0]
        if re.search(r'(http.*)|(ftp.*)',species_genome_info):
            species_genome_info_url=re.search(r'(http.*)|(ftp.*)',species_genome_info).group().strip()
        #elif re.search(r'默认',species_genome_info):
        #    species_genome_info_url="默认"
        else:
            species_genome_info_url=None
        #获取基因组refCfg 文件路径
        conn=sqlite3.connect(f"{scriptDir}/Genome_info.db")
        c=conn.cursor()
        if  species_genome_info_url:
            cursor=c.execute(f'select SOURCE,GENOME_URL,ENRICHMENTORG,GENOME_DIR from GENOME_INFO where ZHONGWEN_NAME == "{species_ZhName}" or LATIN_NAME like "{species_latin}" or GENOME_URL == "{species_genome_info_url}"') ;
            cursor_res=cursor.fetchall()
            if len(cursor_res) == 0:
                refCfg.extend(["",""])
            elif len(cursor_res) == 1:
                if re.search(f"{cursor_res[0][0]}",species_genome_info_url,re.I):
                    refCfg.extend([cursor_res[0][2],cursor_res[0][3]])
                elif species_genome_info_url == "默认":
                    refCfg.extend([cursor_res[0][2],cursor_res[0][3]])
                else:
                    refCfg.extend(["",""])
            else:
                for i in cursor_res:
                    if re.search(f"{i[0]}",species_genome_info_url,re.I):
                        refCfg.extend([i[2],i[3]])
                        break
                if len(refCfg)==2:
                    refCfg.extend(["",""])
        else:
            cursor=c.execute(f'select SOURCE,GENOME_URL,ENRICHMENTORG,GENOME_DIR from GENOME_INFO where ZHONGWEN_NAME == "{species_ZhName}" or LATIN_NAME like "{species_latin}" ') ;
            cursor_res=cursor.fetchall()
            if len(cursor_res) == 0:
                refCfg.extend(["",""])
            elif len(cursor_res) == 1:
                refCfg.extend([cursor_res[0][2],cursor_res[0][3]])
            else:
                #什么信息都没有，默认选择第一个基因组进行分析，
                refCfg.extend([cursor_res[0][2],cursor_res[0][3]])
              
                    
                    
    #获取样品分组表分组信息和比较组信息
    #获取分组表样本信息的index
    #for content_index,content in enumerate(df_info.iloc[:,0].to_list()):
    #    if content:
    #        if re.search(r'一个样本默认只分析一次',str(content)):
    #            sample_index =content_index+2
    #            break
    df=df_info.iloc[sample_index:,0:7].applymap(lambda x: np.nan if str(x).isspace() else x)
    #判断有没有venn图
    #df.iloc[10:,6].isnull().all()
    # df.columns=["raw_sample","group","analysis_sample","compare_number","control","Treat"]
    df.columns=["raw_sample","analysis_sample","group","compare_number","control","Treat","venn_list"]
    #df=df[df.raw_sample.notna()].fillna(method="ffill")
    df=df[df.raw_sample.notna()| df.control.notna()].fillna(method="ffill") 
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
    #compare={str(dff[i]["compare_number"]):dff[i]["compare"] for i in dff}
    #venn_list
    if not df["venn_list"].isna().all():
        venn_list=list(df["venn_list"].unique())
    else:
        venn_list=None
    group_excel=defaultdict(list)
    for sample in sorted(dff.keys()):
        sample_group=dff[sample]['group']
        if dff[sample]['analysis_sample'] not in group_excel[sample_group]:
            group_excel[sample_group].append(dff[sample]['analysis_sample'])
        
    return dff,compare,group_excel,refCfg,venn_list
    #compare
    #{str(dff[i]["compare_number"]):dff[i]["compare"] for i in dff}
    #venn=set(dff[i]["venn_list"] for i in dff

def venn_list(outdir,compare,venn):
    with open(f'{outdir}/venn_list','w') as fw:
        for line in  venn:
            lines=re.split(r',|，',line)
            fw.write("\t".join([compare[i.strip()] for i in lines if str(i).strip() in compare ])+"\n")           
    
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
    parser.add_option('-r','--genome_choose_not_strict',  
                    action='store_true',dest='genome_choose_not_strict',  
                    help='Choose an optimal genome at random ')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
 
    options,args=parser.parse_args()  
    if not options.json or not options.excel:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    time.sleep(30)
    
    if options.genome_choose_not_strict:
        dff,all_compare,group_excel,refCfg,venn=excel_to_dict(options.excel,genome_choose_not_strict=options.genome_choose_not_strict)
    else:
        dff,all_compare,group_excel,refCfg,venn=excel_to_dict(options.excel)
    print(refCfg)
    with open(options.output+"/sample_group_info.json", "w") as sample_group_info:
        sample_group_info.write(json.dumps({dff[sample]["analysis_sample"]:sample for sample in dff}, indent=2,sort_keys=True))
    f=open(options.json,"r",encoding='utf-8') 
    projectInfo = json.load(f)
    f.close()
    if len(set([dff[sample]["analysis_sample"] for sample in dff])) != len(set(projectInfo['sample'].keys())):
        print("请检查分组表，下机数据样本数与分组表样本数不一致")
        sys.exit(1)
    options.output=os.path.realpath(options.output)
    make_dir(f'{options.output}/config')
    make_dir(f'{options.output}/report_tmp')
    if  venn:
        venn_list(options.output,all_compare,venn)
    
    
    libraryFile=open(options.output+"/config/library.txt","w")
    sort_sample={dff[sample]['analysis_sample']:sample for sample in projectInfo["sample"]}
    for sample in [sort_sample[i] for i in sorted(sort_sample.keys())]:
        clean_num=projectInfo['sample'][sample]["exceptData"]
        libraryFile.write(dff[sample]['analysis_sample']+"\t")
        libraryFile.write("\t".join([projectInfo['sample'][sample][x] for x in ("libraryID","exceptData")])+"\n")
    libraryFile.close()
    
    #venn_list
    # venn_list(options.output,all_compare,venn)
    contractID=projectInfo['project']['contractID']
    projectID=projectInfo['project']['projectID']
    os.system("perl "+scriptDir+"/ClassifyRawdataToSampleID.pl -r " + RawFastqDir + "/" + contractID + "/" + projectID +" -m "+options.output+"/config/library.txt -o "+options.output+"/config")
    libraryType="unkownType"
    for s in projectInfo["sample"]:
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
    if libraryType == "mRNASeq" or libraryType == "lncRNASeq":
        #判断是否风险建库
        if re.search(r"风险建库",projectInfo["project"]["projectInfo"]):
            os.system(f'cp {options.output}/config/raw_fastq_raw.txt   {options.output}/config/raw_fastq.txt')
        else:
            rRNA_result_Command="perl {}/RNASeq_Filter.pl -raw {}/config/raw_fastq_raw.txt -clean 100 -o {}/only_rRNA -only_rRNA 1".format(FilterscriptDir,options.output,options.output)
            os.system(rRNA_result_Command)
            remove_rRNA_Command="python3 {}/rRNA_remove.py  -j {} --raw_fastq {}/config/raw_fastq_raw.txt --rRNA {}/only_rRNA/rRNA/rRNA_rate.xls -o {}/config".format(scriptDir,options.json,options.output,options.output,options.output)
            os.system(remove_rRNA_Command)
            if os.path.exists(options.output+"/rRNA_Too_High.txt"):
                sys.exit(1)
            # filterData(projectInfo,clean_num,options.output)
    else:
        print("Unconventional library construction, please check")
        sys.exit(1)

    for s in projectInfo["sample"]:
        if projectInfo["sample"][s]["sequencePlatform"] == "NovaSeq":
            sequencePlatform="NovaSeq"
        elif projectInfo["sample"][s]["sequencePlatform"] == "BGI T7":
            sequencePlatform="BGI T7"
        else:
            sequencePlatform=projectInfo["sample"][s]["sequencePlatform"]
    #写library_info.txt 文件
    lib=open(options.output+"/report_tmp"+"/library_info.txt","w")
    lib.write("Sample\tLib. Name\tLib. Insert Size\tSequencing Platform\tSequencing Mode\tExp.Name\n")
    for sample in [sort_sample[i] for i in sorted(sort_sample.keys())]:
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
    data["zhongwenName"]=refCfg[0]
    data["latinName"]=refCfg[1]
    data["enrichmentorg"]=refCfg[2]
    data["refCfg_dir"]=refCfg[3]
    data["lncRNA_lib"]=1 if libraryType == "lncRNASeq" else 0 
    if libraryType == "lncRNASeq" and re.search(r"lncRNA",projectInfo["project"]["projectInfo"],re.I):
        data["lncRNA"]=1
    else:
        data["lncRNA"]=0
    data["str_spec"]="first" if libraryType == "lncRNASeq" else "no"
    #data.update(support_info)
    if data["techSuport"] not in support_info:
        data["techSuport"]="派森诺"   
    projectText="""项目编号	{contractID}
开题单号	{projectID}
项目类型	有参考基因组转录组测序
物种名	{zhongwenName}（<i>{latinName}</i>）
样本形式	原样
样本数目	{sampleNumber}
测序平台	illumina
数据量	{except}G/样本
分析项目	标准生物信息分析
分析者工号	P2021
完成日期	{date}
技术支持	{techSuport}""".format(**data) + f'（{support_info[data["techSuport"]]}，transsuport@personalbio.cn）'
    pro=open(options.output+"/report_tmp/project_info.txt","w",encoding='utf-8')
    pro.write(projectText)
    pro.close()
    
    #写config.txt
    config_file=open(options.output+"/config/config.ini","w")
    if refCfg[3]:
        os.system(f"cp {refCfg[3]}/refCfg.ini {options.output}/config/ ")
        if data["species"] == "fungi":
            os.system(f"ln -s  {scriptDir}/09_TFs {options.output} ")
        else:
            os.system(f"ln -s  {refCfg[3]}/09_TFs {options.output} ")
    config_file_head="""[Global]
item_id={projectID}
refCfg={refCfg_dir}/refCfg.ini

# lncRNA: do lncRNA analysis,  it will be used for newTranscript to decide 
# whether contain transcripts predicted as lncRNA in newTranscript, and report type
# options: 0, 1
lncRNA={lncRNA_lib}

""".format(**data)
    config_file.write(config_file_head)
    for sample in [sort_sample[i] for i in sorted(sort_sample.keys())]:
        analysis_sample=dff[sample]['analysis_sample']
        config_file.write(f'samples={analysis_sample}\n')
    config_file.write("\n")
        # confddig_file.write("fastq,{0},{1}/Filter/Clean_cutData/{0}_clean_R1.fq.gz,{1}/Filter/Clean_cutData/{0}_clean_R2.fq.gz\n".format(analysis_sample,options.output))
    for group in group_excel:
        config_file.write("mRNAGroup="+group+":"+",".join(group_excel[group])+"\n")
    config_file.write("\n")
    for compare in set(all_compare.values()):
        control_treat=compare.split("_vs_")
        config_file.write("mRNAContrast="+",".join(control_treat)+"\n")
    config_file.write("\n")
    config_file_tail="""
# if lncRNAGroup and lncRNAContrast are not offered
# mRNAGroup and mRNAContrast will be used for lncRNA
#lncRNAGroup=groupA:sampleA1,sampleA2
#lncRNAGroup=groupB:sampleB1,sampleB2
#lncRNAContrast: control,case
#lncRNAContrast=groupA,groupB

[ModuleParam]
# rawbases: clean bases for rawDataFilter, unit G
rawbases={except}
# rawDataFilterThread: max thread number for rawDataFilter, should not exceed sample number
rawDataFilterThread=6

# str_spec: strand-specific, will be used in hisat2, mRNAExpression(htseq-count), exonDEXSeq(DEXSeq), diffAS(rMATS)
# options: first, second, no
str_spec={str_spec}

# enrichmentOrg: 3-letter abbreviation for organisms in KEGG, used in KEGG enrichment
enrichmentOrg={enrichmentorg}

# kingdom: used for new transcript blast NR, eggNOG
# options: animal, plant, fungi
kingdom={species}

# mRNALog2fc:  log2foldchange threthold in all mRNA DE-related analysis, postive number
mRNALog2fc=1
# mRNAPval: pvalue threthold in all mRNA DE-related analysis
mRNAPval=0.05
# lncRNALog2fc: log2foldchange threthold in all lncRNA DE-related analysis, postive number
lncRNALog2fc=1
# lncRNAPval: pvalue threthold in all lncRNA DE-related analysis
lncRNAPval=0.05

# exonDEXSeqPval: pvalue threthold for exonDEXSeq
exonDEXSeqPval=0.05
# exonDEXSeqThread: max threads number for exonDEXSeq, if it exceeds sample number or contrast pair number, actually use sample number or contrast pair number instead
exonDEXSeqThread=8

# degPPIScore: score threthold for degPPI
degPPIScore=0.95
# degPPIMode: both nodes/either node of an interaction pair in network should be differetial expression genes
# options: both, either
# if interaction pairs chosen by both mode is less than 500, try either mode 
degPPIMode=both

# diffASReadLength: read length in fastq files, used in rMATS
diffASReadLength=151

# splitNewTranscriptNum: split new transcript fasta file number, for blastNR, blastEggNOG, blastSwissprot and blast2go
splitNewTranscriptNum=10

# lncRNATransTargetPval: pvalue threshold for choose lncRNA trans target mRNA
lncRNATransTargetPval=0.05
# lncRNATransTargetCorrelation: correlation threshold for choose lncRNA trans target mRNA
lncRNATransTargetCorrelation=0.9

# DELncRNACisTargetNetWorkMrnaMode: mRNA mode for DELncRNACisTargetNetWork, only differential expression/all mRNA genes of an interaction pair can be in network
# options: de, all
DELncRNACisTargetNetWorkMrnaMode=de
# DELncRNATransTargetNetWorkMrnaMode: mRNA mode for DELncRNATransTargetNetWork, only differential expression/all mRNA genes of an interaction pair can be in network
# options: de, all
DELncRNATransTargetNetWorkMrnaMode=de

# max number of ananlysis modules running at the same time.
# The max pbs or lsf job number can be calculated like analysisModulesThread * sampleNumber
# or analysisModulesThread * groupNumber, so please control analysisModulesThread under different conditions
analysisModulesThread=8

# submitAll: submit all commands to pbs/lsf, careful to use this parameter. 
# if submitAll is not active or its value is blank, whether a command will be submit is decided by the default value defined in autoprocess.
# options: 0(submit none), 1(submit all)
#submitAll=

[AnalysisModules]
#Base
rawDataFilter=1
hisat2=1

#MapQC
FastQC=1
innerDistance=1
geneBodyCoverage=1
readDistribution=1
saturation=1
mapStat=1
mappedReadsDepth=1
bam2bw=1

#mRNA Expression
mRNAExpression=1
mRNA_violin=1
mRNA_density=1
mRNA_correlation=1
mRNA_PCA=1
mRNA_upsetForExpGeneInSamples=1
geneBiotypeStat=1
mRNA_geneNumOfExpLevel=1

#mRNA DESeq
mRNADESeq=1
mRNA_heatmap=1
mRNA_trend=1
mRNA_venn=1
mRNA_V_MA=1
exonDEXSeq=1
mRNAGenomeCircos=1
degPPI=1
mRNA_diffTF=1
mRNAGSEA=1
mRNAEnrichment=1

#Structure
SNP=1
diffAS=1
stringtie=1
UTR=1
newTranscript=1
splitNewTranscriptFa=1
newTranscriptBlastNR=1
newTranscriptBlast2go=1
newTranscriptBlastKEGG=1
newTranscriptBlastEggNOG=1
newTranscriptBlastSwissprot=1
newTranscriptMergeAnnotation=1

#predict novel lncRNA
findPotentialLncRNA={lncRNA}
CNCI={lncRNA}
pfam={lncRNA}
PLEK={lncRNA}
obtainNovelLncRNA={lncRNA}
mergeKnownNovelLncRNA={lncRNA}

#lncRNA Expression
lncRNAExpression={lncRNA}
lncRNA_violin={lncRNA}
lncRNA_density={lncRNA}
lncRNA_correlation={lncRNA}
lncRNA_PCA={lncRNA}
lncRNA_upsetForExpGeneInSamples={lncRNA}
lncRNA_geneNumOfExpLevel={lncRNA}

#lncRNA DE
lncRNADESeq={lncRNA}
lncRNA_heatmap={lncRNA}
lncRNA_trend={lncRNA}
lncRNA_venn={lncRNA}
lncRNA_V_MA={lncRNA}
lncRNAGenomeCircos={lncRNA}

#interaction with mRNA
lncRNACisTarget={lncRNA}
lncRNATransTarget={lncRNA}
compareMrnaAndLncRNA={lncRNA}

#DE lncRNA target
DELncRNACisTarget={lncRNA}
DELncRNATransTarget={lncRNA}
DELncRNACisTargetNetWork={lncRNA}
DELncRNATransTargetNetWork={lncRNA}
DELncRNACisTargetEnrichment={lncRNA}
DELncRNATransTargetEnrichment={lncRNA}

#interaction with miRNA
lncRNAMiRNA={lncRNA}


[Report]
# report: to create report
report=1

[check]
# rawDataFilter: rawBases, rawQ30Rate, usefulBases
rawDataFilter=1

# hisat2: overallRate, concordantRate
hisat2=1

# mapStat: multipleMapped, mapToInterGene, mappedToExon
mapStat=1
""".format(**data)
    config_file.write(config_file_tail)
    config_file.close()
    os.system(f"cp {scriptDir}/variable_cfg.ini {options.output}/config")
    if len(dff) != len(projectInfo["sample"]):
        print("The number of LIMS samples is inconsistent with that of grouping table samples")
        sys.exit(1)
    if os.system(f"python3 {scriptDir}/data_check.py -r {options.output}/config/raw_fastq.txt  -j {options.json} -o {options.output}/"):
        print("Data Error!!!!!There is an issue with the initial inspection of the data taken off the machine.")
        sys.exit(1)
    #有参主流程分析
    if refCfg[3]: 
        Ref_pipline_command=f"perl {RefscriptDir}/AutoProcess/mRNA_lncRNA_auto/mRNA_lncRNA_auto.pl run -c {options.output}/config"
        with open(options.output+"/"+projectID+".Ref_auto.sh","w") as fi:
            fi.write(Ref_pipline_command)
        auto_quick_bsub=f'Quick_Sbatch.pl -i {options.output}/{projectID}.Ref_auto.sh -p Batch2  -n 2 -o {options.output}/LOG'
        print(auto_quick_bsub)
        os.system(auto_quick_bsub)
        if os.path.exists(f'{options.output}/report'):
            os.system(f'sh {scriptDir}/add_company_info.sh  {options.json}  {options.output}')
            if projectInfo["project"]["cloud_analysis"] =="yes":
                os.system(f"python3 {scriptDir}/auto_cloud_analysis.py -d {options.output} -p {projectID}  -n {refCfg[0]} -o {options.output} -j {options.json}")            
            if os.path.exists(f'{options.output}/venn_list'):
                os.system(f'sh {scriptDir}/venn.ready.sh {options.output}')
            os.system(f'touch {options.output}/finish')
            #os.system("user=`whoami`; cat {}/config/raw_fastq_raw.txt |cut -f3,4 |sed 's/\\t/\\n/' >> /PERSONALBIO/work/datamanage/Datum/transcriptome/okdir/$user/prjdone.ok".format(options.output) )
    else:
        print("This genome is not available, please check")
        sys.exit(1)


