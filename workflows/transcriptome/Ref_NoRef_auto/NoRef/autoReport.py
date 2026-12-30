import optparse  
import os
import sys
import glob


def check_result(output):
    if not os.path.exists(output+"/02_Annotation/Annotation.result.xls"):
        print("cant find Annotaion result in input directory "+output+"/02_Annotation/Annotation.result.xls")
        sys.exit(1)
    if not os.path.exists(output+"/01_Assembly/Unigene.fa"):
        print("cant find Assembly result in input directory "+output+"/01_Assembly/Unigene.fa")
        sys.exit(1)
    if not os.path.exists(output+"/03_Expression/Expression.xls"):
        print("cant find Expression result in input directory "+output+"/03_Expression/Expression.xls")
        sys.exit(1)
    if not os.path.exists(output+"/04_DEG/DEG_stat.xls"):
        print("cant find DESEQ result in input directory "+output+"/04_DEG/DEG_stat.xls")
        sys.exit(1) 
    if not os.path.exists(output+"/07_Structure/SNP/snp.xls") or not os.path.exists(output+"/07_Structure/SNP/variants.vcf") or not os.path.exists(output+"/07_Structure/SNP/result.stat.txt"):
        print("cant find Structure result in input directory "+output+"/02_Annotation/Annotation.result.xls")
        sys.exit(1)
    if not os.path.exists(output+"/08_Heatmap/all.heatmap.txt"):
        print("cant find Heatmap result in input directory "+output+"/02_Annotation/Annotation.result.xls")
        sys.exit(1)
    if not os.path.exists(output+"/09_TFs/TF.detail.xls"):
        print("cant find TF result in input directory "+output+"/02_Annotation/Annotation.result.xls")
        sys.exit(1)
    if not os.path.exists(output+"/10_PPI/PPI.txt"):
        print("cant find PPI result in input directory "+output+"/02_Annotation/Annotation.result.xls")
        sys.exit(1)

def prepare_variable_cfg(config_file,output):
    report_variable="""[variable]
FastQC_dir=Filter/FastQC
Heatmap_dir=08_Heatmap
PCA_dir=06_MapQC/PCA
TF_dir=09_TFs
FilterSummary_dir=Filter/Clean_cutData
Annotation_dir=02_Annotation
Density_dir=06_MapQC/Density
Expression_dir=03_Expression
ORF_dir=07_Structure/ORF
Assembly_dir=01_Assembly
Enrichment_dir=05_Enrichment
diff_TF=11_diffTF
tmpdir=Tables
SNP_dir=07_Structure/SNP
PPI_dir=10_PPI
GeneBodyCoverage_dir=06_MapQC/Coverage
SSR_dir=07_Structure/SSR
DESeq_dir=04_DEG
Correlation_dir=06_MapQC/Correlation
Saturation_dir=06_MapQC/Saturation

[array]
"""
    allsample=[]
    allcontrast=[]
    with open(config_file,"r") as fi:
        for line in fi.readlines():
            if line.strip().startswith("fastq"):
                sample=line.strip().split(",")[1]
                allsample.append(sample)
            elif line.strip().startswith("contract"):
                contrast="_vs_".join(line.strip().split(",")[1:])
                allcontrast.append(contrast)
            else:
                pass
    

    var=open(output+"/Tables/RNASeq_noref_variable_cfg.ini","w",encoding='utf-8') 
    var.write(report_variable)
    var.write("de_pairs="+",".join(allcontrast)+"\n")
    var.write("RNASeq_samples="+",".join(allsample)+"\n")
    var.close()


if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-c','--config',  
                    action='store',dest='config',  
                    help='project config file')    
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
    options,args=parser.parse_args()  
    if not options.config:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    
    check_result(options.output)
    if not os.path.exists(options.output+"/Tables/RNASeq_noref_variable_cfg.ini"):
        prepare_variable_cfg(options.config,options.output)
    
    report_command=f' perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/report/conventional_report/conventional_report.pl \
  -v {options.output}/Tables/RNASeq_noref_variable_cfg.ini -type  noref -o {options.output}/report'
    os.system(report_command)

