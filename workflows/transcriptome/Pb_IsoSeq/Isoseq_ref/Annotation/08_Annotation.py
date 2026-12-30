import json
import optparse  
import os
import glob
import sys
import time


scriptDir=os.path.dirname(os.path.realpath(__file__))
NoRefscriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/noref_pipline/New_pipeline/"

    
if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-s','--species',  
                    action='store',dest='species',  
                    help='species info')
    parser.add_option('-p','--project',  
                    action='store',dest='project',  
                    help='project info') 
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')  
    
 
    options,args=parser.parse_args()  
    if not options.species:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)   
    projectID=options.project
    #写config.txt
    config_file=open(options.output+"/"+projectID+"_config.txt","w")
    config_file_head=f"""iterm_ID,{projectID}
#Annotation information
species,{options.species}
#sample information
"""
    config_file.write(config_file_head)
    config_file_tail="""
#Analysis pipline
Assembly,trinity,no

Annotation,nr,yes
Annotation,eggnog_mapper2go,yes
Annotation,KEGG,yes
Annotation,eggNOG,yes
Annotation,swissprot,yes
Annotation,Pfam,yes
Annotation,merge_stat,yes

Expression,rsem,no
Expression,fpkm,no
Expression,DESeq,no
Expression,enrichment,no
Expression,heatmap,no

Structure,ORF,yes
Structure,SSR,no
Structure,SNP,no

MapQC,PCA,no
MapQC,coverage,no
MapQC,density,no
MapQC,saturation,no
MapQC,correlation,no
"""
    config_file.write(config_file_tail)
    config_file.close()
    
    #无参主流程分析
    NoRef_pipline_command="perl {0}/RNASeq_Denovo_Main_v9_slurm.pl -cfg {1}/{2}_config.txt -o {1}".format(NoRefscriptDir,options.output,projectID)
    with open(options.output+"/"+projectID+".NoRef_auto.sh","w") as fi:
        fi.write(NoRef_pipline_command)
    os.system(NoRef_pipline_command)

    
    
