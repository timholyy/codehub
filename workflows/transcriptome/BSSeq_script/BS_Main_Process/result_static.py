
import argparse
import sys
import os
import glob
import re
import json
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))
BS_scriptDir="/PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/"

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-r', "--resultdir",action='store',dest='resultdir',
                        help='BS resultdir ')
    args = parser.parse_args()
    if not args.resultdir :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)

    outdir=os.path.realpath(args.resultdir)
    #转化效率统计
    os.system(f"perl {BS_scriptDir}/BS_conversion/BS_conversion_rate.pl -i {outdir}/01_RawData  -o {outdir}/01_RawData/bs_conversion_rate.xls")
    #比对情况统计
    os.system(f"perl {BS_scriptDir}/bismark_map_stat.pl -map_dir {outdir}/02_Map/Map -deduplicate_dir {outdir}/02_Map/Deduplicate/ -o  {outdir}/02_Map/bismark.stat.xls")
    os.system(f"perl {scriptDir}/bismark_statistic.pl -i {outdir}/02_Map/Map/ -o {outdir}/02_Map/Map/")
    
    #genomeRegion_plot
    os.system(f"perl /PERSONALBIO/work/transcriptome/t00/software/pipline/BSSeq_script/genomeRegion/genomeRegion_plot.pl -i {outdir}/04_Sample_methylation_analysis/area -o {outdir}/04_Sample_methylation_analysis/area")
    #genome Coverage Rate
    os.system(f"perl {scriptDir}/summary_coverage.pl -i {outdir}/02_Map/Coverage/genome -o {outdir}/02_Map/Coverage/genome/coverage.statistic.txt ")

