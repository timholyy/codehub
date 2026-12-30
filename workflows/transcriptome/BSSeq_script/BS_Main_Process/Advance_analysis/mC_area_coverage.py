import argparse
import sys
import os
import glob
import re
import json
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))

def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)

    
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-c', "--cx",action='store',dest='cx',
                        help='sort_cx file convert bed file')
    parser.add_argument('-b', "--bed",action='store',dest='bed',
                        help='area bed file ')
    parser.add_argument('-p', "--prefix",action='store',dest='prefix',
                        help='Output file prefix ')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './',
                        help='output dir')
    args = parser.parse_args()
    if not args.cx or not args.bed or not  args.prefix :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)

    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    mc_total,mc_coverage_total,mc_CG_coverage,mc_CHG_coverage,mc_CHH_coverage=0,0,0,0,0
    CG_coverage,CHG_coverage,CHH_coverage=0,0,0
    CG,CHH,CHG=0,0,0
    CG_coverage_level,CHG_coverage_level,CHH_coverage_level=0,0,0
    mc_CG_coverage_level,mc_CHG_coverage_level,mc_CHH_coverage_level=0,0,0
    
    area=os.path.basename(args.bed).split(".")[0]
    #os.system(f"bedtools intersect -a {args.cx} -b {args.bed} -wb |awk 'BEGIN{FS=OFS="\t"}{if($1"\t"$2"\t"$3 != sum){sum=$1"\t"$2"\t"$3;print $0}}' > {outdir}/{args.prefix}_{area}.bed")
    os.system(f"sh {scriptDir}/intersect_sh.sh {args.cx} {args.bed} {args.prefix} {outdir} {area}")
    with open(f'{outdir}/{args.prefix}_{area}.bed','r') as fi:
        for line in fi:
            lines=line.strip().split("\t")
            c_type=lines[6]
            methy_cover=int(lines[4])
            no_methy_cover=int(lines[5])
            mc_total+=1
            if methy_cover+no_methy_cover >0 :
                mc_coverage_total+=1
                if c_type == "CG":
                    CG_coverage+=1
                    CG_coverage_level+=methy_cover+no_methy_cover
                    if methy_cover != 0:
                        mc_CG_coverage+=1
                        mc_CG_coverage_level+=methy_cover
                elif c_type == "CHH":
                    CHH_coverage+=1
                    CHH_coverage_level+=methy_cover+no_methy_cover
                    if methy_cover != 0:
                        mc_CHH_coverage+=1
                        mc_CHH_coverage_level+=methy_cover
                elif c_type == "CHG":
                    CHG_coverage+=1
                    CHG_coverage_level+=methy_cover+no_methy_cover
                    if methy_cover != 0:
                        mc_CHG_coverage+=1
                        mc_CHG_coverage_level+=methy_cover
            if c_type == "CHH":
                CHH+=1
            if c_type == "CG":
                CG+=1
            if c_type == "CHG":
                CHG+=1
    head="Sample\tarea\tC\tcoverage_C\tCG\tCHH\tCHG\tcoverage_CG\tcoverage_CHH\tcoverage_CHG\tmethy_cover_CG\tmethy_cover_CHH\tmethy_cover_CHG\tcoverage_C_proportion\tcoverage_CG_proportion\tcoverage_CHH_proportion\tcoverage_CHG_proportion\n"
    with open(f"{outdir}/{args.prefix}_{area}_coverage.txt","w") as fw:
        c_coverage_proportion=round(mc_coverage_total/mc_total*100,2)
        CG_coverage_proportion=round(CG_coverage/CG*100,2)
        CHH_coverage_proportion=round(CHH_coverage/CHH*100,2)
        CHG_coverage_proportion=round(CHG_coverage/CHG*100,2)
        out="\t".join([str(i) for i in [args.prefix,area,mc_total,mc_coverage_total,CG,CHH,CHG,CG_coverage,CHH_coverage,CHG_coverage,mc_CG_coverage,mc_CHH_coverage,mc_CHG_coverage,c_coverage_proportion,CG_coverage_proportion,CHH_coverage_proportion,CHG_coverage_proportion]])
        fw.write(head)
        fw.write(out+"\n")
    with open(f"{outdir}/{args.prefix}_{area}_level.txt","w") as fw_level:
        CG_level_proportion=round(mc_CG_coverage_level/CG_coverage_level*100,2)
        CHG_level_proportion=round(mc_CHG_coverage_level/CHG_coverage_level*100,2)
        CHH_level_proportion=round(mc_CHH_coverage_level/CHH_coverage_level*100,2)
        C_level_proportion=round((mc_CG_coverage_level+mc_CHG_coverage_level+mc_CHH_coverage_level)/(CG_coverage_level+CHG_coverage_level+CHH_coverage_level)*100,2)
        fw_level.write("Sample\tarea\tmc_CG_coverage_level\tmc_CHG_coverage_level\tmc_CHH_coverage_level\tCG_level_proportion\tCHG_level_proportion\tCHH_level_proportion\tC_level_proportion\n")
        fw_level.write("\t".join([str(i) for i in [args.prefix,area,mc_CG_coverage_level,mc_CHG_coverage_level,mc_CHH_coverage_level,CG_level_proportion,CHG_level_proportion,CHH_level_proportion,C_level_proportion]])+"\n")
        
        
        
        
        


