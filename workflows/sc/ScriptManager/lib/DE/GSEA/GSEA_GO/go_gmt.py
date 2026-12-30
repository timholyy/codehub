import argparse
import os
import re
import sys
import json
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))
def make_dir(dir):
    if not os.path.exists(dir):
        dir=os.path.expanduser(dir)
        os.makedirs(dir)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-A', "--annotation",action='store',dest='annotation',
                        help='Result Dir')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './',
                        help='output dir')
    parser.add_argument( '-org',"--org",action='store',dest='org',
                        help='org ')
    parser.add_argument( "--use_genename",action='store_true',dest='use_genename',
                        help='The default is Geneid,add parameters, use_geneName  ')
    args = parser.parse_args()
    if not args.annotation or  not  args.org:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    
    annotation=open(args.annotation,'r')
    head=annotation.readline().strip().split("\t")
    if args.use_genename:
        for head_info in head:
            if re.search(r"name",head_info,re.I):
                name_col=head.index(head_info)
                break
    else:
        for head_info in head:
            if re.search(r"id",head_info,re.I):
                name_col=head.index(head_info)
                break
    for head_info in head:
        if re.search(r"GO",head_info):
            go_col=head.index(head_info)
            break
    if 'name_col' not in locals ().keys() or  'go_col' not in locals ().keys():
        print("Please check if there is anything wrong with the file you entered")
        sys.exit(1)
    go_bg=open(f"{outdir}/GO.anno",'w')
    go_dict={}
    for line in annotation:
        lines=line.strip().split("\t")
        if re.search(r'GO:\d{7}',lines[go_col]):
            if lines[name_col] != "-" or lines[name_col] !="":
                if lines[name_col] not in go_dict:
                    go_dict[lines[name_col]] = lines[go_col]
                    go_info=lines[go_col].replace(";", ",")
                    go_bg.write(f'{lines[name_col]}\t{go_info}\n')
    go_bg.close()
    
    go_get_gene_cmd=f"Rscript {scriptDir}/GO_ann.r {outdir}/GO.anno {outdir}"
    sign=os.system(go_get_gene_cmd)
    if sign == 0 :
        go_gmt=open(f'{outdir}/{args.org}_go.gmt','w')
        with open(f"{outdir}/topGO_GenTable.tsv",'r') as fi:
            for line in fi:
                if line.strip().startswith("Category"):
                    continue
                else:
                    lines=line.strip().split("\t")
                    go_id=lines[1].replace(":", "_")
                    term=lines[2].replace("/"," ")
                    gene_list=lines[7]
                    
                    out=term+ " ("+go_id+") "+"\t"+term+ " ("+go_id+") "+"\t"+"\t".join(gene_list.split(";"))+"\n"
                    go_gmt.write(out)
    else:
        print("Please check if there is anything wrong with the go_step1 file")
        sys.exit(1)
