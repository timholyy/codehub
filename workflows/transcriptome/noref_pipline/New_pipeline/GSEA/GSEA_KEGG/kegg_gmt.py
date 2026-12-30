import argparse
import os
import re
import sys
import json
from collections import defaultdict

scriptDir=os.path.dirname(os.path.realpath(__file__))
kegg_db="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Enrichment/Gene_enrichment/PathwayDB/ko"
kegg_script_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/Enrichment/Gene_enrichment/"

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
        if re.search(r"kegg|ko",head_info,re.I):
            kegg_col=head.index(head_info)
            break
    print(f'{name_col}\t{kegg_col}')
    if 'name_col' not in locals ().keys() or  'kegg_col' not in locals ().keys():
        print("Please check if there is anything wrong with the file you entered")
        sys.exit(1)   
    kegg_bg=open(f"{outdir}/kegg_ann","w")
    gene_list=open(f"{outdir}/gene_list","w")
    for line in annotation:
        lines=line.strip().split("\t")
        if re.search(r'K\d+',lines[kegg_col]):
            if lines[kegg_col] != "-":
                kegg_bg.write(f'{lines[name_col]}\t{lines[kegg_col]}\n')
                gene_list.write(f'{lines[name_col]}\n')
    kegg_bg.close()
    gene_list.close()
    annotation.close()
    cmd=f'perl {scriptDir}/kegg_enrich.pl -bg {outdir}/kegg_ann -l {outdir}/gene_list -o {outdir} -org {args.org} -k_db {kegg_db}'
    sig=os.system(cmd)
    if sig == 0:
        kegg_gmt=open(f'{outdir}/{args.org}_kegg.gmt','w')
        with open(f"{outdir}/kegg_step1",'r') as fi:
            for line in fi:
                if line.strip().startswith("pathwayID"):
                    continue
                else:
                    lines=line.strip().split("\t")
                    pathway=lines[1]
                    pathwayID=lines[0]
                    gene_list=lines[8]
                    out=pathway+ " ("+pathwayID+") "+"\t"+pathway+ " ("+pathwayID+") "+"\t"+"\t".join(gene_list.split(";"))+"\n"
                    kegg_gmt.write(out)
    else:
        print("Please check if there is anything wrong with the kegg_step1 file")
        sys.exit(1)
