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
    parser.add_argument( "--item_type",action='store',dest='item_type',default = 'Ref',
                        help='item type ,please input Ref|NoRef ')
    parser.add_argument( "--fpkm",action='store',dest='fpkm',
                        help='fpkm file  ')
    parser.add_argument( "--group",action='store',dest='group',
                        help='group file | 组名\t样本名 ')
    parser.add_argument( "--contrast",action='store',dest='contrast',
                        help='contrast file | 比较组1\t比较组2 ')
    args = parser.parse_args()
    if not args.annotation or  not  args.org or not args.fpkm or not args.group or not args.contrast:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    outdir=os.path.realpath(args.outdir)
    make_dir(outdir)
    make_dir(f'{outdir}/GO_tmp' )
    make_dir(f'{outdir}/KEGG_tmp')
    
    annotation=args.annotation
    #准备go_gmt,kegg_gmt文件
    if args.item_type == "Ref":
        if args.use_genename:
            go_gmt_cmd=f'python3 {scriptDir}/GSEA_GO/go_gmt.py -A {annotation} -o {outdir}/GO_tmp -org {args.org} --use_genename '
            kegg_gmt=f'python3 {scriptDir}/GSEA_KEGG/kegg_gmt.py -A {annotation} -o {outdir}/KEGG_tmp -org {args.org} --use_genename'
        else :
            go_gmt_cmd=f'python3 {scriptDir}/GSEA_GO/go_gmt.py -A {annotation} -o {outdir}/GO_tmp -org {args.org} '
            kegg_gmt=f'python3 {scriptDir}/GSEA_KEGG/kegg_gmt.py -A {annotation} -o {outdir}/KEGG_tmp -org {args.org}'
    elif args.item_type == "NoRef":
        go_gmt_cmd=f'python3 {scriptDir}/GSEA_GO/go_gmt.py -A {annotation} -o {outdir}/GO_tmp -org {args.org} '
        kegg_gmt=f'python3 {scriptDir}/GSEA_KEGG/kegg_gmt.py -A {annotation} -o {outdir}/KEGG_tmp -org {args.org}'
    else:
        print("Please enter the correct project type, for example, Ref or NoRef")
        sys.exit(1)
    print(kegg_gmt)
    print(go_gmt_cmd)

    os.system(kegg_gmt)
    os.system(go_gmt_cmd)
    
    make_dir(f'{outdir}/SH')
    make_dir(f'{outdir}/LOG')
    make_dir(f'{outdir}/GO')
    make_dir(f'{outdir}/KEGG')
    if not os.path.exists(f"{outdir}/GO_tmp/{args.org}_go.gmt") or not os.path.exists(f"{outdir}/KEGG_tmp/{args.org}_kegg.gmt"):
        print("gmt file Error!!!!!!!!!")
        sys.exit(1)
    
    with open(args.contrast,'r') as contrast_file:
        GSEA_main_sh=open(f"{outdir}/SH/main_GSEA.sh","w")
        GSEA_prepare_sh=open(f"{outdir}/SH/GSEA_prepare.sh","w")
        GSEA_prepare_sh.write(f'''annotation=$1
fpkm=$2
mrna_group=$3
out_dir=$4
org=$5

''')
        if args.item_type == "Ref":
            if args.use_genename:
                GSEA_prepare_sh.write('''
awk 'BEGIN{FS=OFS="\\t"}NR==FNR{a[$1]=$7;next}{if($1 in a) $1=a[$1];print $1,$0}' ${annotation} ${fpkm} |grep -vP "^-\\t" |sed 's/Gene_ID\\tGene_ID/NAME\\tDESCRIPTION/' |csvtk -t uniq -f1 > ${out_dir}/fpkm.txt
sh /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/DE/GSEA/cls.sh  ${mrna_group}  ${fpkm} > ${out_dir}/group.cls
                                ''')
            else:
                GSEA_prepare_sh.write('''
less ${fpkm}| awk 'BEGIN{FS=OFS="\\t"}{print $1,$0}'|sed 's/Gene_ID\\tGene_ID/NAME\\tDESCRIPTION/' |csvtk -t uniq -f1 > ${out_dir}/fpkm.txt
sh /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/DE/GSEA/cls.sh  ${mrna_group}  ${fpkm} > ${out_dir}/group.cls
                                ''')
        else:
            GSEA_prepare_sh.write('''
less ${fpkm}| awk 'BEGIN{FS=OFS="\\t"}{print $1,$0}' |sed 's/ID\\tID/NAME\\tDESCRIPTION/' |csvtk -t uniq -f1 > ${out_dir}/fpkm.txt
sh /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/DE/GSEA/cls.sh  ${mrna_group}  ${fpkm} > ${out_dir}/group.cls
                            ''')
        
        for line in contrast_file:
            lines=line.strip().split("\t")
            control=lines[0]
            treat=lines[1]
            GSEA_main_sh.write(f'sh {outdir}/SH/{control}_vs_{treat}_GSEA.sh  {annotation} {args.fpkm} {args.group} {outdir} {args.org}\n')
            GSEA_script=open(f"{outdir}/SH/{control}_vs_{treat}_GSEA.sh","w")
            GSEA_sh1=f'''export JAVA_HOME="/PERSONALBIO/work/transcriptome/t00/software/biosoftware/GSEA_Linux_4.1.0/jdk-11";     
export JAVA_BIN="$JAVA_HOME/bin";  
export JAVA_LIB="$JAVA_HOME/lib";
export CLASSPATH="$JAVA_LIB/";  
export PATH=$JAVA_BIN:$PATH;


annotation=$1
fpkm=$2
mrna_group=$3
out_dir=$4
org=$5


'''
            GSEA_script.write(GSEA_sh1)
            GSEA_script.write('''
res_file=${out_dir}/fpkm.txt
cls_file=${out_dir}/group.cls
                                ''')
            GSEA_script.write(f'\nctrl={control}\ncase={treat}\n')
            GSEA_script.write('''
mkdir ${out_dir}/KEGG/${ctrl}_vs_${case}
mkdir ${out_dir}/GO/${ctrl}_vs_${case}

/PERSONALBIO/work/transcriptome/t00/software/biosoftware/GSEA_Linux_4.1.0/gsea-cli.sh gsea -res ${res_file} -cls ${cls_file}#${case}_versus_${ctrl} -gmx ${out_dir}/KEGG_tmp/${org}_kegg.gmt  -collapse No_Collapse -mode Max_probe -norm meandiv -nperm 1000 -permute gene_set -rnd_type no_balance -scoring_scheme weighted -rpt_label my_analysis -metric Signal2Noise -sort real -order descending -create_gcts false -create_svgs false -include_only_symbols true -make_sets true -median false -num 100 -plot_top_x 20 -rnd_seed timestamp -save_rnd_lists false -set_max 500 -set_min 15 -zip_report false -out ${out_dir}/KEGG//${ctrl}_vs_${case}
/PERSONALBIO/work/transcriptome/t00/software/biosoftware/GSEA_Linux_4.1.0/gsea-cli.sh gsea -res ${res_file} -cls ${cls_file}#${case}_versus_${ctrl} -gmx ${out_dir}/GO_tmp/${org}_go.gmt -collapse No_Collapse -mode Max_probe -norm meandiv -nperm 1000 -permute gene_set -rnd_type no_balance -scoring_scheme weighted -rpt_label my_analysis -metric Signal2Noise -sort real -order descending -create_gcts false -create_svgs false -include_only_symbols true -make_sets true -median false -num 100 -plot_top_x 20 -rnd_seed timestamp -save_rnd_lists false -set_max 800 -set_min 15 -zip_report false -out ${out_dir}/GO/${ctrl}_vs_${case}

rm -f ${out_dir}/GO/${ctrl}_vs_${case}/*/edb/gene_sets.gmt
rm -f ${out_dir}/KEGG/${ctrl}_vs_${case}/*/edb/gene_sets.gmt
                              ''')
            GSEA_script.close()
        GSEA_main_sh.close()
        GSEA_prepare_sh.close()
    os.system(f'sh {outdir}/SH/GSEA_prepare.sh  {annotation} {args.fpkm} {args.group} {outdir} {args.org}')
    os.system(f'Quick_Sbatch.pl -i {outdir}/SH/main_GSEA.sh  -n 2 -m 30G -J GSEA -o {outdir}/LOG/ ')
    
    
    
    


