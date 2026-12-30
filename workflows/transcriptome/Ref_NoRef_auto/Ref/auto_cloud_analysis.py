import argparse
import os
import re
import sys
import json

def check_cloud_result(file):
    with open(file,'r') as fi:
        for line in fi.readlines():
            if line.strip().startswith("fileName"):
                pass
            else:
                lines=line.strip().split("\t")
                if re.search(r'5.4_heatmap/origin@heatmap.png',lines[0]) or re.search(r'venn',lines[0]):
                    pass
                else:
                    print("Plead check the cloud analysis result!!!!")
                    sys.exit(1)
                
        
        
cloud_script_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/Psncloud/"

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-d', "--result_dir",action='store',dest='result_dir',default = './',
                        help='Result Dir')
    parser.add_argument('-p', "--projectID",action='store',dest='projectID',
                        help='projectID')
    parser.add_argument('-n', "--species_name",action='store',dest='species_name',
                        help='species name')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './',
                        help='output dir')
    parser.add_argument('-j', "--json",action='store',dest='json',default = './',
                        help='json')
    args = parser.parse_args()
    if not args.result_dir or not args.projectID or not args.species_name or not  args.json:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    outdir=args.outdir
    
    cmd1=f'perl {cloud_script_dir}/LocalResultToPsnclout.pl --input {args.result_dir} --tag refmRNA --projectID {args.projectID} --output {args.outdir}/cloud'
    os.system(cmd1)
    check_cloud_result(f'{outdir}/cloud/input/uploadFile.notExist')
    if os.path.exists(f'{outdir}/cloud'):
        # os.system(f"sed -i 's/algae/{args.species_name}/ {outdir}/cloud/input/parameter.txt")
        #重写parameter.txt
        f=open(args.json,"r",encoding='utf-8') 
        projectInfo = json.load(f)
        f.close()
        with open(f'{outdir}/cloud/input/parameter.txt','w') as fw:
            sample_number=len(projectInfo["sample"])
            #随机抽取一个样本
            sample=list(projectInfo["sample"].keys())[0]
            sequencePlatform=projectInfo["sample"][sample]["sequencePlatform"]
            libraryType=projectInfo["sample"][sample]["libraryType"]
            projectInfo
            fw.write(f"测序平台\t{sequencePlatform}\n")
            fw.write(f"物种名称\t{args.species_name}\n")
            fw.write(f"样品数目\t{sample_number}\n")
            fw.write(f"文库类型\t{libraryType}\n")
            fw.write(f"流程版本\tV1\n")
        os.system(f'cd {outdir}/cloud/ && tar -zcf  {outdir}/cloud/{args.projectID}.tar.gz input report results_origin')
    else:
        print("Please check your file ")
