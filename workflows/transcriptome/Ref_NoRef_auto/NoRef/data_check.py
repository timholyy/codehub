import argparse
import os
import re
import sys
import json
from collections import defaultdict


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='auto cloud analysis .')
    parser.add_argument('-r', "--raw_fastq",action='store',dest='raw_fastq',
                        help='Result Dir')
    parser.add_argument('-o', "--outdir",action='store',dest='outdir',default = './',
                        help='output dir')
    parser.add_argument('-j', "--json",action='store',dest='json',
                        help='json')
    parser.add_argument("--sample_info",action='store',dest='sample_info',
                        help='json')
    args = parser.parse_args()
    if not args.raw_fastq or  not  args.json or not args.sample_info:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    
    raw=defaultdict()
    with open(args.sample_info,'r') as fii:
        sample_info_raw=json.load(fii)
        sample_info={value:key for key,value in sample_info_raw.items()}
    with open(f"{args.raw_fastq}",'r') as fi:
        for line in fi.readlines():
            lines=line.strip().split("\t")
            sample=str(lines[0])
            R1=lines[2]
            R2=lines[3]
            R1_size=os.path.getsize(R1)
            R2_size=os.path.getsize(R2)
            if R1_size==0 or R2_size==0:
                os.system(f'touch {args.outdir}/rawfastq_error')
                print(f'Some files in this {sample} are empty files')
                sys.exit(1)
            if sample in raw:
                raw[sample]+=R1_size
                raw[sample]+=R2_size
            else:
                raw[sample]=R1_size
                raw[sample]+=R2_size
    with open(f"{args.json}",'r') as json_file:
        project_info=json.load(json_file)
        raw2={}
        raw3={}
        for sample in project_info["sample"]:
            #最近实验室上面给的数字很多错的
            sequencedData2=project_info["sample"][sample]["sequencedData"]
            sequencedData=project_info["sample"][sample]["exceptData"]
            raw2[sample_info[sample]]=sequencedData
            raw3[sample_info[sample]]=sequencedData2
    if len(raw) != len(raw2):
        os.system(f'touch {args.outdir}/rawfastq_error')
        print('Please check Sample Number!!!!')
        sys.exit(1)
    for sample in raw:
        #按照最低压缩比30%来检查
        if (float(raw2[sample])*1e9) * 0.15 > raw[sample]:
            os.system(f'touch {args.outdir}/rawfastq_error')
            print(f'{sample} Insufficient data')
            sys.exit(1)
        if (float(raw3[sample])*1e9) * 0.6 < raw[sample]:
            os.system(f'touch {args.outdir}/rawfastq_error')
            print(f'{sample} Huge data')
            sys.exit(1)
        else:
            print(f"{sample}  reliminary data check cleared, please continue…………………………")
        # print(f'{sample}\t{raw[sample]}\t{raw2[sample]}\t{prop}')
