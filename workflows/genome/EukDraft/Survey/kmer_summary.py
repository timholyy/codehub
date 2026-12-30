import os
from sys import argv
import re

if len(argv) > 1 :
    samples=[argv[1]]
#sys.argv[1]

for sample in samples:
    info={}
    with open(f"../2_HQData/{sample}.summary","r") as f:
        lines=f.readlines()
        info['data']=int(lines[1].split("\t")[2])
    with open(f"summary.txt","r") as f:
        for line in f.readlines():
            data=re.findall(r'[\d,\.]+',line)
            if line.startswith("k ="):
                info["kmer"]=int(data[0])
            if line.startswith("Heterozygosity"):
                info["Heterozygosity"]=round(float(data[1]),2)
            if line.startswith("Genome Haploid Length"):
                info["GenomeSize"]=int(data[1].replace(",",""))
            if line.startswith("Genome Repeat Length"):
                info["Repeat"]=int(data[1].replace(",",""))
            if line.startswith("Genome Unique Length"):
                info["Unique"]=int(data[1].replace(",",""))
    kmerDepth=kmerCount=0
    with open(f"19_kmer.histo","r") as f:
        for line in f.readlines():
            depth,count=[int(x) for x in line.strip().split(" ")[0:2]]
            if depth < 10 :
                continue
            if kmerCount < count:
                kmerDepth=depth
                kmerCount=count

    kmer=info['kmer']
    heter=round(info["Heterozygosity"],2)
    genome=round(info["GenomeSize"]/1000000,2)
    repeat=round(info["Repeat"]*100/info["GenomeSize"],2)
    used=round(info['data']/1000000000,2)
    cheng=round(info['data']/info['GenomeSize'])
    table=f"""property	Value
K-mer	{kmer}
K-mer depth	{kmerDepth}
Heterozygosity(%)	{heter}%
Genome size(Mb)	{genome}
Repetitive fraction(%)	{repeat}%
Used bases (G)	{used}
X	{cheng}"""
    with open(f"kmer_summary.xls","w") as f:
        f.write(table)

