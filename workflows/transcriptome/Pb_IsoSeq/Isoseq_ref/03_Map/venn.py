import os
from collections import defaultdict
import sys

input_dir=sys.argv[1]
outdir=sys.argv[2]

scriptDir=os.path.dirname(os.path.realpath(__file__))

with open(input_dir+"/all_samples.chained_ids.txt","r") as fi:
    sample_merge=defaultdict(dict)
    for line in fi.readlines():
        if line.strip().startswith("superPBID"):
            head=line.strip().split("\t")
            sample_num=len(head)-1
        else:
            lines=line.strip().split()
            for sample in head[1:]:
                sample_index=head.index(sample)
                if lines[sample_index]=="NA":
                    pass
                else:
                    sample_merge[sample][lines[sample_index]]=1
    for sample in head[1:]:
        with open(outdir+"/"+sample,"w") as  sample_file:
            for k in sample_merge[sample]:
                sample_file.write(k+"\n")
all_sample="  ".join(head[1:])
venn_plot=f'Rscript {scriptDir}/venn_list.r {all_sample} {outdir}'
os.system(venn_plot)
