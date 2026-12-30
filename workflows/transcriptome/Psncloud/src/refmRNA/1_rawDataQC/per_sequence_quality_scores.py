from sys import argv
import re
import pandas as pd
import json

file = argv[1]
Path = argv[2]
raw_fastq = pd.read_table(file, header=None)
sample_list = raw_fastq[0]
data_dict={}
data_dict['plot_data']={}
for sample in sample_list[1:]:
    sample_file = Path + "/" + sample + "_Per_sequence_quality_scores"
    df = pd.read_table(sample_file, header=None)
    Quality = df[0]
    Count = df[1]
    
    data_dict['plot_data'][sample]={
        "data":Count.tolist(),
        "categories":Quality.tolist()
    }


with open(argv[3], "w") as result_json:
        result_json.write(json.dumps(data_dict,indent=2))