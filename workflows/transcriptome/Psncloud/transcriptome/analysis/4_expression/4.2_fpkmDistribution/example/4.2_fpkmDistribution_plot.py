import json
from collections import *
from  sys import argv 

def fun_allread(expression_rangecount):
    fi= open(expression_rangecount,'r')
    global all_read
    all_read=0
    for line  in fi:
        if line.strip().startswith("Type"):
            continue
        else:
            all_read+=int(line.strip().split("\t")[1])
    fi.close()

def main(expression_rangecount,outputdir):
    fpkm_dis={}
    fpkm_dis["table_data"]=[]
    fpkm_dis["plot_data"]={}
    fun_allread(expression_rangecount)
    fi= open(expression_rangecount,'r')
    for line in fi:
        if line.strip().startswith("Type"):
            all_sample=line.strip().split("\t")
            fpkm_dis["table_data"].append(all_sample)
        else:
            lines = line.strip().split("\t")
            fpkm_type=lines[0]
            fpkm_dis["table_data"].append(lines)
            for sample_index,sample in enumerate(all_sample[1:], start=1):
                sample_type_percent=str(round(float(lines[sample_index])/all_read*100,2)) +"%"
                if sample in fpkm_dis["plot_data"].keys():
                    if fpkm_type in fpkm_dis["plot_data"][sample].keys():
                        fpkm_dis["plot_data"][sample][fpkm_type]["num"]=int(lines[sample_index])
                        fpkm_dis["plot_data"][sample][fpkm_type]["percent"]= sample_type_percent
                    else:
                        fpkm_dis["plot_data"][sample][fpkm_type]=defaultdict()
                        fpkm_dis["plot_data"][sample][fpkm_type]["num"]=int(lines[sample_index])
                        fpkm_dis["plot_data"][sample][fpkm_type]["percent"]=sample_type_percent
                else:
                    fpkm_dis["plot_data"][sample]=defaultdict()
    data_json=outputdir +"data.json"
    with open(data_json, "w") as result_json:
        result_json.write(json.dumps(fpkm_dis,indent=2,sort_keys=True ))

if  __name__ == '__main__':
     # load config
    conf = json.load(open(argv[1]))
    expression_rangecount=conf["input"]
    outputdir=conf["output"]
    main(expression_rangecount,outputdir)

