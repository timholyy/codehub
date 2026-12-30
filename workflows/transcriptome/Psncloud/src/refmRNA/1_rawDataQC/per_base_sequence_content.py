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
data_dict['plot_data']['line']={}
for sample in sample_list[1:]:
    sample_file = Path + "/" + sample + "_Per_base_sequence_content"
    df = pd.read_table(sample_file, header=None)
    G = df[1]
    A = df[2]
    T = df[3]
    C = df[4]
    
    dict_G={
        "name":"G",
        "data":G.tolist()
    }
    dict_A={
        "name":"A",
        "data":A.tolist()
    }
    dict_T={
        "name":"T",
        "data":T.tolist()
    }
    dict_C={
        "name":"C",
        "data":C.tolist()
    }
    data_dict['plot_data']['line'][sample]=[dict_G,dict_A,dict_T,dict_C]

data_dict['plot_data']['categories']=["1","2","3","4","5","6","7","8","9","10-14","15-19","20-24","25-29","30-34","35-39","40-44","45-49","50-54","55-59","60-64","65-69","70-74","75-79","80-84","85-89","90-94","95-99","100-104","105-109","110-114","115-119","120-124","125-129","130-134","135-139","140-144","145-149","150","151","152","153","154","155","156","157","158","159","160-164","165-169","170-174","175-179","180-184","185-189","190-194","195-199","200-204","205-209","210-214","215-219","220-224","225-229","230-234","235-239","240-244","245-249","250-254","255-259","260-264","265-269","270-274","275-279","280-284","285-289","290-294","295-299","300"]


with open(argv[3], "w") as result_json:
        result_json.write(json.dumps(data_dict,indent=2))
    
