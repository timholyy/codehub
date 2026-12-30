from sys import argv

import re
import json

genebody = {}

for file in argv[2:]:

    with open(file, "r") as fin:
        line = fin.readline()
        research_obj = re.search('(.*)\s<-\sc\((.*)\)',line)
        sample = research_obj.group(1)
        data = research_obj.group(2)
        data = data.split(',')
        data = [float(i) for i in data]
        genebody[sample] = data


with open(argv[1], "w") as genebody_json:
    genebody_json.write(json.dumps(genebody, indent=2))