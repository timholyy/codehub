from sys import argv

import os
import re
import json
import collections

read_distribution = {}
read_distribution['plot_data'] = {}
totaltag = 0

for file in argv[2:]:

    with open(file, "r") as fin:
        filename = os.path.basename(file)
        sample = re.search('(.*).read_distribution', filename).group(1)
        read_distribution['plot_data'][sample] = {}

        lines = fin.readlines()
        total_line = lines[1]
        totaltag = re.split('\s+', total_line.rstrip())[-1]

        for line in lines[5:]:
            datalist=re.split('\s+', line.rstrip())
            if re.search('^=', line):
                continue

            percent = str(round(int(datalist[2])/float(totaltag)*100, 2))+"%"
            read_distribution['plot_data'][sample][datalist[0]] = {
                'num':int(datalist[2]),
                'percent': percent,
            }



with open(argv[1], "w") as read_distribution_json:
    read_distribution_json.write(json.dumps(read_distribution, sort_keys=True, indent=2))