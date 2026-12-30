#!/usr/bin/env python
# -*- coding:utf-8 -*-
# Author:WeiWu

import os
import re
import sys

import numpy
import pandas as pd


#需要三个参数，一个是物种的list就是file, 提取的目标蛋白数据库protein.sequences.v11.0.fa， 输出的路径
def extract_pep(path, file, species, database):
    org_list = pd.read_csv(file, sep='\t', header=None)
    #print("values[0]")
    #print(values[0])
    print("org_list[0]")
    print(org_list[0])
    spe = org_list.loc[org_list[0] == species, 2].values[0]
    with open(os.path.join(path, 'protein.sequences.v11.0.fa'), 'w') as w:
        with open(database, 'r') as f:
            while True:
                line = f.readline()
                if not line:
                    break
                else:
                    if '>' in line:
                        org = line.split('(')[1].split(')')[0]
                        if org == spe:
                            jungle = True
                            w.write(line.strip() + '\n')
                        else:
                            jungle = False
                    else:
                        if jungle:
                            w.write(line.strip() + '\n')

if __name__ == "__main__":
    path = sys.argv[1]
    file = sys.argv[2]
    species = sys.argv[3]
    database = sys.argv[4]
    extract_pep(path, file, species, database)

