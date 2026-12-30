#!/usr/bin/python
# -*- coding: UTF-8 -*-
import os
import re
import sys
import shutil
import numpy
import pandas as pd
pd.options.mode.chained_assignment = None

def protoko(file):
    L = []
    with open(file, 'r') as f:
        while True:
            line = f.readline()
            if '#Query' in line:
                break
        while True:
            line = f.readline()
            if line.strip() != "":
                a = line.strip().split('\t')
                if a[1] == "None":
                    L.append(a[0])
                else:
                    L.append(a[0] + '\t' + a[1].split('|')[0])
            else:
                break
    return L


def extract_ko(path):
    L = {}
    #pro_list = pd.read_csv(os.path.join(path, 'all_list.txt'), sep='\t', header=None).iloc[:, 0].tolist()
    pro2ko = protoko(os.path.join(path, 'kobas_result'))
    with open(os.path.join(path, 'all.ko'), 'w') as w:
        for line in pro2ko:
            w.write(line + '\n')


def run():
    path = sys.argv[1]
    extract_ko(path)


if __name__ == "__main__":
    run()
