#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'a test module'

__author__ = 'wwu'

import sys
import requests
import re
from time import sleep
import os
import math


#从已经提取的所有的list中查找差异的
def extract_string_informations(path, p2p_list, string_interactions):
    if not os.path.exists(os.path.join(path, 'ppi')):
        os.makedirs(os.path.join(path, 'ppi'))
    with open(os.path.join(path, 'diff_list.txt'), 'r') as f:
        L = [protein.strip() for protein in f]
    stringids = []
    with open(os.path.join(path, 'ppi/p2p_list.txt'), 'w') as w:
        with open(p2p_list, 'r') as f:
            w.write(f.readline().strip() + '\n')
            for line in f:
                a = line.strip().split('\t')
                if a[0] in L:
                    w.write(a[0] + '\t' + str(L.index(a[0])) + line.strip().replace(a[0] + '\t' + a[1], "") + '\n')
                    stringids.append(a[2])

    #储存相应的互作信息，防止重复的信息
    intact_information = []

    with open(os.path.join(path, 'ppi/string_interactions.tsv'), 'w') as w:
        with open(string_interactions, 'r') as f:
            w.write(f.readline().strip() + '\n')
            for line in f:
                a = line.strip().split('\t')
                if (a[0] in stringids) and (a[1] in stringids) and ((a[0] + '\t' + a[1]) not in intact_information) and ((a[1] + '\t' + a[0]) not in intact_information):
                    intact_information.append(a[0] + '\t' + a[1])
                    w.write(line.strip() + '\n')


def test():
    path = sys.argv[1]
    file_p2p = sys.argv[2]
    file_string = sys.argv[3]
    extract_string_informations(path, file_p2p, file_string)


if __name__ == "__main__":
    test()

