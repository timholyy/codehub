#! /usr/bin/env python3
# -*- coding: utf-8 -*-
import gzip
import sys
import os
from collections import defaultdict


def as_ustacks(m, n):
    '''
    :param m: the Ustacks output tags.tsv file
    :param n: the output fastq filename
    :return:
    '''
    fn_open = gzip.open if m.endswith('.gz') else open
    count = 0

    with fn_open(m) as f:
        with gzip.open(n, 'wt') as out:
            for line in f:
                line = line.decode() if isinstance(line, bytes) else line
                if 'consensus' in line:
                    count += 1
                    x = line.split('\t')
                    out.write('@' + os.path.basename(m).split('.tags.')[0] + "_" + str(count) + '\n')
                    out.write(x[5] + '\n+\n' + len(x[5]) * 'E' + '\n')  # stacks1: 9, stacks2: 5


def filter(cluster, n):
    """Discarded"""
    d = defaultdict(set)
    with open(cluster) as fi, open('select.id', 'w') as fo:
        for line in fi:
            k, v = line.strip().split('\t')
            d[k].add(v.split('_')[0])
        for k, v in d.items():
            if len(v) > n:
                fo.write(k + '\n')


if __name__ == '__main__':

    m = sys.argv[1]  # ??.tags.tsv.gz
    n = sys.argv[2]  # ??.tags.fq.gz
    as_ustacks(m, n)
