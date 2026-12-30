# -*- coding: utf-8 -*-
"""
Created on 2019/8/16 5:16

@author: xuh

count stacks2 tags number
"""
import os
import sys
import gzip


def parse_tag_file(tag_file):
    tags = []
    with gzip.open(tag_file, 'rb') as f:
        next(f)
        d = 0
        for line in f:
            try:
                line = line.decode()
                if line.split('\t')[2] == 'consensus' and d == 0:
                    l = len(line.split('\t')[5])
                    d = 0
                elif line.split('\t')[2] == 'model':
                    continue
                elif line.split('\t')[2] == 'primary' \
                    or line.split('\t')[2] == 'secondary':
                    d += 1
                elif line.split('\t')[2] == 'consensus' and d != 0:
                    tags.append((d, l))
                    l = len(line.split('\t')[5])
                    d = 0
            except:
                pass
        tags.append((d, l))
    return tags


def count_avg_depth(stl, d):
    tag_num = sum((1 for i in stl if i[0] >= d))
    tag_len_total = sum((i[1] for i in stl if i[0] >= d))
    base_num_total = sum((i[0] * i[1] for i in stl if i[0] >= d))
    return tag_num, base_num_total / tag_len_total


def main():
    f = sys.argv[1]  # *.tags.tsv.gz
    d = 4  # depth: default:4
    num, avg_depth = count_avg_depth(parse_tag_file(f), int(d))
    name = os.path.basename(f).replace('.tags.tsv.gz', '')
    # tag_num, tag_avg_depth
    print('%s\t%d\t%.4f' % (name, num, avg_depth))


if __name__ == '__main__':
    main()
