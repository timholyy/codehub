#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
@Time    : 2021/1/21 13:45

@Author  : xuh
"""
import sys, os
from glob import glob


def mapping(path):
    '''*.mapping_info to Mapping.stat.xls'''
    with open(os.path.join(path, 'Mapping.stat.xls'), 'w') as fo:
        fo.write('Sample\tTotal_reads\tMapped_reads\tMapping_rate\n')
        for info_file in glob(os.path.join(path, '*.mapping_info')):
            name = os.path.basename(info_file).split('.')[0]  # *.mapping_info
            with open(info_file) as fi:
                for index, line in enumerate(fi, 0):
                    line = line.strip().split()
                    if index == 0:
                        total_num = line[0]
                    elif index == 6:
                        map_num = line[0]
                        map_rate = line[4].lstrip('(')
            fo.write('{}\t{}\t{}\t{}\n'.format(name, total_num, map_num, map_rate))


def depth(path):
    '''*_depth.info to Depth.stat.xls'''
    with open(os.path.join(path, 'Depth.stat.xls'), 'w') as fo:
        fo.write('Sample\tAverage_sequencing_depth\tCoverage\tCoverage_at_least_4X\tCoverage_at_least_10X\tCoverage_at_least_20X\n')
        for info_file in glob(os.path.join(path, '*.depth_info')):
            name = os.path.basename(info_file).split('.')[0]  # *.depth_info
            with open(info_file) as fi:
                for line in fi:
                    if not line.startswith('Average_sequencing_depth'):
                        fo.write(name + '\t' + line)
                        break


if __name__ == '__main__':
    mapping(sys.argv[1])
    depth(sys.argv[1])

