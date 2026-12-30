#!/usr/bin/env python
# -*- coding:utf-8 -*-
# Author:WeiWu


import os
import re
import sys
import pandas as pd

class DataBase:

    def __init__(self, filename):
        self.filename = filename

    #返回读取的文件
    def read_table(self):
        L = []
        with open(self.filename, 'r') as f:
            for line in f:
                L.append(line)
        return L

    #获取蛋白id在数据库中的行位置
    def return_id_row(self):
        L = []
        for num, line in enumerate(self.read_table()):
            if '>' in line:
                L.append(num)
        return L

    # 获取蛋白id
    def return_id(self):
        L = []
        data = self.read_table()  # 读取的数据库，按行存储的
        id_num = self.return_id_row()  # 返回蛋白名称的行数
        for i in range(0, len(id_num)):
            L.append(data[id_num[i]].strip())
        return L

    #获取序列信息
    def return_sequence(self):
        L = []
        data = self.read_table()  #读取的数据库，按行存储的
        id_num = self.return_id_row() #返回蛋白名称的行数
        for i in range(0, len(id_num) - 1):
            #每个蛋白的序列
            seq = ''.join([data[j].strip().replace('*','') for j in range(id_num[i] + 1, id_num[i + 1])])
            L.append(seq)
        L.append(''.join([data[i].strip().replace('*', '') for i in range(id_num[len(id_num) - 1] + 1, len(data))]))
        return L


def test():
    path = sys.argv[1]
    db_name = sys.argv[2]
    L = pd.read_csv(os.path.join(path, 'all_list.txt'), sep='\t', names=["list"])["list"].tolist()
    db = DataBase(os.path.join(path, db_name))
    ids = db.return_id()
    seqs = db.return_sequence()
    with open(os.path.join(path, 'all.fasta'), 'w') as f:
        for i in range(len(ids)):
            if '|' in ids[i]:
                result_id = ids[i].split('|')[1]
            elif re.search("^>ENS", ids[i]):
                result_id = re.split("\s", ids[i])[0].split('.')[0][1:]
            else:
                result_id = re.split("\s", ids[i])[0][1:]
            if result_id in L:
                f.write('>' + result_id + '\n')
                f.write(seqs[i] + '\n')
                L.remove(result_id)
    if len(L) == 0:
        print("all.list are all in database, successful!")
    else:
        print("the remain list has failed matched in database, please check!\n")
        print(L)



if __name__ == "__main__":
    test()

