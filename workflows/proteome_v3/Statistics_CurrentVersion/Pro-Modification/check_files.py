#!/usr/bin/env python
# -*- coding:utf-8 -*-
# Author:WeiWu


import os
import re
import sys
import pandas as pd
import shutil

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

def check_dir(path, name):
    for mdir in os.listdir(os.path.join(path, name)):
        if mdir.lower() == "go" or mdir.lower() == "kegg":
            shutil.copy(os.path.join(path, name, mdir, mdir + '.xlsx'), os.path.join(path, name, mdir + '.xlsx'))
            shutil.rmtree(os.path.join(path, name, mdir))
        elif mdir.lower() == "diff_list.txt" or mdir.lower() == 'diff.fasta':
            continue
        else:
            if os.path.isdir(os.path.join(path, name, mdir)):
                shutil.rmtree(os.path.join(path, name, mdir))
            else:
                os.remove(os.path.join(path, name, mdir))


def test():
    path = sys.argv[1]
    dirnames = os.listdir(path)
    all_list = []
    all_fasta = []
    for dirname in dirnames:
        project_path = os.path.join(path, dirname)
        project_database = DataBase(os.path.join(project_path, 'all.fasta'))
        ids = [id[1:] for id in project_database.return_id()]
        seqs = project_database.return_sequence()
        if len(all_list) == 0:
            all_list = ids
            all_fasta = seqs
        else:
            for all_id in ids:
                if not all_id in all_list:
                    all_list.append(all_id)
                    all_fasta.append(seqs[ids.index(all_id)])
        dif_dirs = os.listdir(project_path)
        for dif_dir in dif_dirs:
            if "_vs_" in dif_dir:
                L = pd.read_csv(os.path.join(project_path, dif_dir, 'diff_list.txt'), sep='\t', names=["list"])["list"].tolist()
                with open(os.path.join(project_path, dif_dir, 'diff.fasta'), 'w') as f:
                    for diff_id in L:
                        f.write(">" + ids[ids.index(diff_id)] + '\n')
                        f.write(seqs[ids.index(diff_id)] + '\n')
                check_dir(project_path, dif_dir)
    with open(os.path.join(path, "all_list.txt"), "w") as f:
        for i in range(0, len(all_list)):
            f.write(all_list[i] + '\n')
    with open(os.path.join(path, 'all.fasta'), 'w') as f:
        for i in range(0, len(all_list)):
            f.write(">" + all_list[i] + '\n')
            f.write(all_fasta[i] + '\n')

if __name__ == "__main__":
    test()

