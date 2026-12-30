# -*- coding: utf-8 -*

import os
import re
import sys
import xlrd
import csv


class DataBase:

    def __init__(self, filename):
        self.filename = filename

    # 返回读取的文件
    def read_table(self):
        L = []
        with open(self.filename, 'r') as f:
            for line in f:
                L.append(line)
        return L

    # 获取蛋白id在数据库中的行位置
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

    # id 处理的方法，返回处理后的id以及需要写出的id
    def handle_id(self):
        L = []
        ids = self.return_id()
        for id in ids:
            if ('>sp|' in id) or ('>tr|' in id):
                r = id.split('|')
                L.append(r[1])
            elif ('>pir' in id) or ('>prf' in id):
                result_id = id.replace('>pir||', '').replace('>prf||', '')
                L.append(result_id.split(' ')[0])
            else:
                L.append(id.split(' ')[0][1:])
        return L

    # 获取序列信息
    def return_sequence(self):
        L = []
        data = self.read_table()  # 读取的数据库，按行存储的
        id_num = self.return_id_row()  # 返回蛋白名称的行数
        for i in range(0, len(id_num) - 1):
            # 每个蛋白的序列
            seq = ''.join([data[j].strip().replace('*', '') for j in range(id_num[i] + 1, id_num[i + 1])])
            L.append(seq)
        L.append(''.join([data[i].strip().replace('*', '') for i in range(id_num[len(id_num) - 1] + 1, len(data))]))
        return L


def motif(sequence, position):
    position = position - 1
    m = ""
    if position >= 6:
        m += sequence[(position - 6):(position + 1)]
    else:
        m += "".join(["_" for i in range((6 - position))]) + sequence[0:(position + 1)]
    if (6 + position) <= (len(sequence) - 1):
        m += sequence[(position + 1):(position + 7)]
    elif position == (len(sequence) - 1):
        m += "".join(["_" for i in range(position + 7 - len(sequence))])
    else:
        m += sequence[(position + 1):len(sequence)] + "".join(["_" for i in range(position + 7 - len(sequence))])
    return m


def dif_motif(ml, motif_seqs, file):
    ml.readline()
    L = []
    for line in ml:
        a = line.strip().split('\t')
        if a[1] != "":
            for p in a[0].split('; '):
                if re.search(p + ' (.+?)\[(.+?)\]', a[1]):
                    sites = re.search(p + ' (.+?)\[(.+?)\]', a[1]).group(2)
                    for site in sites.split('; '):
                        if re.search('([STYK]\d+)\(.+\)', site):
                            b = re.search('([STYK]\d+)\(.+\)', site).group(1)[1:]
                            if int(b) <= len(motif_seqs[p]):
                                m = motif(motif_seqs[p], int(b))
                            else:
                                print(p + '\t' + b + '\t' + str(len(motif_seqs[p])))
                                print(re.search(p + ' (.+?)\[(.+?)\]', a[1]).group(2))
                            if not m in L:
                                L.append(m)
    with open(file, 'w') as w:
        for ol in L:
            w.write(ol + '\n')

def test():
    path = sys.argv[1]
    databasename = sys.argv[2]
    md = DataBase(os.path.join(path, databasename))
    ids = md.handle_id()
    seqs = md.return_sequence()
    L = {}
    for i in range(len(ids)):
        keyid = ids[i].split(".")[0]
        L[keyid] = seqs[i]
    mlist = []
    if os.path.exists(os.path.join(path, 'Evaluation/PhosphorylatedSite_Statistic.csv')):
        static_path = os.path.join(path, 'Evaluation/PhosphorylatedSite_Statistic.csv')
    else:
        static_path = os.path.join(path, 'Evaluation/ModificationSite_Statistic.csv')
    with open(static_path, 'r') as f:
        lines = csv.reader(f)
        for i, line in enumerate(lines):
            if i != 0:
                protein = line[0]
                mod = line[1]
                motif_list = []
                sites = mod.split('; ')
                for site in sites:
                    if site != "N-Term":
                        position = int(re.sub('\(.+\)', "", site)[1:])
                        if position < len(L[protein]):
                            c = motif(L[protein], position)
                            if not c in mlist:
                                mlist.append(c)

    if not os.path.exists(os.path.join(path, 'motif')):
        os.makedirs(os.path.join(path, 'motif'))
    with open(os.path.join(path, 'motif/motif.txt'), 'w') as w:
        for m in mlist:
            w.write(m + '\n')

    for dif_dir in os.listdir(path):
        if os.path.exists(os.path.join(path, dif_dir + '/diff_list.txt')):
            if not os.path.exists(os.path.join(path, dif_dir + '/motif')):
                os.makedirs(os.path.join(path, dif_dir + '/motif'))
            if ("oneway" in dif_dir) or ("twoway" in dif_dir):
                with open(os.path.join(path, dif_dir + '/cal_motif.txt')) as f:
                    dif_motif(f, L, os.path.join(path, dif_dir + '/motif/motif.txt'))
            else:
                if not os.path.exists(os.path.join(path, dif_dir + '/motif/up')):
                    os.makedirs(os.path.join(path, dif_dir + '/motif/up'))
                if not os.path.exists(os.path.join(path, dif_dir + '/motif/down')):
                    os.makedirs(os.path.join(path, dif_dir + '/motif/down'))
                with open(os.path.join(path, dif_dir + '/cal_up_motif.txt')) as f:
                    dif_motif(f, L, os.path.join(path, dif_dir + '/motif/up/motif.txt'))
                with open(os.path.join(path, dif_dir + '/cal_down_motif.txt')) as f:
                    dif_motif(f, L, os.path.join(path, dif_dir + '/motif/down/motif.txt'))


if __name__ == "__main__":
    test()
