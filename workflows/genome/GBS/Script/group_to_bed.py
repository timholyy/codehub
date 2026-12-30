# -*- coding: utf-8 -*-
"""
Created on 2019/6/4 21:46

@author: xuh

@group scaffolds to bed fairly, use like:
    python group_to_bed.py Genome.dict 
    python group_to_bed.py Genome.dict chr.list 
    python group_to_bed.py Genome.dict PVKC
    ....
Usually only use single{}.bed in BSA
...
"""
import os,sys
from collections import Counter
from string import digits


#  find_min() yields s such that sum(s) <= sum(si) for each si
def get_chrlist():
   chrs=[]
   with open("../0_Reference/Genome.dict") as f:
       next(f)
       for line in f:
           lens=line.strip().split("\t")[2].split(":")[1]
           name=line.strip().split("\t")[1].split(":")[1]
           if(int(lens)>10000000):
               chrs.append(name)
   with open("../0_Reference/chr.list","w") as fo:
       for name in chrs:
          fo.write(name+"\n")

def find_min(ret, func):
    tmp_ret = []
    for s in ret:
        if s != []:
            s = list(map(func, s))
        tmp_ret.append(s)
    ret_sum = list(map(sum, tmp_ret))
    return ret_sum.index(min(ret_sum))


def partition(S, k):
    sortedS = sorted(S, reverse=True)
    ret = [[] for _ in range(k)]
    for x in sortedS:
        idx = find_min(ret)
        ret[idx].append(x)
    return ret


def guess_identifier(file):
    '''if guess not right,you should manual input the identifier'''
    candidate_identifier = []
    remove_digits = str.maketrans('', '', digits)
    with open(file) as f:
        bucket = []
        for line in f:
            line = line.strip().split('\t')
            if line[1][:2] == 'SN' and line[2][:2] == 'LN':
                sname, slen = line[1][3:], line[2][3:]
                if int(slen) < 1000000:
                    candidate_identifier.append(sname)
                if int(slen) < 10000000:
                    bucket.append(sname.translate(remove_digits))
        if bucket:
            candidate_identifier.append(Counter(bucket).most_common(1)[0][0])
    return candidate_identifier


def get_identifier(file, chrList):
    scaffold = []
    chrom = []
    with open(chrList) as f:
        for line in f:
            chrom.append(line.strip())
    with open(file) as f:
        for line in f:
            line = line.strip().split('\t')
            if line[1][:2] == 'SN' and line[2][:2] == 'LN':
                sname = line[1][3:]
                if sname not in chrom:
                    scaffold.append(sname)
    return scaffold


# may be better some identifier
# and to set the max length intuitively
# group number = total length // max length + 1
def get_scaffold(file, identifier):
    scaffold = []
    with open(file) as f:
        for line in f:
            line = line.strip().split('\t')
            if line[1][:2] == 'SN' and line[2][:2] == 'LN':
                sname, slen = line[1][3:], line[2][3:]
                flag = sum([1 for i in identifier if i in sname]) or 0
                if flag != 0:
                    #print('**debug:\n{}\t{}'.format(sname, slen))
                    scaffold.append((sname, int(slen)))
                else:
                    # write to bed
                    with open('single{}.bed'.format(sname), 'w') as fo:
                        fo.write('\t'.join(map(str, [sname, 0, slen])) + '\n')
    return scaffold


def part2bed(S, k):
    #sortedS = sorted(S, reverse=True, key=lambda x: x[1])
    sortedS = S
    ret = [[] for _ in range(k)]
    for s in sortedS:
        idx = find_min(ret, func=lambda x: x[1])
        ret[idx].append(s)
    if ret[0]:
        for i in range(len(ret)):
            with open('super{}.bed'.format(i), 'w') as fo:
                for s in ret[i]:
                    sn, ln = s[0], s[1]
                    fo.write('\t'.join(map(str, [sn, 0, ln])) + '\n')
        return ret


def quick2bed(S, l):
    f = 1
    n = 0
    bed = []
    for s in S:
        sn, ln = s
        bed.append( (sn, 0, ln) )
        n += ln
        if n > l:
            with open('super{}.bed'.format(f), 'w') as fo: 
                for b in bed:
                    fo.write('\t'.join(map(str, b)) + '\n')
            n = 0
            bed = []
            f += 1


def main():
    get_chrlist()
    if len(sys.argv) > 2:
        if os.path.isfile(sys.argv[2]):
            identifier = get_identifier(sys.argv[1], sys.argv[2])  # Genome.dict, chr.list
        else:
            identifier = sys.argv[2]
    else:
        identifier = guess_identifier(sys.argv[1])  # Genome.dict

    S = get_scaffold(sys.argv[1], identifier)
    if len(S) > 1000000:
        quick2bed(S, 25000000)
    group_num = sum([x[1] for x in S]) // 25000000 + 1
    part2bed(S, group_num) 


if __name__ == '__main__':
    main()
