import os
import sys

def get_poplist(popmap):
    group_dict={}
    with open(popmap) as f:
        for line in f:
            sample,group=line.strip().split("\t")
            if group not in group_dict:
               group_dict[group] = []
            group_dict[group].append(sample)
    for group,samples in group_dict.items():
        with open(group + ".list","w") as fo:
            for sample in samples:
                fo.write(sample + "\n")
#    with open("allLDdecay.list","w") as foo:
#        for group in group_dict.keys():
#            foo.write(group + ".LDdecay.stat.gz\t" + group +"\n")
def main():
    get_poplist(sys.argv[1])

if __name__=='__main__':
    main()

