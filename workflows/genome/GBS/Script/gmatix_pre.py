import os;
import sys;

def get_matrix(ped):
    sample=[]
    with open(ped) as f:
        for line in f:
            line=line.strip().split()
            del(line[0:6])
            sample.append(line)
    with open("marker.dat") as fo:
        for i,s in enumerate(sample):
            fo.write(str(i+1) + " " +" ".join(s) + "\n")
def main():
    get_matrix(sys.argv[1])

if __name__=="__main__":
    main()
