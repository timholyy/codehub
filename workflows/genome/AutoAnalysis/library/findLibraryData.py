#import JSON
from difflib import SequenceMatcher
import subprocess
import re
import os
import sys
import argparse

class fastq(object):
    def __init__(self,read1,read2):
        self.R1=read1
        self.R2=read2
    def __str__(self):
        return(self.R1)
    def check(self,verbose=False):
        compare=SequenceMatcher(None,self.R1,self.R2)
        if verbose:
            compareStr=self.R1+"\n"+self.R2+"\n"
            for tag,i1,i2,j1,j2 in compare.get_opcodes():
                if tag == "equal":
                    compareStr+='-' * (i2-i1)
                if tag == 'replace' :
                    compareStr+='*' * (i2-i1)
            compareStr+="\n"
            print(compareStr)
        if len(compare.get_opcodes()) > 3 :
            print(f"{self.R1} {self.R2} has more than 1 difference")
            return False
        for tag,i1,i2,j1,j2 in compare.get_opcodes():
            if tag == 'replace':
                if set((self.R1[i1:i2],self.R2[i1:i2])) != {'1','2'}:
                    print(f"{self.R1}\n{self.R2}\ndifference bettwen R1 R2 must be 1,2！！")
                    return False
        return True

class Library(object):
    def __init__(self):
        self.libraryList=set()
        self.mapping={}
        self.sampleList=set()
        self.fastqList=[]
    def addNewLibrary(self,library,sample):
        self.libraryList.add(library)
        self.sampleList.add(sample)
        self.mapping.update({library:{'sample':sample,'R1':[],'R2':[]}})
    def addFastq(self,read1,read2,verbose=False):
        newFastq=fastq(read1,read2)
        if newFastq.check(verbose=verbose) :
            self.fastqList.append(newFastq)
            return(True)
    def loadFastqPath(self,path,suffix="*q.gz",verbose=False):
        res=subprocess.Popen(f'find {path} -name "{suffix}"',shell=True,stdout=subprocess.PIPE)
        res.wait()
        fastqs=[x.decode().strip() for x in res.stdout.readlines()]
        fastqs.sort()
        x=0
        while x < len(fastqs)-1:
            if self.addFastq(fastqs[x],fastqs[x+1],verbose=verbose):
                x=x+2
            else :
                x=x+1
    def mapFastqToLibrary(self):
        libraryList=[x for x in self.libraryList]
        libraryList.sort(key=lambda y: len(y) ,reverse=True)
        for id in libraryList:
            for fq in self.fastqList[:]:
                if re.search(id,fq.R1):
                    self.mapping[id]['R1'].append(fq.R1)
                    self.mapping[id]['R2'].append(fq.R2)
                    self.fastqList.remove(fq)
        return(self.mapping)
    def check(self):
        error=0
        for library in self.mapping:
            if self.mapping[library]['R1']==[] or self.mapping[library]['R2']==[]:
                error+=1
                print("library {} has no r1/r2 files")
        if error :
            return(False)
        else:
            return(True)



def findLibraryData(raw,supperID,map,output,verbose=False):
    fastqPath=[]
    if supperID:
        findpath=subprocess.Popen(f"find {raw} -name '{supperID}'",shell=True,stdout=subprocess.PIPE)
        findpath.wait()
        fastqPath=[x.decode().strip() for x in findpath.stdout.readlines()]
        if verbose:
            print(fastqPath)
        if fastqPath == []:
            print(f"Cant find path for {supperID} in {raw}")
            sys.exit(1)
    else:
        fastqPath.append(raw)

    newLibrary=Library()
    
    for libraryID in map:
        newLibrary.addNewLibrary(libraryID,map[libraryID])
        
    [newLibrary.loadFastqPath(x ,verbose=verbose) for x in fastqPath]    
    res=newLibrary.mapFastqToLibrary()
    if not newLibrary.check():
        sys.exit(1)
    with open(output+"/raw_fastq.txt","w") as w:
        for library in res:
            for index,r1 in enumerate(res[library]['R1']):
                w.write("\t".join([res[library]['sample'],library,r1,res[library]['R2'][index]])+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description = 'Program to align fastq to sample.')
    parser.add_argument('-raw', type=str, help='raw fastq dirctory', required=True)
    parser.add_argument('-supperID', type=str, help='合同号/开题单号', required=True)
    parser.add_argument('-map', type=str, help='sampleID\\tlibraryID', required=True)
    parser.add_argument('-output', type=str, help='output directory ', required=True)
    parser.add_argument('-verbose', help='verbose ', default=False,action='store_true')
    args = parser.parse_args()
    try:
        if not os.path.exists(args.output):
            os.mkdir(args.output)
    except:
        print("Cant create output dir!")
        sys.exit(1)
    idmapping={}
    with open(args.map,"r") as f:
        for line in f:
            sample,library = line.strip().split("\t")
            idmapping[library]=sample
    findLibraryData(args.raw,args.supperID,idmapping,args.output,args.verbose)
