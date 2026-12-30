import json
import os
import sys

info=json.load(open("TPA202305211_2.json","r"))
info["sample"]={}

sample_info=open("lib.txt","r")

with open("lib.txt","r") as fi:
    for line in fi.readlines():
        lines=line.strip().split("\t")
        sample=lines[0]
        lib=lines[1]
        info["sample"][sample]={}
        info["sample"][sample]["sampleID"]=sample
        info["sample"][sample]["exceptData"]="6"
        info["sample"][sample]["sequencedData"]="8"
        info["sample"][sample]["dataUnit"]="G(raw data)"
        info["sample"][sample]["sequencePlatform"]="BGI T7"
        info["sample"][sample]["sequenceModule"]="PE150"
        info["sample"][sample]["libraryType"]="真核非链特异性转录组文库"
        info["sample"][sample]["libraryID"]=lib
        info["sample"][sample]["sequenceTimes"]=1

fw=open("info2.json","w")
fw.write(json.dumps(info,ensure_ascii=False, indent=2))
fw.close()

