#!user/bin/python

import sys, os
import argparse
import multiprocessing
import time
import re
import gzip


parser = argparse.ArgumentParser()
parser.add_argument('-o', '--outdir', help = 'outdir', default = '.', dest = 'outdir')
parser.add_argument('-a', '--adapter',help = 'input adapter seq', type = str, dest = 'adapter')
parser.add_argument('-q', '--quality',help = 'input quality threshold ', type = int, default = 20, dest = 'quality')
parser.add_argument('--min',help = 'input min length', type = int, default = 18, dest = 'min')
parser.add_argument('--max',help = 'input max length', type = int, default = 36, dest = 'max')
parser.add_argument('-c', '--config', help = 'config file', dest = 'config', required = "T")
args = parser.parse_args()

class miRNASeqFilter:
    def __init__(self, config):
        config_info = {}
        with open(args.config, 'r') as cfg:
            lines = cfg.readlines()
            for line in lines:
                line = line.strip('\n')
                list = re.split('\t', line)
                if re.search(list[1], list[2]):
                    config_info[list[0]] = list[2]
                else:
                    print('$list[2] file didnt match libraryID $list[1] , skip it')

        self.config = config_info
        self.min = args.min
        self.max = args.max
        self.adapter = args.adapter
        self.quality = args.quality

    def filterAdapterQuality(self, countSummary, sample, fastq):
        fh = gzip.open(fastq, 'rb') if re.search('\.gz', fastq) else open(fastq, 'r')
        readmatch = gzip.open(args.outdir+"/"+sample+"_trimed.fq.gz", 'wb')
        readfilter = gzip.open(args.outdir+"/"+sample+".fq.gz", 'wb')
        readsum = open(args.outdir+"/"+sample+".count", 'w')
        readsum.write("\t".join(['Length', 'Total', 'Unique'])+"\n")

        length_summary = {}
        rawreads = 0
        cleanreads = 0

        while 1:
        #for i in range(1000):
            tag = fh.readline().rstrip()
            if not tag:
                break
            tag = tag.split()[0]
            seq = fh.readline().rstrip()
            plus = fh.readline().rstrip()
            qual = fh.readline().rstrip()
            rawreads += 1

            if re.search(self.adapter, seq):
                cut_adapter_seq = seq.split(self.adapter)[0]
                cut_adapter_qual = qual[0:len(cut_adapter_seq)]
                readmatch.write("\n".join([tag, cut_adapter_seq, plus, cut_adapter_qual])+"\n")

                cutpos = self.filterQuality(cut_adapter_qual)
                clean_seq = cut_adapter_seq[0:cutpos]
                clean_qual = cut_adapter_qual[0:cutpos]
                if len(clean_seq) >= self.min and len(clean_seq) <= self.max and (not re.search('N', clean_seq, re.I)):
                    cleanreads += 1
                    readfilter.write("\n".join([tag,clean_seq,plus,clean_qual])+"\n")

                    if len(clean_seq) in length_summary:
                        if clean_seq in length_summary[len(clean_seq)]:
                            length_summary[len(clean_seq)][clean_seq] += 1
                        else:
                            length_summary[len(clean_seq)][clean_seq] = 1
                    else:
                        length_summary[len(clean_seq)]={clean_seq:1}
        for length, seq in sorted(length_summary.items(), key = lambda x: x[0]):
            uniqNumber = len(length_summary[length])
            totalNumber = 0
            for val in length_summary[length].values():
                totalNumber += val
            readsum.write("\t".join([str(length),str(totalNumber),str(uniqNumber)])+"\n")
        fh.close()
        readmatch.close()
        readfilter.close()
        readsum.close()

        countSummary[sample]={'raw reads' : rawreads, 'clean reads' : cleanreads}

        bindir = os.path.split(os.path.realpath(__file__))[0]
        plotCmd = "Rscript "+bindir+"/sRNA_plot_length_distribution.R "+args.outdir+"/"+sample+".count "+args.outdir+"/"+sample
#        os.system(plotCmd)

    def filterQuality(self, qual):
        cutpos=0
        for index, val in enumerate(qual[0:len(qual)-4]):
            base5_qualNum = 0
            for i in qual[index:index+5]:
                base5_qualNum += ord(i)-33

            if base5_qualNum/5 < self.quality or ord(qual[index])-33 <= 2:
                for subindex, subval in enumerate(qual[index:index+5]):
                    if  ord(subval)-33 < self.quality:
                        cutpos = index + subindex
                        break
                    else:
                        cutpos = index + subindex + 1
                break
            else:
                cutpos = index + 5
        return(cutpos)
'''

'''

def main(countSummary, obj, sample, fastq):
    obj.filterAdapterQuality(countSummary, sample, fastq)

countSummary = multiprocessing.Manager().dict()
obj = miRNASeqFilter(args.config)
pool = multiprocessing.Pool(processes = len(obj.config))


for sample, fastq in obj.config.items():

    #python3
    #pool.apply_async(obj.filterAdapterQuality, (sample, fastq))

    #python2
    pool.apply_async(main, (countSummary, obj, sample, fastq))

pool.close()
pool.join()


countsum = open(args.outdir+"/summary.xls", 'w')
countsum.write("\t".join(['sample', 'raw reads','clean reads'])+"\n")
for sample in sorted(countSummary.keys()):
    countsum.write("\t".join([sample, str(countSummary[sample]['raw reads']), str(countSummary[sample]['clean reads'])])+"\n")
countsum.close()