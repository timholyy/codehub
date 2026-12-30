# -*- coding: utf-8 -*-

from sys import argv
import os,re
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import json
import pandas as pd

class DEanalysis(object):

    def __init__(self,matrixFile,samples,sampleColIndex,control,case,outDir):
        self.matrix = matrixFile
        self.groupA = control
        self.groupB = case
        self.outdir = outDir
        self.sampleCol = sampleColIndex
        self.repsA = samples[control]
        self.repsB = samples[case]
        self.numRepsA = len(samples[control])
        self.numRepsB = len(samples[case])
        self.sampleIndex = self.getIndex()
        self.prefix = self.pasteInfo()


    def pasteInfo(self):        
        outPrefix = os.path.join(self.outdir,'read_count.' + '_vs_'.join([self.groupA,self.groupB]))
        
        return outPrefix


    def getIndex(self):
        colIndex = ','.join([str(self.sampleCol[i]) for i in self.repsA + self.repsB])
        
        return colIndex


    def run_DESeq(self,fitType):
        if self.numRepsA == 1 and self.numRepsB == 1:
            estimateDispersions = 'exp_study,method=\"blind\",sharingMode=\"fit-only\"'
            if fitType == 'local':
                estimateDispersions = 'exp_study,method=\"blind\",sharingMode=\"fit-only\",fitType=\"local\"'
        else:
            if fitType == 'local':
                estimateDispersions = 'exp_study, fitType=\"local\"'
            else:
                estimateDispersions = 'exp_study'

        rscript = '''
        library(DESeq)

        data = read.table(\"{}\", header=T, row.names=1, com='')
        col_ordering = c({})
        rnaseqMatrix = data[,col_ordering]
        rnaseqMatrix = round(rnaseqMatrix)
        rnaseqMatrix = rnaseqMatrix[rowSums(rnaseqMatrix)>=1,]
        conditions = factor(c(rep(\"{}\", {}), rep(\"{}\", {})))

        exp_study = newCountDataSet(rnaseqMatrix, conditions)
        exp_study = estimateSizeFactors(exp_study)
        exp_study = estimateDispersions({})
        res = nbinomTest(exp_study, \"{}\", \"{}\")
        colnames(res)[3] <- "baseMean_{}"
        colnames(res)[4] <- "baseMean_{}"
        colnames(res)[5] <- "foldChange({}/{})" 

        write.table(res[order(res$pval),], file=\'{}.DESeq.DE_results.xls\', sep='\\t', quote=FALSE, row.names=FALSE)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,estimateDispersions,self.groupA,self.groupB,self.groupA,self.groupB,self.groupB,self.groupA,self.prefix)

        return rscript


    def run_DESeq2(self):
        rscript = '''
        library(DESeq2)

        data = read.table(\"{}\", header=T, row.names=1, com='')
        col_ordering = c({})
        rnaseqMatrix = data[,col_ordering]
        rnaseqMatrix = round(rnaseqMatrix)
        rnaseqMatrix = rnaseqMatrix[rowSums(rnaseqMatrix)>=1,]
		conditions = data.frame(conditions=factor(c(rep(\"{}\", {}), rep(\"{}\", {})),levels=c(\"{}\",\"{}\")))
        rownames(conditions) = colnames(rnaseqMatrix)
        ddsFullCountTable <- DESeqDataSetFromMatrix(
            countData = rnaseqMatrix,
            colData = conditions,
            design = ~ conditions)
        dds = DESeq(ddsFullCountTable)
        res = results(dds)
        id = rownames(res)
        df= cbind(id,res)
        d <- as(df,"data.frame")
        colnames(d)[3] <- "log2FoldChange"
        colnames(d)[6] <- "pval"


        write.table(d[order(d$pval),], file=\'{}.DESeq2.DE_results.xls\', sep='\\t', quote=FALSE, row.names=F)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,self.groupA,self.groupB,self.prefix)
        return rscript



    def run_edgeR(self):
        if self.numRepsA > 1 and self.numRepsB > 1:
            exactTest = '''exp_study = estimateCommonDisp(exp_study)
            exp_study = estimateTagwiseDisp(exp_study)
            et = exactTest(exp_study,pair=c(\"{0}\",\"{1}\"))'''.format(self.groupA,self.groupB)
        else:
            exactTest = '''et = exactTest(exp_study, pair=c(\"{0}\",\"{1}\"),dispersion=0.1)'''.format(self.groupA,self.groupB)

        rscript = '''
        library(edgeR)

        data = read.table(\"{}\", header=T, row.names=1, com='')
        col_ordering = c({})
        rnaseqMatrix = data[,col_ordering]
        rnaseqMatrix = round(rnaseqMatrix)
        rnaseqMatrix = rnaseqMatrix[rowSums(rnaseqMatrix)>=1,]
        conditions = factor(c(rep(\"{}\", {}), rep(\"{}\", {},levels=c(\"{}\",\"{}\")))

        exp_study = DGEList(counts=rnaseqMatrix, group=conditions)
        exp_study = calcNormFactors(exp_study)

        {}

        tTags = topTags(et,n=NULL)
        df = data.frame(topTags(et,n=NULL))
        id = rownames(df)
        dtags = cbind(id,df)
        colnames(dtags)[2] <- "log2FoldChange"
        colnames(dtags)[4] <- "pval"
        colnames(dtags)[5] <- "padj"

        write.table(dtags, file=\'{}.edgeR.DE_results.xls\', sep='\\t', quote=F, row.names=F)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,self.groupA,self.groupB,exactTest,self.prefix)

        return rscript

#得到read_count中样本列的index
def getSampleNameToColumnIndex(matrixFile):
    columnIndex = {}
    matrix = pd.read_csv(matrixFile,sep='\t')
    col = matrix.columns.tolist()
    for index, value in enumerate(col):
        columnIndex[value] = index

    return columnIndex

#处理map.tsv
def parseSampleInfo(sampleFile):
    samples = {}
    FL = open(sampleFile,'r')
    for line in FL:
        if line.strip().startswith("SampleID"):
            continue
        array = line.strip().split('\t')
        (old,new,group) = (array[0],array[1],array[2])
        if group in samples:
            samples[group].append(old)
        else:
            samples[group] = [old]

    FL.close()

    return samples

#处理compare.tsv，拆分为control和case组
def deContrast(contrastsFile):
    contrast_d = pd.read_csv(contrastsFile,header=None,sep='_vs_')
    contrasts = contrast_d.values.tolist()

    return contrasts


def main(r=None):

    ##线上测试后改传参方法
    if r:
        pass

    ##线下
    conf = json.load(open(argv[1]))

    matrixFile = conf['input']
    sampleFile = conf['map']
    contrastFile = conf['contrast']
    soft = conf['method']
    outDir = conf['outdir']

    contrast = deContrast(contrastFile)
    colIndex = getSampleNameToColumnIndex(matrixFile)
    sample = parseSampleInfo(sampleFile)
    
    fitType = ''

    for control,case in contrast:

        deAnalysis = DEanalysis(matrixFile,sample,colIndex,control,case,outDir)

        if soft == 'DESeq':
            ##DESeq不满足条件运行默认参数时，调整参数再次运行
            try:
                deScript = deAnalysis.run_DESeq(fitType)
                robjects.r(deScript)
                raise Exception("DESeq parametric dispersion fit failed. Try a local fit")
            except Exception as e:
            #    print (e)
                if not os.path.exists(os.path.join(outDir,'read_count.{}_vs_{}.DESeq.DE_results.xls'.format(control,case))):
                    fitType = 'local'
                    deScript = deAnalysis.run_DESeq(fitType)
                    robjects.r(deScript)
            
        elif soft == 'DESeq2':
            try:
                if deAnalysis.numRepsA < 2 or deAnalysis.numRepsB < 2:
                    raise Exception(control + '_vs_' + case + ' DESeq2 only supported here with biological replicates for each condition')
                    continue
            except Exception as e:
                print(e)

            deScript = deAnalysis.run_DESeq2()
            robjects.r(deScript)
        
        elif soft == 'edgeR':
            deScript = deAnalysis.run_edgeR()
            robjects.r(deScript)

if __name__ == '__main__':
    main()
