# -*- coding: utf-8 -*-

from sys import argv
import os,re
import rpy2.robjects as robjects
from rpy2.robjects import pandas2ri
import json
import pandas as pd
import zipfile


class DEanalysis(object):

    def __init__(self,matrixFile,samples,sampleColIndex,control,case,outDir,FC,sigMethod,sigLevel):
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
        self.fc = FC
        self.pqmethod = sigMethod
        self.pqvalue = sigLevel
        self.compare = control + '_vs_' + case

    def pasteInfo(self):
        if os.path.exists(self.outdir):
            pass
        else:
            os.mkdir(self.outdir)

        outPrefix = os.path.join(self.outdir,'read_count.' + '_vs_'.join([self.groupA,self.groupB]))
        
        return outPrefix


    def getIndex(self):
        colIndex = ','.join([str(self.sampleCol[i]) for i in self.repsA + self.repsB])
        
        return colIndex


    def run_DESeq(self,fitType):
        if self.pqmethod == "pvalue":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            res$Regulation[res$log2FoldChange > lfc & res$pval <= pqvalue] <- "Up"
            res$Regulation[res$log2FoldChange < -1*lfc & res$pval <= pqvalue] <- "Down"
            res$Regulation[res$pval > pqvalue | abs(res$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

        if self.pqmethod == "padjust":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            res$Regulation[res$log2FoldChange > lfc & res$padj <= pqvalue] <- "Up"
            res$Regulation[res$log2FoldChange < -1*lfc & res$padj <= pqvalue] <- "Down"
            res$Regulation[res$padj > pqvalue | abs(res$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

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

        data = read.table(\"{}\", header=T, row.names=1, com='', quote="", sep="\t")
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
        res <- na.omit(res)
        
        {}

        Control_vs_Treat <- \"{}\"
        Up <- dim(res[res$Regulation=="Up",])[1]
        Down <- dim(res[res$Regulation=="Down",])[1]
        total_DEG <- Up + Down
        DEG <- data.frame(Control_vs_Treat, Up, Down, total_DEG)

        write.table(DEG, file="{}/DEG_stat.txt", sep='\\t', quote=FALSE, row.names=FALSE, col.names = FALSE, append = TRUE)
        write.table(res[order(res$pval),], file=\'{}.DESeq.DE_results.xls\', sep='\\t', quote=FALSE, row.names=FALSE)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,estimateDispersions,self.groupA,self.groupB,self.groupA,self.groupB,self.groupB,self.groupA,addRegulation,self.compare,self.outdir,self.prefix)

        return rscript


    def run_DESeq2(self):
        if self.pqmethod == "pvalue":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            d$Regulation[d$log2FoldChange > lfc & d$pval <= pqvalue] <- "Up"
            d$Regulation[d$log2FoldChange < -1*lfc & d$pval <= pqvalue] <- "Down"
            d$Regulation[d$pval > pqvalue | abs(d$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

        if self.pqmethod == "padjust":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            d$Regulation[d$log2FoldChange > lfc & d$padj <= pqvalue] <- "Up"
            d$Regulation[d$log2FoldChange < -1*lfc & d$padj <= pqvalue] <- "Down"
            d$Regulation[d$padj > pqvalue | abs(d$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

        rscript = '''
        library(DESeq2)

        data = read.table(\"{}\", header=T, row.names=1, com='', quote="", sep="\t")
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
        d <- na.omit(d) 

        {}

        Control_vs_Treat <- \"{}\"
        Up <- dim(d[d$Regulation=="Up",])[1]
        Down <- dim(d[d$Regulation=="Down",])[1]
        total_DEG <- Up + Down
        DEG <- data.frame(Control_vs_Treat, Up, Down, total_DEG)

        write.table(DEG, file="{}/DEG_stat.txt", sep='\\t', quote=FALSE, row.names=FALSE, col.names = FALSE, append = TRUE)
        write.table(d[order(d$pval),], file=\'{}.DESeq2.DE_results.xls\', sep='\\t', quote=FALSE, row.names=F)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,self.groupA,self.groupB,addRegulation,self.compare,self.outdir,self.prefix)
        return rscript



    def run_edgeR(self):
        if self.pqmethod == "pvalue":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            dtags$Regulation[dtags$log2FoldChange > lfc & dtags$pval <= pqvalue] <- "Up"
            dtags$Regulation[dtags$log2FoldChange < -1*lfc & dtags$pval <= pqvalue] <- "Down"
            dtags$Regulation[dtags$pval > pqvalue | abs(dtags$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

        if self.pqmethod == "padjust":
            addRegulation = '''
            lfc <- log2({})
            pqvalue <- {}
            dtags$Regulation[dtags$log2FoldChange > lfc & dtags$padj <= pqvalue] <- "Up"
            dtags$Regulation[dtags$log2FoldChange < -1*lfc & dtags$padj <= pqvalue] <- "Down"
            dtags$Regulation[dtags$padj > pqvalue | abs(dtags$log2FoldChange) <= lfc] <- "NoDiff"
            '''.format(self.fc,self.pqvalue)

        if self.numRepsA > 1 and self.numRepsB > 1:
            exactTest = '''exp_study = estimateCommonDisp(exp_study)
            exp_study = estimateTagwiseDisp(exp_study)
            et = exactTest(exp_study,pair=c(\"{0}\",\"{1}\"))'''.format(self.groupA,self.groupB)
        else:
            exactTest = '''et = exactTest(exp_study, pair=c(\"{0}\",\"{1}\"),dispersion=0.1)'''.format(self.groupA,self.groupB)

        rscript = '''
        library(edgeR)

        data = read.table(\"{}\", header=T, row.names=1, com='', quote="", sep="\t")
        col_ordering = c({})
        rnaseqMatrix = data[,col_ordering]
        rnaseqMatrix = round(rnaseqMatrix)
        rnaseqMatrix = rnaseqMatrix[rowSums(rnaseqMatrix)>=1,]
        conditions = factor(c(rep(\"{}\", {}), rep(\"{}\", {})))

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
        dtags <- na.omit(dtags)

        {}

        Control_vs_Treat <- \"{}\"
        Up <- dim(dtags[dtags$Regulation=="Up",])[1]
        Down <- dim(dtags[dtags$Regulation=="Down",])[1]
        total_DEG <- Up + Down
        DEG <- data.frame(Control_vs_Treat, Up, Down, total_DEG)

        write.table(DEG, file="{}/DEG_stat.txt", sep='\\t', quote=FALSE, row.names=FALSE, col.names = FALSE, append = TRUE)
        write.table(dtags, file=\'{}.edgeR.DE_results.xls\', sep='\\t', quote=F, row.names=F)
        '''.format(self.matrix,self.sampleIndex,self.groupA,self.numRepsA,self.groupB,self.numRepsB,exactTest,addRegulation,self.compare,self.outdir,self.prefix)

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
        array = line.strip().split('\t')
        (old,group) = (array[0],array[1])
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

#DEG_stat.txt to data.json
def getjson(infile,outdir):
    num={}
    num["plot_data"]={}
    num["table_data"]=[]
    header = ('Control_vs_Treat','Up_regulated','Down_regulated','Total')
    num["table_data"].append(header)
    
    FL = open(infile,'r')
    for line in FL:
        lines = line.strip().split('\t')
        contrast=lines[0]
        up=lines[1]
        down=lines[2]
        total=lines[3]
        
        num["plot_data"][contrast]={}
        num["plot_data"][contrast]["Up"]=up
        num["plot_data"][contrast]["Down"]=down
        
        count = (contrast,up,down,total)
        num["table_data"].append(count)
        
    
    out_file = outdir + '/' + "data.json"
    with open(out_file, "w") as f:
        f.write(json.dumps(num, indent=4))
    
    FL.close()


#Add the text in the first line of the file
def write_raw_index(infile, text):
    with open(infile, 'r+') as f:
        content = f.read()
        f.seek(0, 0)
        f.write(text + '\n' + content)

#delete file
def delete(file):
    if (os.path.exists(file)):
        os.remove(file)           


#zip results
def make_zip(source_dir, output_filename):
    zipf = zipfile.ZipFile(output_filename, 'w')
    for parent, dirnames, filenames in os.walk(source_dir):
	filenames.remove("data.json")
	outfile = os.path.basename(output_filename)
	filenames.remove(outfile)
        for filename in filenames:
            #print(filename)
            pathfile = os.path.join(parent, filename)
            zipf.write(pathfile, arcname=filename)
    zipf.close()


###############################################################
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
    FC = conf['FC']
    sigMethod = conf['sigMethod']
    sigLevel = conf['sigLevel']

    contrast = deContrast(contrastFile)
    colIndex = getSampleNameToColumnIndex(matrixFile)
    sample = parseSampleInfo(sampleFile)

    stat_file = outDir + '/DEG_stat.txt'
    delete(stat_file)
    
    fitType = ''

    for control,case in contrast:

        deAnalysis = DEanalysis(matrixFile,sample,colIndex,control,case,outDir,FC,sigMethod,sigLevel)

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

    #JSON
    getjson(stat_file, outDir)

    #add column name to DEG_stat.txt
    write_raw_index(stat_file, 'Control_vs_Treat\tUp_regulated\tDown_regulated\tTotal')

    #zip results
    zip_results = outDir + '/results.zip'
    make_zip(outDir,zip_results)

if __name__ == '__main__':
    main()
