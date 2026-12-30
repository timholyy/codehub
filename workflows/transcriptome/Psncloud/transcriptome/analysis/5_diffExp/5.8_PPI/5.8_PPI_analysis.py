# -*- coding: utf-8 -*-

import json
from sys import argv
import re,os
import sys
reload(sys)
sys.setdefaultencoding('utf8')

def pair(pairPath,score):
    ppi = {}
    for line in open(pairPath,'r'):
        if line.startswith('Node'):continue
        array = line.strip().split('\t')
        if len(array) != 3:continue
        if float(array[2]) >= float(score):
            ppi[array[0]+'\t'+array[1]] = array[2]

    return(ppi)

#输出attributes文件
def vertex(indir,deFile,contrast,outdir):
        de = {}
        geneNames = {}
        VERTEX = open(os.path.join(outdir,'{}.attributes.xls'.format(contrast)),'w')
        VERTEX.write('\t'.join(['gene_id', 'Regulation', 'Type\n']))
        DEG = open(os.path.join(indir,deFile),'r')
        col = DEG.readline().strip().split('\t')
        geneNameIndex = col.index('Name')
        regulationIndex = col.index('Regulation')

        for line in DEG:
            array = line.strip().split('\t')
            geneID = array[0]
            geneName = array[geneNameIndex]
            regulation = array[regulationIndex]
            geneNames[geneID] = geneName if geneName != '-' else geneID
            
            if regulation == 'Up Regulation':
                de[geneID] = 'up'
                VERTEX.write('\t'.join([geneNames[geneID],'up','mRNA\n']))
            elif regulation == 'Down Regulation':
                de[geneID] = 'down'
                VERTEX.write('\t'.join([geneNames[geneID],'down','mRNA\n']))


        DEG.close()
        VERTEX.close()
        
        return(de,geneNames)

#输出蛋白网络互作文件
def network(outdir,contrast,ppi,degDict,geneNames):
    PAIR = open(os.path.join(outdir,'{}.network.xls'.format(contrast)),'w')
    PAIR.write('\t'.join(['Node1', 'Node2', 'Score\n']))
    pairDict = {}
    pairDict['links'] = []
    recode = {}
    vertexD = {}
    vertexD['nodes'] = []
    for pair in ppi:
        (node1,node2) = pair.strip().split('\t')
        if node1 in degDict and node2 in degDict:
            PAIR.write('\t'.join([geneNames[node1], geneNames[node2], ppi[pair]+'\n']))
            tmp = {'source' : geneNames[node1], 'target': geneNames[node2], 'value' : ppi[pair]}
            pairDict['links'].append(tmp)
            
            if node1 not in recode:
                recode[node1] = 1
                deNode1 = {'id':geneNames[node1],'group':degDict[node1]}
                vertexD['nodes'].append(deNode1)
            if node2 not in recode:
                recode[node2] = 1
                deNode2 = {'id':geneNames[node2],'group':degDict[node2]}
                vertexD['nodes'].append(deNode2)

    return(pairDict,vertexD)


def main(r=None):

    ##线上测试后改传参方法
    
    if not r:
        conf = json.load(open(argv[1]))

    pairPath = conf['ppi']
    indir = conf['indir']
    outdir = conf['outdir']
    ppiScore = float(conf['score'])
    
    
    deFileList = os.listdir(indir)
    ppi = pair(pairPath,ppiScore)
    
    plotJson = {}
    pattern = r'(\S+_vs_\S+)\.(\S+).xls'
    for deFile in deFileList:
        if re.match(pattern,deFile):
            contrast = re.search(pattern,deFile).group(1)
    
            (degDict,geneNamesDict) = vertex(indir,deFile,contrast,outdir)
    
            (networkDict,vertexDict) = network(outdir,contrast,ppi,degDict,geneNamesDict)

            if contrast not in plotJson:
                plotJson[contrast] = {}
                 
            plotJson[contrast].update(vertexDict)
            plotJson[contrast].update(networkDict)
            if not vertexDict.get('nodes') and not networkDict.get('links'):
                message = {}
                message['messages'] = '比较组合未找到满足条件的PPI'
                plotJson[contrast].update(message)



    
    dataJson = {'plot_data':plotJson}
    resultJson = open(os.path.join(outdir,'data.json'),'w')
    resultJson.write(json.dumps(dataJson, indent=2,separators=(',', ':'),ensure_ascii=False))



if __name__ == '__main__':
    main()
