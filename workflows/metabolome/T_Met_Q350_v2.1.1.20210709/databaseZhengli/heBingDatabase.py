

import pandas as pd
import numpy as np

cpd_name = pd.read_csv("cpdid2cpd.txt",header=None,sep="\t")

ko_Clist = pd.read_csv("kegg_ko.Compound",header=None,sep="\t")


def getDfByCid(Cid,ko_Clist):
    koClist = ko_Clist[2]
    givDf = ko_Clist.loc[koClist.str.contains(Cid),]
    return givDf


#resultDf = pd.DataFrame()



with open("xxxxx_1.xls",'w') as ouf:
    for eachlines in cpd_name.values:
        Cid = eachlines[0]
        Cname = eachlines[1]
        conDf = getDfByCid(Cid,ko_Clist)
        #print(conDf)
        for eachdflines in conDf.values:
            aa = []    
            for each in eachdflines:
                aa.append(str(each))
            linecon = [Cid,Cname]+aa
            #print(linecon)
            outline = "\t".join(linecon)
            ouf.write(outline+"\n")

    # NrowConDf = conDf.shape[0]
    # CidCol = pd.Series([Cid]+[np.nan]*(NrowConDf-1))
    # print(CidCol)
    # nameCol = pd.Series([eachlines[1]]+[np.nan]*(NrowConDf-1))
    # conDf["cid"] = CidCol
    # conDf["name"] = nameCol
    # print(conDf)
    # resultDf = resultDf.append(conDf,ignore_index=True)
    # print(resultDf)


# resultDf.to_csv("xxxx.xls",sep='\t',index=None)
