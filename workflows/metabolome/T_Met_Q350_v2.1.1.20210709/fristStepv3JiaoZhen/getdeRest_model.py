#!/usr/bin/env python
# -*- coding: utf-8 -*-
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import optimize
from collections import defaultdict


def changePeakHigh1(peak_high_abs_df,peakhighFile):
    peakhigh = pd.read_csv(peakhighFile,sep="\t",index_col=0)
    newdf = pd.DataFrame()
    for eachline in peak_high_abs_df.values:
        try:
            getvalue = peakhigh.loc[eachline[4],eachline[0]]
            eachline[2] = getvalue
            newdf = newdf.append(pd.Series(eachline),ignore_index=False)
        except:
            newdf = newdf.append(pd.Series(eachline),ignore_index=False)
            pass
    return newdf

def changePeakHigh(peak_high_abs_df,peakhighFile):
    peakhigh = pd.read_csv(peakhighFile,sep="\t",index_col=0)
    for i in np.arange(peak_high_abs_df.shape[0]):
        try:
            getvalue = peakhigh.loc[peak_high_abs_df.iloc[i,4],peak_high_abs_df.iloc[i,0]]
            peak_high_abs_df.iloc[i,2] = getvalue
            print("chenggong")
        except:
            print("shibai")
            pass
    return peak_high_abs_df


def getRtofAllsample(makeris,isrtfvalue):
    fvalue_dict = {}
    for each in isrtfvalue.values:
        fvalue_dict[each[0]] = [each[1],each[3]]
    dert_makeris = makeris.copy()  # 是否可以考虑 转置
    for each in dert_makeris.index:
        dert_makeris.loc[[each]] = dert_makeris.loc[[each]] - fvalue_dict[each][0]
    # 得到 ismaker 的dert 数据框。
    # 其他is的理论值，加上相应的ismaker的行，就是实际的is的rt
    preindex = list(makeris.index.values)
    #print(preindex)
    for each in fvalue_dict.keys():
        if each not in makeris.index:
            #print(each)
            makeris = makeris.append(dert_makeris.loc[[fvalue_dict[each][1]]] + fvalue_dict[each][0])
            preindex.append(each)
        else:
            pass
    makeris.index = preindex
    return makeris

def get_density(peak_high_abs_df,metISdf,calibardf):
    def get_density_equation(eachmet,calibardf,metdf):
        def f_1(x, a, b, c, d):
            return a * x ** 3 + b * x ** 2 + c * x + d
        nrow = calibardf.shape[0]
        union = calibardf.iloc[nrow-1][0]
        calibardf = calibardf.iloc[0:nrow-1,:]
        caldf = calibardf[["name", eachmet]]
        metdf.index = np.arange(metdf.shape[0])
        combindf = pd.merge(metdf, caldf, left_on="file name", right_on="name", how="inner")
        a, b, c, d = optimize.curve_fit(f_1, combindf["rat"], combindf[eachmet])[0]
        return a,b,c,d
    # Quantification_result 定义：
    Quantificationdf = pd.DataFrame()
    # 每个is中包括的met 字典
    ISmetdict = defaultdict(set)
    ISs = set(metISdf["IS Name"])
    for eachIS in ISs:
        getdf = metISdf[metISdf["IS Name"]==eachIS]
        mets = set(getdf["metabolite name"])
        ISmetdict[eachIS] = mets
    # 循环每一个is ，获取对应的is在峰高表中全部物种的峰面积
    for eachIS in ISs:
        ISdf = peak_high_abs_df[peak_high_abs_df["metabolite name"]==eachIS]
        if ISdf.shape[0] > 0:
            ISdf.index = ISdf["file name"]
        # 循环IS下的每一个met ，获取对应的met在逢高表中全部物种的峰面积
            for eachmet in ISmetdict[eachIS]:
                metdf = peak_high_abs_df[peak_high_abs_df["metabolite name"]==eachmet]
                if metdf.shape[0] > 0:
                    metdf.index = metdf["file name"]
                    metdf["rat"] = metdf.intensityAtPeakTop/ISdf.intensityAtPeakTop
                    #metdf.index = metdf["file name"]
                    # 根据C 样本中的rat和浓度的关系，获取到改met在所有样本中的浓度值
                    # 1 获取到浓度方程式
                    if eachmet in calibardf.columns:
                        a,b,c,d = get_density_equation(eachmet,calibardf,metdf)
                        metdf.index = metdf["file name"]
                        x = metdf["rat"]
                        x.index = metdf.index
                        y = a*x**3+b*x**2+c*x+d
                        #metdf["density"] = y
                        Quantificationdf[eachmet] = y
    Quantificationdf = pd.DataFrame(Quantificationdf.values.T, index=Quantificationdf.columns, columns=Quantificationdf.index)
    return Quantificationdf

def getdingliang_for_allmet(eachSample,metISdf,peak_high_abs_df):
    eachSampleDf = peak_high_abs_df.loc[peak_high_abs_df["file name"] == eachSample,]
    index_pre = []
    dingliang_pre = []
    for eachrow in metISdf.values:
        try:
            #metPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[0]+"_q",].intensityAtPeakTop
            metPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[0],].intensityAtPeakTop
            metPeaklist.index = np.arange(len(metPeaklist))
            metPeak = metPeaklist[0]
        except:
            print(eachrow[0]+"_q has not get value")
            continue
        try:
            #isPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[1]+"_q",].intensityAtPeakTop
            isPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[1],].intensityAtPeakTop
            isPeaklist.index = np.arange(len(isPeaklist))
            isPeak = isPeaklist[0]
        except:
            print(eachrow[1]+"_q has not get the  is value")
            continue
        ################ 找问题，用上面代码实现
        # print("5555555555555555")
        # print(eachrow[0])
        # metPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[0],].intensityAtPeakTop
        # metPeaklist.index = np.arange(len(metPeaklist))
        # print("----------------")
        # print(metPeaklist)
        # metPeak = metPeaklist[0]
        # isPeaklist = eachSampleDf.loc[eachSampleDf["metabolite name"]==eachrow[1],].intensityAtPeakTop
        # isPeaklist.index = np.arange(len(isPeaklist))
        # isPeak = isPeaklist[0]
        #################
        cis = eachrow[2]
        feator = eachrow[3]
        dingliangPeak = (metPeak/isPeak)*cis*200/feator
        index_pre.append(eachrow[0])
        dingliang_pre.append(dingliangPeak)

    sample_met_dinglianglist = pd.Series(dingliang_pre,index=index_pre)
    return sample_met_dinglianglist


def get_dandianDensity(peak_high_abs_df,metISdf):
    # Quantification_result 定义：
    Quantificationdf = pd.DataFrame()
    # 获取到全部的样本个数：

    sampleList = set(peak_high_abs_df["file name"])

    # 循环每个样本，生成相应的行，（列名是代谢物）
    for eachSample in sampleList:
 
        # 循环每一个代谢物，生成该样本的代谢定量结果
        sample_met_dinglianglist = getdingliang_for_allmet(eachSample,metISdf,peak_high_abs_df)
        Quantificationdf[eachSample] = sample_met_dinglianglist
    #Quantificationdf = pd.DataFrame(Quantificationdf.values.T, index=Quantificationdf.columns, columns=Quantificationdf.index)
    return Quantificationdf



def get_abspeak(Rt_dataframe,samplepeak):
    #samplepeak = samplepeak["file name","metabolite name","rtAtPeakTop","intensityAtPeakTop"]
    #Rt_dataframe.index = Rt_dataframe.b
    # 相同样本相同met的峰高值差值
    samplepeak[samplepeak=="N.D."] = np.nan
    df1 = samplepeak.groupby(["file name", "metabolite name"])
    df2 = pd.DataFrame()
    for a,b in df1:
        #print(a)
        ## try 最终版，如果要进行测试，使用非try
        try:
            #b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1].rstrip("_q")])
            # 如果不需要删除_q
            b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1]])
            df2 = df2.append(b,ignore_index=True)
        except:
            print(a[0]+"  "+a[1]+"     hsa error!")
            ################################################
        # b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1]])
        # df2 = df2.append(b,ignore_index=True)
    # 逢高差值再次分组
    df3 = df2.groupby(["file name", "metabolite name"])
    df4  = pd.DataFrame()
    for a,b in df3:
        getvalue = b.rtAtPeakTopDerT.abs().min()
        if getvalue < 0.5:
            # 获取最接近的行值
            getdf = b.iloc[list(b.rtAtPeakTopDerT.abs()).index(getvalue)]
            #df4 = df4.append(getdf,ignore_index=True)
            # 添加信道比的选项
            FenMu = getdf.intensityAtLeftPeakEdge+getdf.intensityAtRightPeakEdge
            if FenMu == 0:
                FenMu += 1
            signalRat = 2*getdf.intensityAtPeakTop/FenMu
            if(signalRat <2 ):
                getdf = pd.Series({"file name":a[0],"metabolite name":a[1],"rtAtPeakTop":np.nan,"intensityAtLeftPeakEdge":np.nan,"intensityAtRightPeakEdge":np.nan,"intensityAtPeakTop":np.nan,"rtAtPeakTopDerT":np.nan})
        else:
            getdf = pd.Series({"file name":a[0],"metabolite name":a[1],"rtAtPeakTop":np.nan,"intensityAtLeftPeakEdge":np.nan,"intensityAtRightPeakEdge":np.nan,"intensityAtPeakTop":np.nan,"rtAtPeakTopDerT":np.nan})
        df4 = df4.append(getdf, ignore_index=True)

    #df3 = df3.filter(lambda df:abs(df.rtAtPeakTop)<0.5)
    #print(df4.head())
    # try:
    #     df2 = df1.apply(lambda df:df.rtAtPeakTop-Rt_dataframe.iloc[df["file name"][0],df["metabolite name"][0]])
    #     print(df2.head())
    # except:
    #     print("xxxx")
    return df4


def get_abspeak2(Rt_dataframe,samplepeak):
    # 相同样本相同met的峰高值差值
    samplepeak[samplepeak=="N.D."] = np.nan
    df1 = samplepeak.groupby(["file name", "metabolite name"])
    df2 = pd.DataFrame()
    for a,b in df1:
        try:
            #b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1].rstrip("_q")])
            # 如果不需要删除_q
            b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1]])
            df2 = df2.append(b,ignore_index=True)
        except:
            print(a[0]+"  "+a[1]+"     hsa error!")
            ################################################
        # b["rtAtPeakTopDerT"] = b["rtAtPeakTop"].astype("float")  - float(Rt_dataframe.loc[a[0],a[1]])
        # df2 = df2.append(b,ignore_index=True)
    # 逢高差值再次分组
    df3 = df2.groupby(["file name", "metabolite name"])
    df4  = pd.DataFrame()
    for a,b in df3:
        #getvalue = b.rtAtPeakTopDerT.abs().min()
        # 获取满足条件的数据框
        getdf = b.loc[((b.rtAtPeakTopDerT<0.5)|(b.rtAtPeakTopDerT>-0.5))&(b.intensityAtPeakTop>800),]
        if getdf.shape[0]>0:
            # 选择峰最高的值
            getdf = getdf.iloc[list(getdf.intensityAtPeakTop).index(getdf.intensityAtPeakTop.max())]
            # 添加信道比的选项
            FenMu = getdf.intensityAtLeftPeakEdge+getdf.intensityAtRightPeakEdge
            if FenMu == 0:
                FenMu += 1
            signalRat = 2*getdf.intensityAtPeakTop/FenMu
            if(signalRat <3 ):
                getdf = pd.Series({"file name":a[0],"metabolite name":a[1],"rtAtPeakTop":np.nan,"intensityAtLeftPeakEdge":np.nan,"intensityAtRightPeakEdge":np.nan,"intensityAtPeakTop":np.nan,"rtAtPeakTopDerT":np.nan})
        else:
            getdf = pd.Series({"file name":a[0],"metabolite name":a[1],"rtAtPeakTop":np.nan,"intensityAtLeftPeakEdge":np.nan,"intensityAtRightPeakEdge":np.nan,"intensityAtPeakTop":np.nan,"rtAtPeakTopDerT":np.nan})
        df4 = df4.append(getdf, ignore_index=True)
    return df4







def get_expersion4(Rtallsampledf,derta_makerCmet_dict):
    print(Rtallsampledf.index)
    TRtallsampledf = Rtallsampledf.T
    print(derta_makerCmet_dict.keys())
    for each in derta_makerCmet_dict.keys():
        print(each)
        print("==================")
        met_rt_dict = derta_makerCmet_dict[each]
        for eachmet in met_rt_dict.keys():
            print(eachmet)
            dert_value = met_rt_dict[eachmet]
            TRtallsampledf[eachmet] = TRtallsampledf[each] + dert_value
            #Rtallsampledf = Rtallsampledf.append(Rtallsampledf.loc[[each]]+dert_value,ignore_index=True)
    return TRtallsampledf



def get_expersion3(sampleSequence,optimize_dict,derta_makerCmet_dict):
    # 样本顺序，maker的系数，met相对保留时间
    for maker,optimize in optimize_dict.items():
        a,b,c,d = optimize
        x = sampleSequence["a"]
        y = a*x**3+b*x**2+c*x+d
        sampleSequence[maker] = y
        for met,derta in derta_makerCmet_dict[maker].items():
            z = y + derta
            sampleSequence[met] = z
    return sampleSequence

def get_expersion2(sampleSequence,optimize_dict,derta_makerCmet_dict):
    # 样本顺序，maker的系数，met相对保留时间
    for maker,optimize in optimize_dict.items():
        a,b,c = optimize
        x = sampleSequence["a"]
        y = a*x**2+b*x+c
        sampleSequence[maker] = y
        for met,derta in derta_makerCmet_dict[maker].items():
            z = y + derta
            sampleSequence[met] = z
    return sampleSequence

def get_derta_makerCmet(allMetRt,makerCmet_dict):
    Rt_dict = {}
    derta_makerCmet_dict = defaultdict(dict)
    for eachrow in allMetRt.values:
        Rt_dict[eachrow[0]] = eachrow[1]
    for a,b in makerCmet_dict.items():
        # a 是 maker b 是metlist
        flag = Rt_dict[a]
        for eachmet in b:
            try:
                relativa_RT = Rt_dict[eachmet]-flag # 取到了代谢物与maker的绝对值。 met 比 is多出来的。
                derta_makerCmet_dict.setdefault(a,{})[eachmet]=relativa_RT
            except:
                print("%s havn't get the Rt"%eachmet)
                continue
            # print(Rt_dict.keys())
            # relativa_RT = Rt_dict[eachmet]-flag # 取到了代谢物与maker的绝对值。
            # derta_makerCmet_dict.setdefault(a,{})[eachmet]=relativa_RT
    return derta_makerCmet_dict

def get_makerCmet(df):
    makerCmet_dict = defaultdict(set)
    makers = set(df["maker"])
    for eachmaker in makers:
        getdf = df[df.maker == eachmaker]
        mets = set(getdf["metabolite name"])
        makerCmet_dict[eachmaker] = mets
    return  makerCmet_dict

def get_makerCmet2(df):
    makerCmet_dict = defaultdict(set)
    makers = set(df["IS Name"])
    for eachmaker in makers:
        getdf = df[df["IS Name"] == eachmaker]
        mets = set(getdf["metabolite name"])
        makerCmet_dict[eachmaker] = mets
    return  makerCmet_dict




def optimize_line_a3(df):
    def f_1(x,a,b,c,d):
        return a*x**3+b*x**2+c*x+d
    result_dict = defaultdict(list)
    columns = df.columns
    for eachcol in columns[2:-1]:
        x0 = df["a"]
        y0 = df[eachcol]

    #plt.figure()
    # 拟合点
    #x0 = [75, 70, 65, 60, 55, 50, 45, 40, 35, 30]
    #y0 = [22.44, 22.17, 21.74, 21.37, 20.92, 20.67, 20.32, 20.05, 19.84, 19.59]
    # 绘制散点
    #plt.scatter(x0[:], y0[:], 3, "red")
    # 直线拟合与绘制
        a,b,c,d = optimize.curve_fit(f_1, x0, y0)[0]
        result_dict[eachcol] = [a,b,c,d]


    return result_dict
    # x1 = np.arange(30, 75, 0.01)  # 30和75要对应x0的两个端点，0.01为步长
    # y1 = a*x1**3+b*x1**2+c*x1+d
    # plt.plot(x1, y1, "blue")
    # plt.title(" ")
    # plt.xlabel('t')
    # plt.ylabel('Mt/g')
    # plt.show()

def optimize_line_a2(df):
    def f_2(x,a,b,c):
        return a*x**2+b*x+c
    result_dict = defaultdict(list)
    columns = df.columns
    for eachcol in columns[2:-1]:
        x0 = df["a"]
        y0 = df[eachcol]

    #plt.figure()
    # 拟合点
    #x0 = [75, 70, 65, 60, 55, 50, 45, 40, 35, 30]
    #y0 = [22.44, 22.17, 21.74, 21.37, 20.92, 20.67, 20.32, 20.05, 19.84, 19.59]
    # 绘制散点
    #plt.scatter(x0[:], y0[:], 3, "red")
    # 直线拟合与绘制
        a,b,c = optimize.curve_fit(f_2, x0, y0)[0]
        result_dict[eachcol] = [a,b,c]
    return result_dict
    # x1 = np.arange(30, 75, 0.01)  # 30和75要对应x0的两个端点，0.01为步长
    # y1 = a*x1**3+b*x1**2+c*x1+d
    # plt.plot(x1, y1, "blue")
    # plt.title(" ")
    # plt.xlabel('t')
    # plt.ylabel('Mt/g')
    # plt.show()







class pandas_tools(object):
    def __init__(self):
        self.name = "pandas_tools"
        self.des = "the tool for read file with pandas and deal it !"
    def read_xlsx(self,file,sheet_name = 0,usecols=False,header=0,index_col=None):
        if not usecols:
            df = pd.read_excel(file,sheet_name = sheet_name,header=header,index_col = index_col)
        else:
            df = pd.read_excel(file,sheet_name = sheet_name,usecols=usecols,header=header,index_col=index_col)
        return df

##----------------------------------------------------
class dir_tools(object):
    def __init__(self):
        self.name = "dir_tools"
        self.list = "full_path;binpath"
    def full_path(self,dir):
        dirs = os.path.abspath(dir)
        if not os.path.exists(dirs):
            os.makedirs(dirs)
        return dirs
    def need_full_path(self,file):
        dirs = os.path.abspath(file)
        if not os.path.exists(dirs):
            print ("there is not %s ,please check it !" % dirs)
            exit()
        return dirs
    def binpath(self):
        binpath = sys.path[0]+"/bin/"
        return binpath
    def all_file(self,dir):
        for a,b,c in os.walk(dir):
            if a == dir:
                all_file = c
                return all_file
    def all_fileanddir(self,dir):
        getlist = os.listdir(dir)
        return getlist

