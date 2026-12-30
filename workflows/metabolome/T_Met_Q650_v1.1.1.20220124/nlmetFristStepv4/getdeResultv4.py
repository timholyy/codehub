#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import argparse
import subprocess
import sys
import time
import glob
from collections import defaultdict
from getdeRest_model import *


def GetArgs():
    parser = argparse.ArgumentParser(description="pipeline for get del result")
    parser.add_argument('--wkdir',required=False,default='./demodata3',
                        help='the dir of rawdata which tobe analysis ')
    #parser.add_argument('--namelist',required=True,
    #                    help='the information of sample and group names')
    #parser.add_argument('--cutoff', required=False,default=0.6,
    #                    help=' the dir for outdata')
    args = parser.parse_args()
    return args


def Rt_dataframe_get(dirtool,pandastool,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    # 样品排序
    anaSequence = wkdir + "/Analysis sequence.xlsx"
    dfs = pd.read_excel(anaSequence,sheet_name=None,header=None)
    #sampleSequence = pandastool.read_xlsx(anaSequence, sheet_name="Amide", header=None)
    sampleSequence = dfs["Amide"]
    sampleSequence.columns = ["a","b"]
    #sampleSequencead = dfs["Amide"]
    #sampleSequencead = pandastool.read_xlsx(anaSequence, sheet_name="Amide", header=None)
    #sampleSequencead.columns = ["a","b"]

    # maker met QC RTs
    makerRtf = wkdir + "/RTs of RT-makers.xlsx"
    dfm = pd.read_excel(makerRtf,sheet_name=None,index_col=0,header=0)
    #makerRt = pandastool.read_xlsx(makerRt,sheet_name="Amide", index_col=0)
    makerRt = dfm["Amide"]
    Rtmaker = pd.DataFrame(makerRt.values.T,index=makerRt.columns,columns=makerRt.index)
    Rtmaker["name"] = Rtmaker.index

    #makerRtad = pandastool.read_xlsx(makerRt, sheet_name="Amide",index_col=0)
    #makerRtad = dfm["Amide"]
    #Rtmakerad = pd.DataFrame(makerRtad.values.T,index=makerRtad.columns,columns=makerRtad.index)
    #Rtmakerad["name"] = Rtmakerad.index

    # 合成需要maker的index表
    optimize_df = pd.merge(sampleSequence,Rtmaker,how="inner",left_on="b",right_on="name")
    #optimize_dfad = pd.merge(sampleSequencead,Rtmakerad,how="inner",left_on="b",right_on="name")
    # 循环每一个maker获取到拟合曲线
    # 如果maker的个数少于4个，则拟合成一天2项函数
    print(optimize_df)
    if(optimize_df.shape[0]<3):
        print(" the number makers less 3,so analysis exit")
        exit()
    elif(optimize_df.shape[0]==3):
        optimize_dict = optimize_line_a2(optimize_df)
        #optimize_dictad = optimize_line_a2(optimize_dfad)
    else:
        optimize_dict = optimize_line_a3(optimize_df)
        #optimize_dictad = optimize_line_a3(optimize_dfad)
    # 将拟合好的各个maker的系数输出
    outfn = wkdir+"/Equation_of_RT_variation.xls"
    #outfnad = wkdir+"/Equation_of_RT_variationad.xls"
    pd.DataFrame(optimize_dict).to_csv(outfn, sep="\t",encoding='utf_8')
    #pd.DataFrame(optimize_dictad).to_csv(outfnad, sep="\t",encoding='utf_8')
    # 得到met和maker之间的关系
    met2maker = wkdir + "/Relation of RT makers and metabolites.xlsx"
    dfmet = pd.read_excel(met2maker,sheet_name=None,header=0,index_col=None)
    met2maker = dfmet["Amide"]
    #met2maker = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    makerCmet_dict = get_makerCmet(met2maker)
    #met2makerad = dfmet["Amide"]
    #met2makerad = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    #makerCmet_dictad = get_makerCmet(met2makerad)
    # 获得相对差值
    allMetRt = wkdir + "/Original RT of all metabolites.xlsx"
    dfallmet = pd.read_excel(allMetRt,sheet_name=None,header=0,index_col=None)
    #allMetRt = pandastool.read_xlsx(allMetRt,sheet_name="AmideAmide")
    allMetRt = dfallmet["Amide"]
    derta_makerCmet_dict = get_derta_makerCmet(allMetRt,makerCmet_dict)

    #allMetRtad = pandastool.read_xlsx(allMetRt,sheet_name="Amide")
    #allMetRtad = dfallmet["Amide"]
    #derta_makerCmet_dictad = get_derta_makerCmet(allMetRtad,makerCmet_dictad)
    # 根据maker值得到全部样品的保留时间
    if(optimize_df.shape[0]==3):
        expresion_df = get_expersion2(sampleSequence,optimize_dict,derta_makerCmet_dict)
        #expresion_dfad = get_expersion2(sampleSequencead,optimize_dictad,derta_makerCmet_dictad)
    else:
        expresion_df = get_expersion3(sampleSequence,optimize_dict,derta_makerCmet_dict)
        #expresion_dfad = get_expersion3(sampleSequencead,optimize_dictad,derta_makerCmet_dictad)
    outfn2 = wkdir+"/RTs_of_all_metabolites_and_IS.xls"
    #outfnad2 = wkdir+"/RTs_of_all_metabolites_and_ISad.xls"
    expresion_df.to_csv(outfn2,sep="\t",encoding='utf_8')
    #expresion_dfad.to_csv(outfnad2,sep="\t",encoding='utf_8')
    return expresion_df#,expresion_dfad



def Rt_dataframe_getby_v2(dirtool,pandastool,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    ## RT for makeris
    makerisfile = wkdir + "/RTs of ISRT-markers.xlsx"
    dfmis = pd.read_excel(makerisfile,sheet_name=None,header=0,index_col=0)
    makeris = dfmis["Amide"]
    #makerisad = dfmis["Amide"]
    ## makeris rt Fvalue
    makerisrtfvalue = wkdir + "/Relation of ISRT markers and IS.xlsx"
    dfmfv = pd.read_excel(makerisrtfvalue,sheet_name=None,header=0)

    isrtfvalue = dfmfv["Amide"]
    #isrtfvaluead = dfmfv["Amide"]

    ############ 获取到 RT of all is in sample.
    print("开始获取is rt ")
    Rtallsampledf = getRtofAllsample(makeris,isrtfvalue)
    #Rtallsampledfad = getRtofAllsample(makerisad,isrtfvaluead)
    rtfn = wkdir+"/RT_of_all_IS_in_samples.xls"
    #rtfnad = wkdir+"/RT_of_all_IS_in_samplesad.xls"
    pd.DataFrame(Rtallsampledf).to_csv(rtfn, sep="\t",encoding='utf_8')
    #pd.DataFrame(Rtallsampledfad).to_csv(rtfnad, sep="\t",encoding='utf_8')

    # 得到met和maker之间的关系
    met2maker = wkdir + "/Relation of IS and metabolites.xlsx"
    dfmet = pd.read_excel(met2maker,sheet_name=None,header=0,index_col=None)
    met2maker = dfmet["Amide"]
    #met2maker = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    makerCmet_dict = get_makerCmet2(met2maker)
    #met2makerad = dfmet["Amide"]
    #met2makerad = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    #makerCmet_dictad = get_makerCmet2(met2makerad)

    # 获得相对差值
    allMetRt = wkdir + "/Original RT of all metabolites.xlsx"
    dfallmet = pd.read_excel(allMetRt,sheet_name=None,header=0,index_col=None)
    #allMetRt = pandastool.read_xlsx(allMetRt,sheet_name="Amide")
    allMetRt = dfallmet["Amide"]
    derta_makerCmet_dict = get_derta_makerCmet(allMetRt,makerCmet_dict)


    #allMetRtad = pandastool.read_xlsx(allMetRt,sheet_name="Amide")
    #allMetRtad = dfallmet["Amide"]
    #derta_makerCmet_dictad = get_derta_makerCmet(allMetRtad,makerCmet_dictad)
    # 根据maker值得到全部样品的保留时间
    expresion_df = get_expersion4(Rtallsampledf,derta_makerCmet_dict)
    #expresion_dfad = get_expersion4(Rtallsampledfad,derta_makerCmet_dictad)
    outfn2 = wkdir+"/RTs_of_all_metabolites_and_IS.xls"
    #outfnad2 = wkdir+"/RTs_of_all_metabolites_and_ISad.xls"
    expresion_df.to_csv(outfn2,sep="\t",encoding='utf_8')
    #expresion_dfad.to_csv(outfnad2,sep="\t",encoding='utf_8')
    return expresion_df#,expresion_dfad

def Rt_dataframe_getby_v3(dirtool,pandastool,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    ## RT for makeris
    makerisfile = wkdir + "/RTs of allISRT-markers.xlsx"
    dfmis = pd.read_excel(makerisfile,sheet_name=None,header=0,index_col=0)
    Rtallsampledf = dfmis["Amide"]
    #Rtallsampledfad = dfmis["Amide"]
    ## makeris rt Fvalue
    # makerisrtfvalue = wkdir + "/Relation of ISRT markers and IS.xlsx"
    # dfmfv = pd.read_excel(makerisrtfvalue,sheet_name=None,header=0)

    # isrtfvalue = dfmfv["Amide"]
    # isrtfvaluead = dfmfv["Amide"]

    ############ 获取到 RT of all is in sample.
    # print("开始获取is rt ")
    # Rtallsampledf = getRtofAllsample(makeris,isrtfvalue)
    # Rtallsampledfad = getRtofAllsample(makerisad,isrtfvaluead)
    # rtfn = wkdir+"/RT_of_all_IS_in_samples.xls"
    # rtfnad = wkdir+"/RT_of_all_IS_in_samplesad.xls"
    # pd.DataFrame(Rtallsampledf).to_csv(rtfn, sep="\t")
    # pd.DataFrame(Rtallsampledfad).to_csv(rtfnad, sep="\t")

    # 得到met和maker之间的关系
    met2maker = wkdir + "/Relation of IS and metabolites.xlsx"
    dfmet = pd.read_excel(met2maker,sheet_name=None,header=0,index_col=None)
    met2maker = dfmet["Amide"]
    #met2maker = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    makerCmet_dict = get_makerCmet2(met2maker)
    #met2makerad = dfmet["Amide"]
    #met2makerad = pandastool.read_xlsx(met2maker,sheet_name="Amide")
    #makerCmet_dictad = get_makerCmet2(met2makerad)

    # 获得相对差值
    allMetRt = wkdir + "/Original RT of all metabolites.xlsx"
    dfallmet = pd.read_excel(allMetRt,sheet_name=None,header=0,index_col=None)
    #allMetRt = pandastool.read_xlsx(allMetRt,sheet_name="Amide")
    allMetRt = dfallmet["Amide"]
    derta_makerCmet_dict = get_derta_makerCmet(allMetRt,makerCmet_dict)


    #allMetRtad = pandastool.read_xlsx(allMetRt,sheet_name="Amide")
    #allMetRtad = dfallmet["Amide"]
    #derta_makerCmet_dictad = get_derta_makerCmet(allMetRtad,makerCmet_dictad)
    # 根据maker值得到全部样品的保留时间
    expresion_df = get_expersion4(Rtallsampledf,derta_makerCmet_dict)
    #expresion_dfad = get_expersion4(Rtallsampledfad,derta_makerCmet_dictad)
    outfn2 = wkdir+"/RTs_of_all_metabolites_and_IS.xls"
    #outfnad2 = wkdir+"/RTs_of_all_metabolites_and_ISad.xls"
    expresion_df.to_csv(outfn2,sep="\t",encoding='utf_8')
    #expresion_dfad.to_csv(outfnad2,sep="\t",encoding='utf_8')
    return expresion_df#,expresion_dfad





def peak_high_get(dirtool,pandastool,Rt_dataframe,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    sample_peakhigh = wkdir+"/Metabolite peak heights of all samples.xlsx"
    dfsample = pd.read_excel(sample_peakhigh,sheet_name=None,usecols=["file name","metabolite name","rtAtPeakTop","intensityAtLeftPeakEdge","intensityAtRightPeakEdge","intensityAtPeakTop"],header=0,index_col=None)
    #samplepeak = pandastool.read_xlsx(sample_peakhigh,sheet_name="Amide",usecols=["file name","metabolite name","rtAtPeakTop","intensityAtLeftPeakEdge","intensityAtRightPeakEdge","intensityAtPeakTop"])
    samplepeak = dfsample["Amide"]
    #samplepeakad = pandastool.read_xlsx(sample_peakhigh,sheet_name="Amide",usecols=["file name","metabolite name","rtAtPeakTop","intensityAtLeftPeakEdge","intensityAtRightPeakEdge","intensityAtPeakTop"])
    #samplepeakad = dfsample["Amide"]
    abspeak = get_abspeak2(Rt_dataframe,samplepeak)
    #abspeakad = get_abspeak2(Rt_dataframead,samplepeakad)
    outfn = wkdir+"/Peak_height_of_metabolites_and_IS_in_all_samples.xls"
    #outfnad = wkdir+"/Peak_height_of_metabolites_and_IS_in_all_samplesad.xls"
    abspeak.to_csv(outfn,sep="\t",encoding='utf_8')
    #abspeakad.to_csv(outfnad,sep="\t",encoding='utf_8')
    # 获取到IS的数据，IS.xls
    ISalldf = abspeak#.append(abspeakad)
    QCdf = ISalldf[["QC" in i for i in ISalldf["file name"]]]
    QCdf = QCdf[[i.startswith("IS") for i in QCdf["metabolite name"]]]
    QCset=set(QCdf["file name"])
    newheader = list(QCset)
    ISdf = pd.DataFrame()
    for each in QCset:
        eachdf = QCdf.loc[[i== each for i in QCdf["file name"]],["file name","metabolite name","intensityAtPeakTop"]]
        eachdf.index= eachdf["metabolite name"]
        ISdf[each] = eachdf["intensityAtPeakTop"]
    ISRSD = getRSD(ISdf)
    ISdf["name"] = ISdf.index
    ISdf = ISdf[["name"]+newheader]
    ISdf ["QCRSD"] = ISRSD
    ISdf.to_csv(wkdir+"/IS.xls",sep="\t",index=None,encoding='utf_8')
    return abspeak#,abspeakad

def met_density_get(dirtool,pandastool,peak_high_abs_df,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    metISf = wkdir + "/Relation of IS and metabolites.xlsx"
    metISdf = pandastool.read_xlsx(metISf, usecols=["metabolite name", "IS Name"])
    calibarf = wkdir + "/linear.xlsx"
    calibardf = pandastool.read_xlsx(calibarf)
    Quantificationdf = get_density(peak_high_abs_df,metISdf,calibardf)
    outfn = wkdir+"/Quantification_result.xls"
    Quantificationdf.to_csv(outfn,sep="\t",encoding='utf_8')
    return Quantificationdf

def met_dandian_get(dirtool,pandastool,peak_high_abs_df,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    metISf = wkdir + "/Relation of IS and metabolites.xlsx"
    #dfmetis = pd.read_excel(metISf,sheet_name=None,header=0,index_col=None,usecols=["metabolite name", "IS Name","con(IS)","feator"])
    # v2版 有所改动！
    dfmetis = pd.read_excel(metISf,sheet_name=None,header=0,index_col=None,usecols=["metabolite name", "IS Name","con(IS)","factor"])
    #metISdf = pandastool.read_xlsx(metISf,sheet_name="Amide", usecols=["metabolite name", "IS Name","con(IS)","feator"])
    metISdf = dfmetis["Amide"]
    #metISdfad = pandastool.read_xlsx(metISf,sheet_name="Amide", usecols=["metabolite name", "IS Name","con(IS)","feator"])
    #metISdfad = dfmetis["Amide"]
    #calibarf = wkdir + "/linear.xlsx"
    #calibardf = pandastool.read_xlsx(calibarf)
    Quantificationdf = get_dandianDensity(peak_high_abs_df,metISdf)
    #Quantificationdfad = get_dandianDensity(peak_high_abs_dfad,metISdfad)
    outfn = wkdir+"/Quantification_result.xls"
    #outfnad = wkdir+"/Quantification_resultad.xls"
    Quantificationdf.to_csv(outfn,sep="\t",encoding='utf_8')
    #Quantificationdfad.to_csv(outfnad,sep="\t",encoding='utf_8')
    return Quantificationdf#,Quantificationdfad


def get_result_file(dirtool,pandastool,Quantificationdf,args):
    wkdir = dirtool.need_full_path(args.wkdir)
    modelfile = wkdir + "/Relation of metabolite name vs final metabolite name vs metabolite class.xlsx"
    dfmofi = pd.read_excel(modelfile,sheet_name=None,header=0,index_col=None,)
    #modeldf = pandastool.read_xlsx(modelfile,sheet_name="Amide")
    modeldf = dfmofi["Amide"]
    #modeldfad = pandastool.read_xlsx(modelfile,sheet_name="Amide")
    #modeldfad = dfmofi["Amide"]
    #Quantificationdf["fileName"] = [x.strip("_q") for x in Quantificationdf.index]
    Quantificationdf["fileName"] = [x.strip(" ") for x in Quantificationdf.index]
    #Quantificationdfad["fileName"] = [x.strip("_q") for x in Quantificationdfad.index]
    #Quantificationdfad["fileName"] = [x.strip(" ") for x in Quantificationdfad.index]
    #Quantificationdfad["fileName"] = Quantificationdfad.index

    resultdf = pd.merge(modeldf,Quantificationdf,how="inner",left_on="metabolite name ",right_on = "fileName")

    resultdf.to_csv(wkdir+"/file_1.xls",sep="\t",encoding='utf_8')
    #resultdfad = pd.merge(modeldfad,Quantificationdfad,how="inner",left_on="metabolite name ",right_on = "fileName")
    #resultdfad.to_csv(wkdir+"/file_2.xls",sep="\t",encoding='utf_8')
    #resultdf = resultdf.append(resultdfad)
    del resultdf["metabolite name "]
    #del resultdf["fileName"]
    colnames = resultdf.columns
    qcmaker = colnames.str.contains("QC-maker")
    resultdf = resultdf.loc[:,list(np.bitwise_not(qcmaker))]
    QCdata = resultdf.loc[:,list(resultdf.columns.str.contains('QC'))]
    QCRSD = getRSD(QCdata)
    #resultdf 插入 rsd列 
    resultdf.fileName = QCRSD
    resultdf.rename(columns={"fileName":"QC RSD"},inplace=True) #data.rename(columns={'open': 'open_price'}, inplace=True)
    #根据 wight.xlsx 文件获得最终结果
    wightdf = pd.read_excel(wkdir+"/Weight.xlsx",header=0,index_col=None)
    #wightdf = wightdf.T
    resultdf = cutWight(wightdf,resultdf)
    resultdf.to_csv(wkdir+"/file10.xls",sep="\t",index=None,encoding='utf_8')

    print("#################   over   ################")

def cutWight(wightdf,resultdf):
    for eachline in wightdf.values:
        #eachline = eachline[np.bitwise_not(np.isnan(eachline))]
        eachline = eachline[eachline == eachline]
        samplename = eachline[0]
        wig = eachline[1]
        resultdf[samplename] = resultdf[samplename]/wig
    return resultdf


def getRSD(datadf):
    rsdlist = []
    for rowdata in datadf.values:
        notnan = rowdata[rowdata==rowdata]
        sdd = np.std(notnan)
        means = np.mean(notnan)
        rsd = sdd/means
        rsdlist.append(rsd)
    return rsdlist



def main():
    args = GetArgs()
    dirtool = dir_tools()
    pandastool = pandas_tools()
    # 各代谢和maker IS 的Rt
    #Rt_dataframe,Rt_dataframead = Rt_dataframe_get(dirtool,pandastool,args)
    # 第二版其实就是改变上面的函数。
    #Rt_dataframe,Rt_dataframead = Rt_dataframe_getby_v3(dirtool,pandastool,args)
    Rt_dataframe = Rt_dataframe_getby_v3(dirtool,pandastool,args)
    # 各代谢在样本中的峰高值
    #peak_high_abs_df,peak_high_abs_dfad = peak_high_get(dirtool,pandastool,Rt_dataframe,Rt_dataframead,args)
    peak_high_abs_df = peak_high_get(dirtool,pandastool,Rt_dataframe,args)
    # 在浓度标曲的帮助下获得各代谢在各样本中的浓度值
    #Quantificationdf = met_density_get(dirtool,pandastool,peak_high_abs_df,args)
    # 使用单点法，实现IS定量   c = h(met)/h(is) * cis * factor
    #Quantificationdf,Quantificationdfad = met_dandian_get(dirtool,pandastool,peak_high_abs_df,peak_high_abs_dfad,args)
    Quantificationdf = met_dandian_get(dirtool,pandastool,peak_high_abs_df,args)
    # 生成附件1.xlsx文件
    #get_result_file(dirtool,pandastool,Quantificationdf,Quantificationdfad,args)
    get_result_file(dirtool,pandastool,Quantificationdf,args)


if __name__ == '__main__':
    main()
