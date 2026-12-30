#!/usr/bin/python
# -*- coding: UTF-8 -*-
import os
import re
import sys
import shutil
import xlrd
import pandas as pd


def KEGGmove(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if ('xlsx' in dd) or ('pdf' in dd) or ('png' in dd) or ('备注' in dd):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))
    if os.path.exists(os.path.join(fdir, 'map')):
        try:
            shutil.copytree(os.path.join(fdir, 'map'), os.path.join(rdir, 'map'))
        except:
            pass
    if os.path.exists(os.path.join(fdir, 'up')):
        try:
            shutil.copytree(os.path.join(fdir, 'up'), os.path.join(rdir, 'up'))
        except:
            pass
    if os.path.exists(os.path.join(fdir, 'down')):
        try:
            shutil.copytree(os.path.join(fdir, 'down'), os.path.join(rdir, 'down'))
        except:
            pass


def motifmove(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    if '备注.txt' in os.listdir(fdir):
        shutil.copyfile(os.path.join(fdir, '备注.txt'), os.path.join(rdir, '备注.txt'))
    else:
        for dd in os.listdir(fdir):
            if ('docx' in dd) or ('pdf' in dd) or re.match("motif.+\.png",
                                                           dd) or dd == 'motif.txt' or dd == 'motif_detail.txt':
                shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))
        if not os.path.exists(os.path.join(rdir, 'motif_image')):
            os.makedirs(os.path.join(rdir, 'motif_image'))
            for dd in os.listdir(fdir):
                if re.match(".{15}\.png", dd):
                    shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, 'motif_image', dd))


def cluster_move(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if 'cluster' in dd:
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))


def file_move(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if ('xlsx' in dd) or ('pdf' in dd) or ('png' in dd):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))


def ppi_move(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if dd == 'PPI analysis by gene name':
            try:
                shutil.copytree(os.path.join(fdir, 'PPI analysis by gene name'), os.path.join(rdir, 'PPI analysis by gene name'))
            except:
                pass
        if ('xlsx' in dd) or re.match("(Cluster_\d\.png)|(ppi\.png)|(Module.+\.png)", dd) or ('degree' in dd) or ('p2p_list' in dd) or ('string_interactions' in dd) or ('备注' in dd):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))


def qc_move(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if ('Mass_Error' in dd) or ('mass_error' in dd) or ('MassError' in dd) or ('PeptideScore' in dd) or ('Ratio_Distribution' in dd) or ('Score_Distribution' in dd):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))

def dia_qc_move(fdir, rdir, check_file):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    if check_file:
        for dd in os.listdir(fdir):
            if ('data points per peak' in dd) or ('peak capacity' in dd) or ('iRT' in dd):
                shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))
    else:
        for dd in os.listdir(fdir):
            if ('QC_CV' in dd) or  ('correlation' in dd) or  ('CV' in dd):
                shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))


def decription_move(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if ('Molecular_Weight' in dd) or ('Peptide_Length' in dd) or ('Peptide_Count' in dd) or ('Peptide_Length' in dd) or ('Sequence_Coverage' in dd) or ('pI_Distribution' in dd):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))


def dia_deepcopy(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if os.path.isfile(os.path.join(fdir,dd)):
            shutil.copyfile(os.path.join(fdir, dd), os.path.join(rdir, dd))
        else:
            shutil.copytree(os.path.join(fdir, dd), os.path.join(rdir,dd))


def dia_deepcopy_dir(fdir, rdir):
    if not os.path.exists(rdir):
        os.makedirs(rdir)
    for dd in os.listdir(fdir):
        if os.path.isdir(os.path.join(fdir, dd)):
            shutil.copytree(os.path.join(fdir, dd), os.path.join(rdir, dd))


def create_dir(path):
    if not os.path.exists(path):
        os.makedirs(path)
    return path


def copytopath(oldpath, targetfiles, newpath):
    if not os.path.exists(newpath):
        os.makedirs(newpath)
    for targetfile in targetfiles:
        if os.path.exists(os.path.join(oldpath, targetfile)):
            shutil.copyfile(os.path.join(oldpath, targetfile), os.path.join(newpath, targetfile))


def diff_function(path, num, function_path, dif_path, type = "o"):
    files = os.listdir(path)
    if num == 1:
        motif_path = create_dir(os.path.join(function_path, '3-3-1保守基序分析'))
        motifmove(os.path.join(path, 'motif'), os.path.join(motif_path, 'All_Motif'))
    for d in files:
        di = os.path.join(path, d)
        if os.path.isdir(di) and os.path.exists(os.path.join(di, 'diff_list.txt')):
            if os.path.exists(os.path.join(di, 'motif')):
                if os.path.exists(os.path.join(di, 'motif/motif.txt')):
                    motifmove(os.path.join(di, 'motif'), os.path.join(motif_path, d + '_Motif'))
                else:
                    for ud in os.listdir(os.path.join(di, 'motif')):
                        motifmove(os.path.join(di, 'motif', ud), os.path.join(motif_path, d + '_Motif', ud))
        if os.path.exists(os.path.join(di, 'differential_expression.png')):
            shutil.copyfile(os.path.join(di, 'differential_expression.png'),
                            os.path.join(dif_path, '3-2-3差异蛋白箱线图', d + '_differential_expression.png'))
            shutil.copyfile(os.path.join(di, 'differential_expression.pdf'),
                            os.path.join(dif_path, '3-2-3差异蛋白箱线图', d + '_differential_expression.pdf'))
        if os.path.exists(os.path.join(di, 'CLUSTER')) or os.path.exists(os.path.join(di, 'cluster')):
            if type == "d":
                cluster_path = os.path.join(dif_path, '3-2-4聚类分析', d + '_Cluster')
            else:
                cluster_path = os.path.join(dif_path, '3-2-3聚类分析', d + '_Cluster')
            if os.path.exists(os.path.join(di, 'cluster')):
                cluster_move(os.path.join(di, 'cluster'), cluster_path)
            else:
                cluster_move(os.path.join(di, 'CLUSTER'), cluster_path)
        if os.path.exists(os.path.join(di, 'cello')):
            cello_path = os.path.join(function_path, '3-3-' + str(num + 1) + '亚细胞定位分析', d + '_Cello')
            file_move(os.path.join(di, 'cello'), cello_path)
        if os.path.exists(os.path.join(di, 'domain')):
            domain_path = os.path.join(function_path, '3-3-' + str(num + 2) + '结构域分析', d + '_Domain')
            file_move(os.path.join(di, 'domain'), domain_path)
        if os.path.exists(os.path.join(di, 'go')):
            go_path = os.path.join(function_path, '3-3-' + str(num + 3) + 'GO功能分析', d + '_GO')
            KEGGmove(os.path.join(di, 'go'), go_path)
        if os.path.exists(os.path.join(di, 'kegg')):
            kegg_path = os.path.join(function_path, '3-3-' + str(num + 4) + 'KEGG通路分析', d + '_KEGG')
            KEGGmove(os.path.join(di, 'kegg'), kegg_path)
        if os.path.exists(os.path.join(di, 'ppi')):
            ppi_path = os.path.join(function_path, '3-3-' + str(num + 5) + '蛋白互作网络分析', d + '_PPI')
            ppi_move(os.path.join(di, 'ppi'), ppi_path)

def dia_dif_function(path, newpath):
    files = os.listdir(path)
    for d in files:
        di = os.path.join(path, d)
        if os.path.isdir(di) and os.path.exists(os.path.join(di, 'diff_list.txt')):
            if os.path.exists(os.path.join(di, 'Identifications_boxplot.png')):
                shutil.copyfile(os.path.join(di, 'Identifications_boxplot.png'),
                                os.path.join(newpath, d + '_鉴定数量箱线图.png'))

def modify_type(t):
    swich_m = {'p': 'phospho\t磷酸化',
             'a': 'acetyl\t乙酰化',
             'n': 'deamidation\tN-糖基化',
             'g': 'glyGly\t泛素化',
             'd': 'dimethyl\t甲基化',
             's': 'succinyl\t琥珀酰化',
             'y': 'phospho(Y)\t酪氨酸磷酸化',
             'm': 'mal\t丙二酰化',
             'o': 'oGlcNAc\tO-GlcNAc'}
    swich_e = {'l': 'labelfree',
               'i': 'itraq',
               't': 'TMT'}
    return(swich_m[t[0]] + '\t' + swich_e[t[1]])


def del_txt(path):
    for dd in os.listdir(path):
        for ddd in os.listdir(os.path.join(path, dd, 'go')):
            if ('xlsx' in ddd) or ('pdf' in ddd) or ('png' in ddd) or ('备注' in ddd):
                continue
            else:
                os.remove(os.path.join(path, dd, 'go', ddd))
        for ddd in os.listdir(os.path.join(path, dd, 'kegg')):
            if ('xlsx' in ddd) or ('pdf' in ddd) or ('png' in ddd) or ('备注' in ddd) or ('map' in ddd):
                if ('map2all' in ddd) or ('map2query' in ddd) or ('query2map' in ddd):
                    os.remove(os.path.join(path, dd, 'kegg', ddd))
                else:
                    continue
            else:
                os.remove(os.path.join(path, dd, 'kegg', ddd))

def wgcna(oldpath, newpath):
    p1 = create_dir(os.path.join(newpath, '1 Module构建'))
    copytopath(os.path.join(oldpath, 'WGCNA/Module'), ['Module.Protein.xls', 'PlotModule.png', 'Sample_cluster.png',
                                                       'Scale_Free_Topology_Model_Fit.png'], p1)
    p2 = create_dir(os.path.join(newpath, '2 模块与表型性状相关性'))
    copytopath(os.path.join(oldpath, 'WGCNA/Module'), ['Module-trait.relationships.png', 'ProteinNetwork_heatmap_plot.png'],
               p2)
    if os.path.exists(os.path.join(oldpath, 'WGCNA/Eigengene.dendrogram.heatmap.png')):
        shutil.copyfile(os.path.join(oldpath, 'WGCNA/Eigengene.dendrogram.heatmap.png'), os.path.join(p2, '模块相关性.png'))
    try:
        shutil.copytree(os.path.join(oldpath, 'WGCNA/Protein_ModulePlot'), os.path.join(newpath, '3 Protein_ModulePlot 模块蛋白表达趋势'))
    except:
        pass
    try:
        shutil.copytree(os.path.join(oldpath, 'WGCNA/Protein_relationship'), os.path.join(newpath, '4 Protein_relationship 模块与核心蛋白'))
    except:
        pass
    try:
        shutil.copytree(os.path.join(oldpath, 'WGCNA/Module_Enrichment'), os.path.join(newpath, '5 Module_Enrichment 模块功能go kegg'))
    except:
        pass
    del_txt(os.path.join(newpath, '5 Module_Enrichment 模块功能go kegg'))
    try:
        shutil.copytree(os.path.join(oldpath, 'WGCNA/Module_visualization'), os.path.join(newpath, '6 Module_visualization模块 PPI'))
    except:
        pass
    p3 = create_dir(os.path.join(newpath, '原始数据'))
    copytopath(os.path.join(oldpath, 'WGCNA'),
               ['expression.txt', 'Module.Eigengenes.xls', 'Protein.Expr.xls', 'Protein.Filtered.Expr.xls', 'trait.txt', 'trait.xls'],
               p3)


def modification(script_path, path, project_name, type):
    mo = modify_type(type).split('\t')[0]
    c_mo = modify_type(type).split('\t')[1]
    experiment = modify_type(type).split('\t')[2]
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " " + type
    print(command)
    os.system(command)
    if type[1] == "l":
        copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]), ['生物信息学分析内容.png', '实验线路图.png'],
                   os.path.join(result_path, '2分析流程'))
    if type[1] in ["i", "t"]:
        copytopath(os.path.join(script_path, 'itraqOrtmt_modification/' + mo.capitalize() + '/' + experiment), ['生物信息学分析.png', '实验线路图.png'],
                   os.path.join(result_path, '2分析流程'))
    if mo != "phospho":
        mo_new = "modification"
    else:
        mo_new = "phospho"
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        #shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        src_path = os.path.join(path, 'Evaluation/VolcanoPlot')
        target_path = os.path.join(dif_path, '3-2-2火山图')
        cmd = 'cp -R ' + src_path + ' ' + target_path
        os.system(cmd)

    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx', '附件3_蛋白质鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/' + mo_new.capitalize() + 'Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件2_修饰肽段显著性差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/修饰肽段定量差异结果柱状图.png'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2 修饰位点分布分析'))
    if mo_new == "phospho": mo_new = "Phosphorylated"
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', mo_new.capitalize() + '_Statistic.csv', mo_new.capitalize() + 'SitesInPro.png'],
               os.path.join(modify_path, '3-1-2-1' + c_mo + '修饰位点的数量分布'))
    copytopath(os.path.join(path, 'Evaluation'), [mo_new.capitalize() + 'Frequency.png'],
               os.path.join(modify_path, '3-1-2-2' + c_mo + '修饰位点分布频率'))
    if type[0] == "p":
        copytopath(os.path.join(path, 'Evaluation'), ['Phospho_STY_Distribution.png', 'PhosphorylatedSite_Statistic.csv'],
                   os.path.join(modify_path, '3-1-2-3STY磷酸化修饰点分布比例'))
    if "l" in type:
        venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
        if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
            try:
                shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
            except:
                pass
        if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
            try:
                shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
            except:
                pass
        copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]),
                   ['材料和方法-磷酸化Label-free-english.docx', '材料和方法-酰化类Label-free-english.docx',
                    '材料和方法-泛素化Label-free-english.docx', '材料和方法-酪氨酸磷酸化Label-free-english.docx',
                    '材料和方法-酰化类Label-free-english.docx', '材料和方法-N-糖基化Label-free-english.docx',
                    '材料和方法-O-GlcNAc 4D-Label-free-english.docx'], 
                    os.path.join(result_path, '4材料与方法（英文版）'))
    if type in ["pi", "pt"]:
        copytopath(script_path, ['材料和方法-phosphoproteome-labeling-english.docx'], os.path.join(result_path, '4材料与方法（英文版）'))
    elif type in ["ai", "at"]:
        copytopath(script_path, ['材料和方法-acetylome-labeling-english.docx'], os.path.join(result_path, '4材料与方法（英文版）'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 1, function_path, dif_path)
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定' + c_mo + '蛋白和' + c_mo + '肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass

def fdmodilabfree(script_path, path, project_name, type):
    type2 = type[2:]
    mo = modify_type(type2).split('\t')[0]
    c_mo = modify_type(type2).split('\t')[1]
    experiment = modify_type(type2).split('\t')[2]
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " " + type2
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]), ['生物信息学分析内容.png', '实验线路图.png'],
               os.path.join(result_path, '2分析流程'))
    if mo != "phospho":
        mo_new = "modification"
    else:
        mo_new = "phospho"
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx', '附件3_蛋白质鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/' + mo_new.capitalize() + 'Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件2_修饰肽段显著性差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/修饰肽段定量差异结果柱状图.png'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2 修饰位点分布分析'))
    if mo_new == "phospho": mo_new = "Phosphorylated"
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', mo_new.capitalize() + '_Statistic.csv', mo_new.capitalize() + 'SitesInPro.png'],
               os.path.join(modify_path, '3-1-2-1' + c_mo + '修饰位点的数量分布'))
    copytopath(os.path.join(path, 'Evaluation'), [mo_new.capitalize() + 'Frequency.png'],
               os.path.join(modify_path, '3-1-2-2' + c_mo + '修饰位点分布频率'))
    if type2[0] == "p":
        copytopath(os.path.join(path, 'Evaluation'), ['Phospho_STY_Distribution.png', 'PhosphorylatedSite_Statistic.csv'],
                   os.path.join(modify_path, '3-1-2-3STY磷酸化修饰点分布比例'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]),
               ['材料和方法-磷酸化4D-Label-free-english.docx', '材料和方法-酰化类4D-Label-free-english.docx',
                '材料和方法-泛素化4D-Label-free-english.docx'], 
                os.path.join(result_path, '4材料与方法（英文版）'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 1, function_path, dif_path)
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定' + c_mo + '蛋白和' + c_mo + '肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass

def peaksmodilabfree(script_path, path, project_name, type):
    type2 = type[1:]
    mo = modify_type(type2).split('\t')[0]
    c_mo = modify_type(type2).split('\t')[1]
    experiment = modify_type(type2).split('\t')[2]
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " " + type
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]), ['生物信息学分析内容.png', '实验线路图.png'],
               os.path.join(result_path, '2分析流程'))
    if mo != "phospho":
        mo_new = "modification"
    else:
        mo_new = "phospho"
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx', '附件3_蛋白质鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/' + mo_new.capitalize() + 'Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件2_修饰肽段显著性差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/修饰肽段定量差异结果柱状图.png'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2 修饰位点分布分析'))
    if mo_new == "phospho": mo_new = "Phosphorylated"
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', mo_new.capitalize() + '_Statistic.csv', mo_new.capitalize() + 'SitesInPro.png'],
               os.path.join(modify_path, '3-1-2-1' + c_mo + '修饰位点的数量分布'))
    copytopath(os.path.join(path, 'Evaluation'), [mo_new.capitalize() + 'Frequency.png'],
               os.path.join(modify_path, '3-1-2-2' + c_mo + '修饰位点分布频率'))
    if type2[0] == "p":
        copytopath(os.path.join(path, 'Evaluation'), ['Phospho_STY_Distribution.png', 'PhosphorylatedSite_Statistic.csv'],
                   os.path.join(modify_path, '3-1-2-3STY磷酸化修饰点分布比例'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    copytopath(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:]),
               ['材料和方法-磷酸化4D-Label-free-english.docx', '材料和方法-酰化类4D-Label-free-english.docx','材料和方法-丙二酰化4D-Labelfree-english-20221122.docx',
                '材料和方法-泛素化4D-Label-free-english.docx'], 
                os.path.join(result_path, '4材料与方法（英文版）'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 1, function_path, dif_path)
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定' + c_mo + '蛋白和' + c_mo + '肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass

def labelfree(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " l"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'labelfree'), ['生物信息学分析.png', '实验线路图.png'],
                    os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 0, function_path, dif_path)
    copytopath(script_path, ['材料和方法-Label-free-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定蛋白及肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def fourdlabelfree(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " l"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, '4dlabelfree'), ['生物信息学分析.png', '实验线路图.png'],
                    os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    try:
        shutil.copyfile(os.path.join(path, 'Evaluation/Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    except:
        pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    try:
        shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    except:
        pass
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 0, function_path, dif_path)
    copytopath(script_path, ['材料和方法-4D-Label free-english-20220616.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定蛋白及肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def shotgun(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " l"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'shotgun'), ['有表达差异分析生物信息学分析流程图.png', 'shotgun流程图.png'],
                    os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 0, function_path, dif_path)
    copytopath(script_path, ['材料和方法-shotgun-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定蛋白及肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def goshotgun(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(result_path, '1鉴定数量分析'))
    copytopath(os.path.join(script_path, 'shotgun'), ['shotgun流程图.png'],
                    os.path.join(result_path, '2分析流程'))
    function_path = create_dir(os.path.join(result_path, '3功能分析'))
    di = os.path.join(path, 'All')
    copytopath(os.path.join(di, 'go'), ['GO.xlsx'],
               os.path.join(function_path, 'GO功能分析'))
    copytopath(script_path, ['材料和方法-shotgun-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    try:
        shutil.copytree(os.path.join(script_path, 'GOshotgun说明文档'), os.path.join(result_path, '5附件与说明文档'))
    except:
        pass

def nodiffshotgun(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件1_蛋白质鉴定列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " l"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'shotgun'), ['无表达差异分析生物信息学分析流程图.png', 'shotgun流程图.png'],
                    os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 0, function_path, dif_path)
    copytopath(script_path, ['材料和方法-Label-free-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定蛋白及肽段特性描述'))
    shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def modishotgun(script_path, path, project_name):
    modi = str([i for i in os.listdir(path) if re.search('^(.(?!_))*Sites.*txt$', i, re.I)])
    moditype = " ".join(re.findall("^\\[\\'(.+?)Sites.txt",modi))
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件2_修饰肽段显著性差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " " + "pl"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'modification_shotgun'), ['Shotgun修饰有表达差异分析生物信息学分析流程图.png', 'shotgun流程图.png'],
                    os.path.join(result_path, '2分析流程'))
    if moditype == "Phospho (STY)":
        mo_new = "phospho"
    else:
        mo_new = "modification"
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/' + mo_new.capitalize() + 'Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2 修饰位点分布分析'))
    if mo_new == "phospho": mo_new = "Phosphorylated"
    copytopath(os.path.join(path, 'Evaluation'), [mo_new.capitalize() + 'Frequency.png'],
                os.path.join(modify_path, '3-1-2-2' + '修饰位点分布频率'))
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', mo_new.capitalize() + '_Statistic.csv', mo_new.capitalize() + 'SitesInPro.png'],
            os.path.join(modify_path, '3-1-2-1' + '修饰位点的数量分布'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件2_修饰肽段显著性差异分析列表.xlsx'],
            os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
            os.path.join(dif_path, '3-2-1差异结果数量统计/修饰肽段定量差异结果柱状图.png'))
    copytopath(script_path, ['材料和方法-shotgun修饰-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 1, function_path, dif_path)
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定' + '修饰' + '蛋白和' + '肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def nodifmodishot(script_path, path, project_name):
    modi = str([i for i in os.listdir(path) if re.search('^(.(?!_))*Sites.*txt$', i, re.I)])
    moditype = " ".join(re.findall("^\\[\\'(.+?)Sites.txt",modi))
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件1_修饰肽段鉴定列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " " + "pl"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'modification_shotgun'), ['Shotgun修饰无表达差异分析生物信息学分析流程图.png', 'shotgun流程图.png'],
                    os.path.join(result_path, '2分析流程'))
    if moditype == "Phospho (STY)":
        mo_new = "phospho"
    else:
        mo_new = "modification"
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/' + mo_new.capitalize() + 'Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2 修饰位点分布分析'))
    if mo_new == "phospho": mo_new = "Phosphorylated"
    copytopath(os.path.join(path, 'Evaluation'), [mo_new.capitalize() + 'Frequency.png'],
                os.path.join(modify_path, '3-1-2-2' + '修饰位点分布频率'))
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', mo_new.capitalize() + '_Statistic.csv', mo_new.capitalize() + 'SitesInPro.png'],
            os.path.join(modify_path, '3-1-2-1' + '修饰位点的数量分布'))
    venn_path = create_dir(os.path.join(identification_path, '3-1-3 韦恩图分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组间')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组间'), os.path.join(venn_path, '组间'))
        except:
            pass
    if os.path.exists(os.path.join(path, 'Evaluation/Venn/组内')):
        try:
            shutil.copytree(os.path.join(path, 'Evaluation/Venn/组内'), os.path.join(venn_path, '组内'))
        except:
            pass
    copytopath(script_path, ['材料和方法-shotgun修饰-english.docx'], os.path.join(result_path, '4材料与方法(英文版)'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 1, function_path, dif_path)
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定' + '修饰' + '蛋白和' + '肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def itraq_Or_TMT(script_path, path, project_name, type_project):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " i"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'iTRAQOrTMT'), ['生物信息学分析.png', '实验线路图.png'],
                    os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    if os.path.exists(os.path.join(path, 'Evaluation/VolcanoPlot')):
        #shutil.copytree(os.path.join(path, 'Evaluation/VolcanoPlot'), os.path.join(dif_path, '3-2-2火山图'))
        src_path = os.path.join(path, 'Evaluation/VolcanoPlot')
        target_path = os.path.join(dif_path, '3-2-2火山图')
        cmd = 'cp -R ' + src_path + ' ' + target_path
        os.system(cmd)
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Statistic.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    diff_function(path, 0, function_path, dif_path)
    copytopath(script_path, ['材料和方法-labeling-scx-18fractions-english.docx', '材料和方法-labeling-RP-10fractions-english.docx'],
               os.path.join(result_path, '4材料与方法(英文版)'))
    annex_path = create_dir(os.path.join(result_path, '5附件与说明文档'))
    qc_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-2质量控制（QC）'))
    decription_move(os.path.join(path, 'Evaluation'), os.path.join(annex_path, '5-3鉴定蛋白及肽段特性描述'))
    try:
        shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(annex_path, '5-4说明文档'))
    except:
        pass
    os.remove(os.path.join(annex_path, '5-4说明文档', 'Motif预测结果说明文档.pdf'))

def fourddia(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " d"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, '4dDIA'), ['分析流程.png', '实验流程.png'],
               os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/DIA鉴定与定量结果统计柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.pdf'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/DIA鉴定与定量结果统计柱状图.pdf'))
    try:
        shutil.copytree(os.path.join(path, 'Venn'), os.path.join(identification_path, '3-1-2 韦恩图分析'))
    except:
        pass
    pca_path = create_dir(os.path.join(identification_path, '3-1-3 PCA图'))
    try:
        shutil.copytree(os.path.join(path, 'PCA'), os.path.join(pca_path, 'PCA'))
    except:
        pass
    try:
        shutil.copytree(os.path.join(path, 'PCA_QC'), os.path.join(pca_path, 'PCA_QC'))
    except:
        pass
    heatmap_path = create_dir(os.path.join(identification_path, '3-1-4 总蛋白的DIA定量热图'))
    shutil.copyfile(os.path.join(path, '附件3/Heatmap.png'),
                    os.path.join(heatmap_path, '总蛋白的DIA定量热图.png'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.pdf'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.pdf'))
    if os.path.exists(os.path.join(path, 'Volcano')):
        try:
            shutil.copytree(os.path.join(path, 'Volcano'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, 'Evaluation'), ['Mfuzz.cluster.xlsx', 'mfuzz.pdf', 'mfuzz.png'],
               os.path.join(dif_path, '3-2-5模糊C均值聚类分析'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    os.makedirs(os.path.join(dif_path, '3-2-3差异蛋白箱线图'))
    diff_function(path, 0, function_path, dif_path, 'd')
    #添加WGCNAd的结果
    if os.path.exists(os.path.join(path, 'WGCNA')):
        wgcna_path = create_dir(os.path.join(result_path, '3-3功能分析', '3-3-6WGCNA分析', 'WGCNA'))
        wgcna(path, wgcna_path)

    #4材料与方法(英文版)
    copytopath(os.path.join(script_path, '4dDIA'),
               ['材料和方法- 4D-DIA-english-细胞组织-20220619.docx', '材料和方法- 4D-DIA-english-血清血浆-20220619.docx'],
               os.path.join(result_path, '4材料与方法(英文版)'))

    #5附件与说明文档
    appendix_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-2质量控制（QC）'))
    dia_qc_move(os.path.join(path, '附件3'), os.path.join(appendix_path, '平台体系评价'), True)
    appendix_path_second = create_dir(os.path.join(appendix_path, '项目QC评价'))
    dia_qc_move(os.path.join(path, '附件3'), appendix_path_second, False)
    dia_qc_move(os.path.join(path, 'Evaluation'), appendix_path_second, False)
    copytopath(os.path.join(path, 'PCA_QC'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_path_second)
    copytopath(os.path.join(script_path, '4dDIA'), ['QC评价图谱说明.pptx'], appendix_path)
    appendix_samples_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-3样本评价'))
    copytopath(os.path.join(path, 'PCA'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_samples_path)
    copytopath(os.path.join(path, '附件3'), ['Protein FDR.png', 'Protein FDR.emf'], appendix_samples_path)
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.png'), os.path.join(appendix_samples_path, '样本定量波动评价.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.pdf'),
                    os.path.join(appendix_samples_path, '样本定量波动评价.pdf'))
    dia_dif_function(path, appendix_samples_path)
    try:
        shutil.copytree(os.path.join(script_path, '4dDIA/5-4生信分析说明文档'), os.path.join(result_path, '5附件与说明文档', '5-4生信分析说明文档'))
    except:
        pass

def dia(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " d"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'DIA'), ['分析流程.png', '实验流程.png'],
               os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/DIA鉴定与定量结果统计柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.pdf'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/DIA鉴定与定量结果统计柱状图.pdf'))
    try:
        shutil.copytree(os.path.join(path, 'Venn'), os.path.join(identification_path, '3-1-2 韦恩图分析'))
    except:
        pass
    pca_path = create_dir(os.path.join(identification_path, '3-1-3 PCA图'))
    try:
        shutil.copytree(os.path.join(path, 'PCA'), os.path.join(pca_path, 'PCA'))
    except:
        pass
    try:
        shutil.copytree(os.path.join(path, 'PCA_QC'), os.path.join(pca_path, 'PCA_QC'))
    except:
        pass
    heatmap_path = create_dir(os.path.join(identification_path, '3-1-4 总蛋白的DIA定量热图'))
    shutil.copyfile(os.path.join(path, '附件3/Heatmap.png'),
                    os.path.join(heatmap_path, '总蛋白的DIA定量热图.png'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.pdf'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.pdf'))
    if os.path.exists(os.path.join(path, 'Volcano')):
        try:
            shutil.copytree(os.path.join(path, 'Volcano'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, 'Evaluation'), ['Mfuzz.cluster.xlsx', 'mfuzz.pdf', 'mfuzz.png'],
               os.path.join(dif_path, '3-2-5模糊C均值聚类分析'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    os.makedirs(os.path.join(dif_path, '3-2-3差异蛋白箱线图'))
    diff_function(path, 0, function_path, dif_path, 'd')
    #添加WGCNAd的结果
    if os.path.exists(os.path.join(path, 'WGCNA')):
        wgcna_path = create_dir(os.path.join(result_path, '3-3功能分析', '3-3-6WGCNA分析', 'WGCNA'))
        wgcna(path, wgcna_path)

    #4材料与方法(英文版)
    copytopath(os.path.join(script_path, 'DIA'),
               ['材料和方法- DIA-english-细胞组织.docx', '材料和方法- DIA-english-血清血浆.docx'],
               os.path.join(result_path, '4材料与方法(英文版)'))

    #5附件与说明文档
    appendix_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-2质量控制（QC）'))
    dia_qc_move(os.path.join(path, '附件3'), os.path.join(appendix_path, '平台体系评价'), True)
    appendix_path_second = create_dir(os.path.join(appendix_path, '项目QC评价'))
    dia_qc_move(os.path.join(path, '附件3'), appendix_path_second, False)
    dia_qc_move(os.path.join(path, 'Evaluation'), appendix_path_second, False)
    copytopath(os.path.join(path, 'PCA_QC'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_path_second)
    copytopath(os.path.join(script_path, 'DIA'), ['QC评价图谱说明.pptx'], appendix_path)
    appendix_samples_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-3样本评价'))
    copytopath(os.path.join(path, 'PCA'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_samples_path)
    copytopath(os.path.join(path, '附件3'), ['Protein FDR.png', 'Protein FDR.emf'], appendix_samples_path)
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.png'), os.path.join(appendix_samples_path, '样本定量波动评价.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.pdf'),
                    os.path.join(appendix_samples_path, '样本定量波动评价.pdf'))
    dia_dif_function(path, appendix_samples_path)
    try:
        shutil.copytree(os.path.join(script_path, 'DIA/5-4生信分析说明文档'), os.path.join(result_path, '5附件与说明文档', '5-4生信分析说明文档'))
    except:
        pass

def microdia(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件3_蛋白质定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_蛋白鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path + " d"
    print(command)
    os.system(command)
    copytopath(os.path.join(script_path, 'micro'), ['实验流程.png'],
               os.path.join(result_path, '2分析流程'))
    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_蛋白质鉴定列表.xlsx', '附件2_肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1 鉴定与定量结果统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.png'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/statistics.pdf'),
                    os.path.join(identification_path, '3-1-1 鉴定与定量结果统计/鉴定与定量结果统计柱状图.pdf'))
    try:
        shutil.copytree(os.path.join(path, 'Venn'), os.path.join(identification_path, '3-1-2 韦恩图分析'))
    except:
        pass
    pca_path = create_dir(os.path.join(identification_path, '3-1-3 PCA图'))
    try:
        shutil.copytree(os.path.join(path, 'PCA'), os.path.join(pca_path, 'PCA'))
    except:
        pass
    try:
        shutil.copytree(os.path.join(path, 'PCA_QC'), os.path.join(pca_path, 'PCA_QC'))
    except:
        pass
    heatmap_path = create_dir(os.path.join(identification_path, '3-1-4 总蛋白的DIA定量热图'))
    shutil.copyfile(os.path.join(path, '附件3/Heatmap.png'),
                    os.path.join(heatmap_path, '总蛋白的DIA定量热图.png'))
    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件3_蛋白质定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.png'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/dif_display.pdf'),
                    os.path.join(dif_path, '3-2-1差异结果数量统计/蛋白质定量差异结果柱状图.pdf'))
    if os.path.exists(os.path.join(path, 'Volcano')):
        try:
            shutil.copytree(os.path.join(path, 'Volcano'), os.path.join(dif_path, '3-2-2火山图'))
        except:
            pass
    copytopath(os.path.join(path, 'Evaluation'), ['Mfuzz.cluster.xlsx', 'mfuzz.pdf', 'mfuzz.png'],
               os.path.join(dif_path, '3-2-5模糊C均值聚类分析'))
    function_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    os.makedirs(os.path.join(dif_path, '3-2-3差异蛋白箱线图'))
    diff_function(path, 0, function_path, dif_path, 'd')
    #添加WGCNAd的结果
    if os.path.exists(os.path.join(path, 'WGCNA')):
        wgcna_path = create_dir(os.path.join(result_path, '3-3功能分析', '3-3-6WGCNA分析', 'WGCNA'))
        wgcna(path, wgcna_path)

    #4材料与方法(英文版)
    copytopath(os.path.join(script_path, 'micro'),
               ['材料和方法-极微量蛋白质组-english-20220704.docx'],
               os.path.join(result_path, '4材料与方法(英文版)'))

    #5附件与说明文档
    appendix_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-2质量控制（QC）'))
    dia_qc_move(os.path.join(path, '附件3'), os.path.join(appendix_path, '平台体系评价'), True)
    appendix_path_second = create_dir(os.path.join(appendix_path, '项目QC评价'))
    dia_qc_move(os.path.join(path, '附件3'), appendix_path_second, False)
    dia_qc_move(os.path.join(path, 'Evaluation'), appendix_path_second, False)
    copytopath(os.path.join(path, 'PCA_QC'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_path_second)
    copytopath(os.path.join(script_path, 'DIA'), ['QC评价图谱说明.pptx'], appendix_path)
    appendix_samples_path = create_dir(os.path.join(result_path, '5附件与说明文档', '5-3样本评价'))
    copytopath(os.path.join(path, 'PCA'), ['PCA.png', 'PCA.pdf', 'PCA.html'], appendix_samples_path)
    copytopath(os.path.join(path, '附件3'), ['Protein FDR.png', 'Protein FDR.emf'], appendix_samples_path)
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.png'), os.path.join(appendix_samples_path, '样本定量波动评价.png'))
    shutil.copyfile(os.path.join(path, 'Evaluation/Abundance_boxplot.pdf'),
                    os.path.join(appendix_samples_path, '样本定量波动评价.pdf'))
    dia_dif_function(path, appendix_samples_path)
    try:
        shutil.copytree(os.path.join(script_path, 'DIA/5-4生信分析说明文档'), os.path.join(result_path, '5附件与说明文档', '5-4生信分析说明文档'))
    except:
        pass

def del_dia_txt(path,listcut=[]):
    for dd in os.listdir(path):
        if os.path.exists(os.path.join(path, dd, 'go')):
            if listcut:
                for each in listcut:
                    if os.path.exists(os.path.join(path,dd,each)):
                        shutil.rmtree(os.path.join(path,dd,each))


def wgcnap(oldpath, newpath,script_path):
    p1 = create_dir(os.path.join(newpath, '1 Module构建'))
    copytopath(os.path.join(oldpath, 'WGCNA/Module'), ['Module.Peptides.xls', 'PlotModule.png', 'Sample_cluster.png',
                                                       'Scale_Free_Topology_Model_Fit.png','Module-trait.relationships.png',
                                                       'WGCNATOM-block.1.RData'], p1)
    p2 = create_dir(os.path.join(newpath, '2 模块与表型性状相关性'))
    copytopath(os.path.join(oldpath, 'WGCNA/Module'),
               ['Module-trait.relationships.png', 'ProteinNetwork_heatmap_plot.png'],
               p2)
    copytopath(os.path.join(oldpath, 'WGCNA'),
               ['Eigengene.dendrogram.heatmap.png'],p2)
    if os.path.exists(os.path.join(oldpath, 'WGCNA/Eigengene.dendrogram.heatmap.png')):
        shutil.copyfile(os.path.join(oldpath, 'WGCNA/Eigengene.dendrogram.heatmap.png'), os.path.join(p2, '模块相关性.png'))
    shutil.copytree(os.path.join(oldpath, 'WGCNA/Peptide_ModulePlot'),
                    os.path.join(newpath, '3 Peptide_ModulePlot 模块蛋白表达趋势'))
    shutil.copytree(os.path.join(oldpath, 'WGCNA/Peptide_relationship'),
                    os.path.join(newpath, '4 Peptide_relationship 模块与核心蛋白'))

    shutil.copytree(os.path.join(oldpath, 'WGCNA/Module_Enrichment'),
                    os.path.join(newpath, '5 Module_Enrichment 模块功能go kegg'))
    del_txt(os.path.join(newpath, '5 Module_Enrichment 模块功能go kegg'))
    del_dia_txt(os.path.join(newpath, '5 Module_Enrichment 模块功能go kegg'),["ppi"])

    shutil.copytree(os.path.join(oldpath, 'WGCNA/Module_Enrichment'),
                    os.path.join(newpath, '6 Module_visualization模块 PPI'))
    del_txt(os.path.join(newpath, '6 Module_visualization模块 PPI'))
    del_dia_txt(os.path.join(newpath, '6 Module_visualization模块 PPI'), ["go","kegg"])
    dia_deepcopy(os.path.join(oldpath, 'WGCNA/Module_visualization'),
                    os.path.join(newpath, '6 Module_visualization模块 PPI'))
    dia_deepcopy(os.path.join(script_path, 'DIA_modification','互作网络cytoscape_操作说明'),
                 os.path.join(newpath, '6 Module_visualization模块 PPI','互作网络cytoscape_操作说明'))

    p3 = create_dir(os.path.join(newpath, '原始数据'))
    copytopath(os.path.join(oldpath, 'WGCNA'),
               ['expression.txt', 'Module.Eigengenes.xls', 'Peptide.Expr.xls', 'Peptide.Filtered.Expr.xls', 'trait.txt',
                'trait.xls','Module.annot'],
               p3)

def diap(script_path, path, project_name):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    project_view = create_dir(os.path.join(result_path, '1项目鉴定总览'))
    shutil.copyfile(os.path.join(path, '质谱鉴定和定量结果/附件2_修饰肽段定量和差异分析列表.xlsx'),
                    os.path.join(project_view, '概述_修饰肽段鉴定与定量总览.xlsx'))
    command = "Rscript " + os.path.join(script_path, 'overview.R') + " " + \
              path + " " + project_name + " " + script_path  + " pd "
    print(command)
    os.system(command)

    copytopath(os.path.join(script_path, 'DIA_modification/'),
               ['生物信息学分析内容.png', '实验线路图.png'], os.path.join(result_path, '2分析流程'))
    #path3_1 = create_dir(os.path.join(result_path, "3-1Spectral_Library建立结果"))

    identification_path = create_dir(os.path.join(result_path, '3-1鉴定数量分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件1_修饰肽段鉴定列表.xlsx'],
               os.path.join(identification_path, '3-1-1鉴定与定量结果统计'))
    copytopath(os.path.join(path, 'Evaluation'), ['PhosphoStatistic.csv','PhosphoStatistic.png'],
               os.path.join(identification_path, '3-1-1鉴定与定量结果统计'))
    modify_path = create_dir(os.path.join(identification_path, '3-1-2修饰位点分布分析'))
    copytopath(os.path.join(path, 'Evaluation'), ['ModifiedSiteAnnot.txt', 'phosphorylated SitesInPro.png'],
               os.path.join(modify_path, '3-1-2-1磷酸化修饰位点的数量分布'))
    copytopath(os.path.join(path, 'Evaluation'), ['phosphorylatedFrequency.png'],
               os.path.join(modify_path, '3-1-2-2磷酸化修饰位点分布频率'))
    copytopath(os.path.join(path, 'Evaluation'), ['PhosphorylatedSSite_Statistic.csv', 'Phospho_STY_Distribution.png'],
               os.path.join(modify_path, '3-1-2-3STY磷酸化修饰点分布比例'))
    copytopath(os.path.join(path, 'PCA'), ['PCA.pdf', 'PCA.png', 'PCA_samples.pdf', 'PCA_samples.png'],
               os.path.join(identification_path, '3-1-3PCA主成分分析'))

    venn_in_venn = create_dir(os.path.join(identification_path, '3-1-4韦恩图分析', '组内', 'Venn'))
    venn_in_vennpro = create_dir(os.path.join(identification_path, '3-1-4韦恩图分析', '组内', 'Vennpro'))
    venn_out_venn = create_dir(os.path.join(identification_path, '3-1-4韦恩图分析', '组间', 'Venn'))
    venn_out_vennpro = create_dir(os.path.join(identification_path, '3-1-4韦恩图分析', '组间', 'Vennpro'))
    venn_list = os.listdir(os.path.join(path, "Venn"))
    for each in venn_list:
        if "Set" in each:
            copytopath(os.path.join(path, 'Venn'), [each], venn_out_venn)
        else:
            copytopath(os.path.join(path, 'Venn'), [each], venn_in_venn)
    venn_lists = os.listdir(os.path.join(path, "Vennpro"))
    for each in venn_lists:
        if "Set" in each:
            copytopath(os.path.join(path, 'Vennpro'), [each], venn_out_vennpro)
        else:
            copytopath(os.path.join(path, 'Vennpro'), [each], venn_in_vennpro)



    dif_path = create_dir(os.path.join(result_path, '3-2表达差异分析'))
    copytopath(os.path.join(path, '质谱鉴定和定量结果'), ['附件2_修饰肽段定量和差异分析列表.xlsx'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    copytopath(os.path.join(path, 'Evaluation'), ['dif_display_pep.png','diff_display_pep.txt',
                                                  'dif_display_pro.png','diff_display_pro.txt'],
               os.path.join(dif_path, '3-2-1差异结果数量统计'))
    if os.path.exists(os.path.join(path, 'Volcano')):
        shutil.copytree(os.path.join(path, 'Volcano'), os.path.join(dif_path, '3-2-2火山图'))
    cluster_path = create_dir(os.path.join(dif_path,"3-2-3聚类分析"))
    copytopath(os.path.join(path, 'Evaluation'), ['cluster_FC.pdf','cluster_FC.png'],
               os.path.join(cluster_path, 'Foldchange_cluster'))

    func_path = create_dir(os.path.join(result_path, '3-3功能分析'))
    func_path1 = create_dir(os.path.join(func_path,"3-3-1保守基序分析"))
    if os.path.exists(os.path.join(path,"motif")):
        dia_deepcopy(os.path.join(path,"motif"), os.path.join(func_path1, "All_Motif"))

    kianse_path = create_dir(os.path.join(result_path, '3-4激酶分析'))
    kpath1 = create_dir(os.path.join(kianse_path,"3-4-1激酶注释及数量统计"))
    kpath2 = create_dir(os.path.join(kianse_path, "3-4-2激酶磷酸化修饰表达变化分析"))
    kpath3 = create_dir(os.path.join(kianse_path, "3-4-3激酶与底物关系分析"))
    filelist = os.listdir(path)
    for each in filelist:
        if "_vs_" in each:
            if os.path.exists(os.path.join(path,each,"cluster")):
                cluster_move(os.path.join(path, each,"cluster"),os.path.join(cluster_path, each+"_cluster"))
            if os.path.exists(os.path.join(path,each,"Kinase")):
                try:
                    copytopath(os.path.join(path, each,'Kinase'), ['KinaseSatistic.txt'],os.path.join(kpath1, each))
                except:
                    pass
                try:
                    copytopath(os.path.join(path, each, 'Kinase'),
                    ['cluster1.pdf','cluster1.png','cluster.pdf','cluster.png','VolcanoKinase.png'],os.path.join(kpath2, each))
                except:
                    pass
                try:
                    copytopath(os.path.join(path, each, 'Kinase'), ['Chord.png','激酶底物对应关系详情表.xlsx'], os.path.join(kpath3, each))
                except:
                    pass
            if os.path.exists(os.path.join(path,each,"motif")):
                dia_deepcopy_dir(os.path.join(path,each,"motif"),os.path.join(func_path1,each+"_motif"))
            if os.path.exists(os.path.join(path,each,"cello")):
                dia_deepcopy(os.path.join(path,each,"cello"),os.path.join(func_path,"3-3-2亚细胞定位分析",each+"_cello"))
            if os.path.exists(os.path.join(path,each,"domain")):
                dia_deepcopy(os.path.join(path,each,"domain"),os.path.join(func_path,"3-3-3结构域分析",each+"_domain"))
            if os.path.exists(os.path.join(path,each,"go")):
                dia_deepcopy(os.path.join(path,each,"go"),os.path.join(func_path,"3-3-4GO功能分析",each+"_go"))
            if os.path.exists(os.path.join(path,each,"kegg")):
                dia_deepcopy(os.path.join(path,each,"kegg"),os.path.join(func_path,"3-3-5KEGG通路分析",each+"_kegg"))
            if os.path.exists(os.path.join(path,each,"ppi")):
                dia_deepcopy(os.path.join(path,each,"ppi"),os.path.join(func_path,"3-3-6蛋白互作网络分析",each+"_PPI"))

    # WGCNA
    if os.path.exists(os.path.join(path, 'WGCNA')):
        wgcna_path = create_dir(os.path.join(result_path,'3-5WGCNA'))
        wgcnap(path, wgcna_path,script_path)


    # 4质控与说明文档
    QCdoc_path = create_dir(os.path.join(result_path,'4质控与说明文档'))
    QC1annex_path = create_dir(os.path.join(QCdoc_path, "4-1质量分析"))
    copytopath(os.path.join(path, '附件3'), ["AVERAGE DATA POINT PER PEAK.emf", "AVERAGE DATA POINT PER PEAK.png"],
               os.path.join(QC1annex_path, "4-1-1色谱峰的平均数据点"))
    copytopath(os.path.join(path, '附件3'), ["Peak Capacity.emf", "Peak Capacity.png"],
               os.path.join(QC1annex_path, "4-1-2Peak capacity峰容量"))
    copytopath(os.path.join(path, '附件3'), ["iRT.png", "iRT.emf"],
               os.path.join(QC1annex_path, "4-1-3iRT保留时间"))
    QC2annex_path = create_dir(os.path.join(QCdoc_path, "4-2项目QC及样本质控"))
    dia_qc_move(os.path.join(path, '附件3'), os.path.join(QC2annex_path, '4-2-1QC样本评价'), check_file=0)
    dia_deepcopy(os.path.join(path,"PCA_QC"),os.path.join(QC2annex_path, "4-2-2QC样本PCA得分分布"))
    copytopath(os.path.join(path, '附件3'), ["Scatterplot QC.png"],
               os.path.join(QC2annex_path,'4-2-3QC样本相关性分析'))
    QC3annex_path = os.path.join(QCdoc_path, "4-3鉴定修饰肽段特性描述")
    if os.path.exists(QC3annex_path):
        os.remove(QC3annex_path)
    shutil.copytree(os.path.join(path, "Ratio_distribution"), QC3annex_path)
    copytopath(os.path.join(path, 'Evaluation'), ["Phosphopeptide_Length_Distribution.png"], QC3annex_path)

    shutil.copytree(os.path.join(script_path, '说明文档'), os.path.join(QCdoc_path, '4-5说明文档'))

def del_map_txt(path):
    for myfile in os.listdir(path):
        if myfile == "map":
            shutil.rmtree(os.path.join(path, myfile))
        else:
            filename = myfile
            r = os.path.splitext(myfile)[-1]
            if (r == ".txt" or r == ".ko") and filename != "备注.txt":
               os.remove(os.path.join(path, myfile))

def move_files(path, types, result_path):
    if not os.path.exists(result_path):
        os.makedirs(result_path)
    for myfile in os.listdir(path):
        for type in types:
            if type in myfile:
                shutil.copy(os.path.join(path, myfile), os.path.join(result_path, myfile))

def copy_files(orgin_path, result_path):
    #create_dir(result_path)
    if os.path.exists(orgin_path):
        try:
            shutil.copytree(orgin_path, result_path)
        except:
            pass

def Kinase_copy(orgin_path, result_path):
    if os.path.exists(orgin_path):
        kinase_path = create_dir(os.path.join(result_path, '6 激酶分析'))
        move_files(orgin_path, ['Volcano_Kinase'], os.path.join(kinase_path, '6-2 关联激酶表达差异统计/关联激酶表达差异火山图'))
        move_files(orgin_path, ['FCcluster_Kinase'], os.path.join(kinase_path, '6-2 关联激酶表达差异统计/关联激酶表达模式聚类分析'))
        move_files(orgin_path, ['表7-关联激酶数量统计表'], os.path.join(kinase_path, '6-1 关联激酶数量统计/激酶关联与关联激酶数量统计表'))
        move_files(orgin_path, ['表8-激酶底物对应关系详情表'], os.path.join(kinase_path, '6-3 激酶与底物关系分析/激酶与底物关系表'))
        move_files(orgin_path, ['Venn_Kinase'], os.path.join(kinase_path, '6-1 关联激酶数量统计/激酶关联与关联激酶数量韦恩图'))
        move_files(orgin_path, ['Chord'], os.path.join(kinase_path, '6-3 激酶与底物关系分析/激酶与底物肽段关系弦图'))


def Pro_Pho(script_path, path):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    for dir_path in os.listdir(path):
        if os.path.isdir(os.path.join(path, dir_path)) and dir_path != "报告及附件":
            if os.path.exists(os.path.join(path, dir_path, 'onlyMP')):
                group_path = create_dir(os.path.join(result_path, dir_path))
                move_files(os.path.join(path, dir_path), ['表1-关联蛋白数量统计表', 'StatisBarplot'],
                           os.path.join(group_path, '1 关联蛋白数量统计/蛋白关联与关联数量统计表'))
                move_files(os.path.join(path, dir_path), ['Venn'],
                           os.path.join(group_path, '1 关联蛋白数量统计/蛋白关联与关联数量韦恩图'))
                move_files(os.path.join(path, dir_path), ['Volcano'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异火山图'))
                move_files(os.path.join(path, dir_path), ['Cluster', 'FCcluster'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异模式聚类热图'))
                move_files(os.path.join(path, dir_path), ['表2-关联蛋白差异表达统计表', '表3-关联蛋白差异表达详情表'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异统计表'))
                copy_files(os.path.join(path, dir_path, 'GO'), os.path.join(group_path, '3 GO功能联合分析/单组学层面GO功能富集及比较分析'))
                copy_files(os.path.join(path, dir_path, 'KEGG'), os.path.join(group_path, '4 KEGG功能联合分析/单组学层面KEGG通路富集比对图'))
                #shutil.rmtree(os.path.join(group_path, '4 KEGG功能联合分析/单组学层面KEGG通路富集比对图/map'))
                copy_files(os.path.join(path, dir_path, 'KEGG/map'), os.path.join(group_path, '4 KEGG功能联合分析/KEGG通路整合图'))
                copy_files(os.path.join(path, dir_path, 'onlyMP/go'),
                           os.path.join(group_path, '3 GO功能联合分析/关联蛋白(蛋白无差异_磷酸化显著差异)GO分析'))
                copy_files(os.path.join(path, dir_path, 'onlyMP/kegg'),
                           os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白无差异_磷酸化显著差异)KEGG'))
                del_map_txt(os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白无差异_磷酸化显著差异)KEGG'))
                copy_files(os.path.join(path, dir_path, 'PPI'),
                           os.path.join(group_path, '5 PPI互作网络联合分析'))
                Kinase_copy(os.path.join(path, dir_path, 'Kinase'), group_path)
            if os.path.exists(os.path.join(path, dir_path, 'bothPMP')):
                copy_files(os.path.join(path, dir_path, 'bothPMP/go'),
                           os.path.join(group_path, '3 GO功能联合分析/关联蛋白(蛋白显著差异_磷酸化显著差异)GO分析'))
                copy_files(os.path.join(path, dir_path, 'bothPMP/kegg'),
                           os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白显著差异_磷酸化显著差异)KEGG'))
                del_map_txt(os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白显著差异_磷酸化显著差异)KEGG'))
        if dir_path == 'Statistics':
            try:
                shutil.copytree(os.path.join(path, dir_path), os.path.join(result_path, dir_path))
            except:
                pass

def Pro_Modi(script_path, path):
    result_path = create_dir(os.path.join(path, '报告及附件'))
    for dir_path in os.listdir(path):
        if os.path.isdir(os.path.join(path, dir_path)) and dir_path != "报告及附件":
            if os.path.exists(os.path.join(path, dir_path, 'onlyMP')):
                group_path = create_dir(os.path.join(result_path, dir_path))
                move_files(os.path.join(path, dir_path), ['表1-关联蛋白数量统计表', 'StatisBarplot'],
                           os.path.join(group_path, '1 关联蛋白数量统计/蛋白关联与关联数量统计表'))
                move_files(os.path.join(path, dir_path), ['Venn'],
                           os.path.join(group_path, '1 关联蛋白数量统计/蛋白关联与关联数量韦恩图'))
                move_files(os.path.join(path, dir_path), ['Volcano'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异火山图'))
                move_files(os.path.join(path, dir_path), ['Cluster', 'FCcluster'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异模式聚类热图'))
                move_files(os.path.join(path, dir_path), ['表2-关联蛋白差异表达统计表', '表3-关联蛋白差异表达详情表'],
                           os.path.join(group_path, '2 关联蛋白表达差异统计/关联蛋白表达差异统计表'))
                copy_files(os.path.join(path, dir_path, 'GO'), os.path.join(group_path, '3 GO功能联合分析/单组学层面GO功能富集及比较分析'))
                copy_files(os.path.join(path, dir_path, 'KEGG'), os.path.join(group_path, '4 KEGG功能联合分析/单组学层面KEGG通路富集比对图'))
                #shutil.rmtree(os.path.join(group_path, '4 KEGG功能联合分析/单组学层面KEGG通路富集比对图/map'))
                copy_files(os.path.join(path, dir_path, 'KEGG/map'), os.path.join(group_path, '4 KEGG功能联合分析/KEGG通路整合图'))
            if os.path.exists(os.path.join(path, dir_path, 'onlyMP/go')):
                copy_files(os.path.join(path, dir_path, 'onlyMP/go'),
                           os.path.join(group_path, '3 GO功能联合分析/关联蛋白(蛋白无差异_修饰显著差异)GO分析'))
                copy_files(os.path.join(path, dir_path, 'onlyMP/kegg'),
                           os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白无差异_修饰显著差异)KEGG'))
                del_map_txt(os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白无差异_修饰显著差异)KEGG'))
                copy_files(os.path.join(path, dir_path, 'PPI'),
                           os.path.join(group_path, '5 PPI互作网络联合分析'))
            #Kinase_copy(os.path.join(path, dir_path, 'Kinase'), group_path)
            if os.path.exists(os.path.join(path, dir_path, 'bothPMP/go')):
                copy_files(os.path.join(path, dir_path, 'bothPMP/go'),
                           os.path.join(group_path, '3 GO功能联合分析/关联蛋白(蛋白显著差异_修饰显著差异)GO分析'))
                copy_files(os.path.join(path, dir_path, 'bothPMP/kegg'),
                           os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白显著差异_修饰显著差异)KEGG'))
                del_map_txt(os.path.join(group_path, '4 KEGG功能联合分析/关联蛋白(蛋白显著差异_修饰显著差异)KEGG'))
        if dir_path == 'Statistics':
            try:
                shutil.copytree(os.path.join(path, dir_path), os.path.join(result_path, dir_path))
            except:
                pass

if __name__ == "__main__":
    # 参数： 1.项目路径 2.c项目类型（非修饰：labelfree是l, itraq是i TMT是t DIA是d）; （修饰：p代表磷酸化，a代表乙酰化，n代表N糖基化，d代表甲基化，g代表泛素化，s代表琥珀酰化，
    #y代表络氨酸磷酸化，m代表丙二酰化...； 如果需要填写修饰类的项目类型，如果是磷酸化labelfree，则填写的参数是pl，如果是乙酰化TMT，则填写的参数是at，以此类推。）
    #其它类型：如蛋白+磷酸化联合分析时填写ipi
    #3.项目名称
    script_path = os.path.split(os.path.realpath(__file__))[0]
    path = sys.argv[1]
    type_project = sys.argv[2]
    project = sys.argv[3]
    if os.path.exists(os.path.join(path, '报告及附件')):
        shutil.rmtree(os.path.join(path, '报告及附件'))
    if len(type_project) == 2 and type_project != 'pd':
        modification(script_path, path, project, type_project)
    if type_project == 'l':
        labelfree(script_path, path, project)
    if type_project == 's':
        shotgun(script_path, path, project)
    if type_project == 'gos':
        goshotgun(script_path, path, project)
    if type_project == 'nos':
        nodiffshotgun(script_path, path, project)
    if type_project == 'mos':
        modishotgun(script_path, path, project)
    if type_project == 'nms':
        nodifmodishot(script_path, path, project)
    if type_project == 'i' or type_project == 't':
        itraq_Or_TMT(script_path, path, project, type_project)
    if type_project == "d":
        dia(script_path, path, project)
    if type_project == "mid":
        microdia(script_path, path, project)
    if type_project == 'pd':
        diap(script_path, path, project)
    if type_project == 'ipi':
        Pro_Pho(script_path, path)
    if type_project == 'imi':
        Pro_Modi(script_path, path)
    if type_project == 'fdl':
        fourdlabelfree(script_path, path, project)
    if type_project == 'fdd':
        fourddia(script_path, path, project)
    if len(type_project) == 4:
        fdmodilabfree(script_path, path, project, type_project)
    if type_project == 'psl' or type_project == 'pgl' or type_project == 'pal' or type_project == 'ppl' or type_project == 'pdl' or type_project == 'pnl'or type_project == 'pml':
        peaksmodilabfree(script_path, path, project, type_project)