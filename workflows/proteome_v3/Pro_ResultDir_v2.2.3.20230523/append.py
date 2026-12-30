# coding=utf8
import time
import os
import xlrd
import re
from sys import argv
import csv
import sys
import shutil
import pandas as pd
pd.options.mode.chained_assignment = None
from collections import Counter

def remove_brackets(a):
    result = re.sub('\(.*\)', '', a)
    return (result)


# 读取组别信息（从samples.txt中读取）
def sample(sample_file):
    L = {}
    with open(sample_file, 'r') as f:
        for line in f:
            group = line.strip().split('\t')[2]
            s = line.strip().split('\t')[1]
            if group in L:
                L[group] += ';' + s
            else:
                L[group] = s
    return L


# 读取差异组数和差异蛋白
def diff_group(diff_file, type):
    original_data = xlrd.open_workbook(diff_file)
    Difference_statistics = original_data.sheet_by_name("差异统计")
    row_length = Difference_statistics.nrows
    Difference_statistics_data = Difference_statistics.col_values(0, start_rowx=0, end_rowx=None)
    L = {}
    d = []
    if 'l' in type:
        for i in range(row_length):
            if (re.findall("(_vs_)|(oneway)|(twoway)", Difference_statistics_data[i])):
                a = []
                for j in range(1, 6):
                    a.append(remove_brackets(Difference_statistics.cell_value(i, j)))
                L[Difference_statistics.cell_value(i, 0)] = '\t'.join(a)
                if "_vs_" in Difference_statistics_data[i]:
                    d.append(Difference_statistics_data[i])
            if Difference_statistics_data[i] == "差异倍数":
                foldchange = float(Difference_statistics.cell_value(i, 1))
            if Difference_statistics_data[i] == "统计学方法":
                Statistical_methods = Difference_statistics.cell_value(i, 1)
    else:
        for i in range(row_length):
            if (re.findall("(_vs_)|(oneway)|(twoway)", Difference_statistics_data[i])):
                a = []
                for j in range(1, 4):
                    a.append(remove_brackets(Difference_statistics.cell_value(i, j)))
                L[Difference_statistics.cell_value(i, 0)] = '\t'.join(a)
                if "_vs_" in Difference_statistics_data[i]:
                    d.append(Difference_statistics_data[i])
            if Difference_statistics_data[i] == "差异倍数":
                foldchange = float(Difference_statistics.cell_value(i, 1))
            if Difference_statistics_data[i] == "统计学方法":
                Statistical_methods = Difference_statistics.cell_value(i, 1)
    return L, foldchange, Statistical_methods, d


# *******************************************************************************
# 取所选比较组中GO和KEGG列表中enrichment前5个
# *******************************************************************************
def top_five(enrichment, n, ty=None):
    L = []
    number = 0
    for a in range(1, enrichment.nrows):
        if ty:
            if (enrichment.cell_value(a, 2) == ty and enrichment.cell_value(a, n) < 0.05) and number < 5:
                L.append(enrichment.cell_value(a, 1).strip())
                number = number + 1
        else:
            if enrichment.cell_value(a, n) < 0.05 and number < 5:
                L.append(enrichment.cell_value(a, 1).strip())
                number = number + 1
    if n == 12:
        return L
    else:
        return L, enrichment.cell_value(1, 0)


# 如果go和kegg不够补充空格
def bu(L):
    M = [i for i in L]
    if len(L) < 5:
        for i in range(5 - len(L)):
            M.append('&nbsp;')
    return M


# 3.1.2信息
def ModifiedSiteAnnot(path):
    L = []
    Annot = ""
    with open(os.path.join(path, 'Evaluation/ModifiedSiteAnnot.txt')) as file:
        for line in file:
            L.append(line.split('"')[1])
    Annot += '$("#name3_1_2 .p:eq(0) span:eq(0)").html("' + L[0].split('>=')[0] + '");'
    # Annot += '$("#name3_1_2 .p:eq(0) span:eq(1)").html("' + L[0].split('>=')[1].split(" ")[0] + '");'
    Annot += '$("#name3_1_2 .p:eq(0) span:eq(1)").html("' + L[1].split('=')[0] + '");'
    Annot += '$("#name3_1_2 .p:eq(0) span:eq(2)").html("' + L[1].split('=')[1].split(" ")[0] + '");'
    Annot += '$("#name3_1_2 .p:eq(1) span:eq(0)").html("' + L[2].split('=')[1].split("%")[0] + '");'
    return Annot


# 插入对应的图片路径
def input_path(w, path, location, num=0):
    w.write('$("#' + location + ' .albumSlider:eq(' + str(num) + ') .fullview a").attr("href", "' + path + '");')
    w.write(
        '$("#' + location + ' .albumSlider:eq(' + str(num) + ')  .fullview img").attr("src", "' + path + '");')
    return path


# 多组输入
def input_groups(w, result_path, group, alt, type, name, num):
    if len(group) >=7:
        w.write('$("#' + type + ' .albumSlider:eq(' + str(num) + ') div:eq(1)").css("overflow-x","scroll");')
    w.write('$.each(total_groups,function(index,item){var $br = $("<br>");'
            'var $img = $("<img style=\'height: 60px;width: 60px\' alt = \'' + alt +
            '\'>");$img.attr("src", "' + result_path.replace(group[0] + name, "") + '"+item+"' + name + '");$("#' +
            type + ' .albumSlider:eq(' + str(num)
            + ') div:eq(1) center table tr").append($("<td style=\'text-align: center;\'>").append(item, $br, $img))});')


def get_motif(motif_file):
    L = []
    if os.path.exists(motif_file):
        with open(motif_file, 'r') as f:
            for line in f:
                motif_name = line.strip().split('\t')[1]
                fold = float(line.strip().split('\t')[3])
                L.append((motif_name, fold))
        L = sorted(L, key=lambda x: x[1], reverse=True)
    return L


# motif段落的填充
def input_motif(w, motif, location, id, num=0, index=1):
    if id == "all":
        motif_path = "../../../3-3功能分析/3-3-1保守基序分析/" + location + "_Motif/motif_image/" + \
                     motif[0] + ".png"
    else:
        motif_path = "../../../3-3功能分析/3-3-1保守基序分析/" + location + "_Motif/" + id + "/motif_image/" + \
                     motif[0] + ".png"
    if len(motif) == 1:
        w.write('var m = ["' + motif[0] + '"];')
    else:
        w.write('var m = ["' + '","'.join(motif) + '"];')
    w.write(
        '$.each(m,function(index,item){var $img = $("<img style=\'height: 60px;width: 150px\'>");var $a = $("<a>");'
        'var $br = $("<br>");$img.attr("src", "' + motif_path.replace(motif[0] + ".png", "") +
        '"+item.replace(/\./g,"x")+".png");$a.attr("href", "' + motif_path.replace(motif[0] + ".png", "") +
        '"+item.replace(/\./g,"x")+".png");$a.append($img);$("#name3_3 #' + id + ' table tr:eq(' + str(num) +
        ')").append($("<td>").append("Motif"+(index+' + str(index) + ')+":"+item, $br, $a))});')


# enrichment插入
def input_enrich(w, L, end, type, kk):
    if len(L) == 1:
        content = L[0]
    else:
        content = ', '.join(L)
    if type == "GO":
        w.write('$("#' + kk + ' .p:eq(4) span:eq(1)").append("' + content + end + '，");')
    else:
        w.write('$("#' + kk + ' .p:eq(4) span:eq(1)").append("' + content + end + '");')


#组别信息
def group_information(path, groups):
    venn = []
    r = 'var groups = ['
    for g in groups:
        r += '{group:"' + g + '",' + 'samples:"' + groups[g] + '"},'
        if len(groups[g].split(';')) > 1 and len(groups[g].split(';')) <= 5:
            venn.append(g)
    r += '];'
    return r, venn

# 位点等信息统计结果
def site_static(path, type):
    if len(type) == 2:
        if type[0] == "p":
            mo = "Phospho"
        else:
            mo = "Modification"
        phos_static = ""
        phos_static_list = []
        with open(os.path.join(path, "Evaluation/" + mo + "Statistic.csv"), "r") as csvfile:
            reader = csv.reader(csvfile)
            header = next(reader)
            for line in reader:
                for i in line:
                    phos_static_list.append(i)
        phos_static += '$("<td>").html(' + phos_static_list[0] + '),$("<td>").html(' + \
                       phos_static_list[3] + '),$("<td>").html(' + phos_static_list[1] + \
                       '),$("<td>").html(' + phos_static_list[4] + '),$("<td>").html(' + \
                       phos_static_list[2] + '),$("<td>").html(' + phos_static_list[5] + ')'
        return phos_static, phos_static_list
    else:
        quant_static = ""
        quant_static_list = []
        with open(os.path.join(path, "Evaluation/Statistic.csv"), "r") as csvfile:
            reader = csv.reader(csvfile)
            header = next(reader)
            for line in reader:
                for i in line:
                    quant_static_list.append(i)
        quant_static += '$("<td>").html(' + quant_static_list[0] + '),$("<td>").html(' + \
                       quant_static_list[3] + '),$("<td>").html(' + quant_static_list[1] + \
                       '),$("<td>").html(' + quant_static_list[4] + '),$("<td>").html(' + \
                       quant_static_list[2] + '),$("<td>").html(' + quant_static_list[5] + ')'
        return quant_static, quant_static_list

#labelfree定量
def lf_quant(path, db):
    t = 'var quant = ['
    with open(os.path.join(path, 'Quantified.txt'), 'r') as f:
        f.readline()
        for line in f:
            t += '{database:"' + db + '",sample:"' + line.strip().split('\t')[0] + '",pg:"' + \
                 line.strip().split('\t')[1] + '"},'
    t += '];'
    return t

# 差异蛋白统计结果
def difference_static(path, type):
    dif_static = 'var dif_groups = ['
    dif_groups, fc, static_method, ratio_list = diff_group(os.path.join(path, "原始记录.xlsx"),type)
    for gp in dif_groups:
        dif_static += '{comparisons:"' + gp + '",'
        for i, num in enumerate(dif_groups[gp].split('\t')):
            dif_static += 'n' + str(i) + ':"' + str(num) + '",'
        dif_static += '},'
    dif_static += '];'
    return dif_static

#venn输出
def venn_input(w, venn, groups, type, mo_type):
    if not venn:
        w.write('$("#name3_1_3 .p:eq(0) span").html("该项目无法进行组内韦恩图绘制。");')
        w.write('$("#name3_1_3 .albumSlider:eq(0)").remove();')
        if len(type) == 2:
            w.write('$("#name3_1_3 .albumSlider:eq(0)").remove();')
    else:
        if len(type) == 2:
            venn_adr = "../../../3-1鉴定数量分析/3-1-3 韦恩图分析/组内/venn_Pro_" + venn[0] + ".png"
            w.write('$("#name3_1_3 .p:eq(0) span").html("如下图，显示了' + '、'.join(venn) +
                    '组内所有生物学重复实验鉴定到的' + mo_type + '蛋白质及肽段集合的重叠情况。");')
            w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a").attr("href", "' + venn_adr + '");')
            w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a").attr("href", "' + venn_adr.replace("Pro",
                                                                                                       "Pep") + '");')
            w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a img").attr("src", "' + venn_adr + '");')
            w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a img").attr("src", "' + venn_adr.replace("Pro",
                                                                                                          "Pep") + '");')
            if len(venn) == 1:
                w.write('$("#name3_1_3 .albumSlider:eq(0) div:eq(1)").remove();')
                w.write('$("#name3_1_3 .albumSlider:eq(1) div:eq(1)").remove();')
            else:
                if len(venn) >= 10:
                    w.write('$("#name3_1_3 .albumSlider:eq(0) div:eq(1)").css("overflow-x","scroll");')
                    w.write('$("#name3_1_3 .albumSlider:eq(1) div:eq(1)").css("overflow-x","scroll");')
                w.write('var venn = ["' + '","'.join(venn) + '"];')
                w.write(
                    '$.each(venn,function(index,item){var $br = $("<br>");var $img = $("<img style=\'height: 60px;width: 60px\'>");'
                    '$img.attr("src", "' + venn_adr.replace(venn[0] + ".png", "") +
                    '"+item+".png");$("#name3_1_3 .albumSlider:eq(0) div:eq(1) center table tr").append('
                    '$("<td style=\'text-align: center;\'>").append(item, $br, $img))});')
                w.write(
                    '$.each(venn,function(index,item){var $br = $("<br>");var $img = $("<img style=\'height: 60px;width: 60px\'>");'
                    '$img.attr("src", "' + venn_adr.replace("Pro_" + venn[0] + ".png", "Pep_") +
                    '"+item+".png");$("#name3_1_3 .albumSlider:eq(1) div:eq(1) center table tr").append('
                    '$("<td style=\'text-align: center;\'>").append(item, $br, $img))});')
        else:
            venn_adr = "../../../3-1鉴定数量分析/3-1-3 韦恩图分析/组内/venn_" + venn[0] + ".png"
            w.write('$("#name3_1_3 .p:eq(0) span").html("如下图，显示了' + '、'.join(venn) +
                    '组内所有生物学重复实验鉴定到的蛋白质的重叠情况。");')
            w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a").attr("href", "' + venn_adr + '");')
            w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a img").attr("src", "' + venn_adr + '");')
            if len(venn) == 1:
                w.write('$("#name3_1_3 .albumSlider:eq(0) div:eq(1)").remove();')
            else:
                if len(venn) >= 10:
                    w.write('$("#name3_1_3 .albumSlider:eq(0) div:eq(1)").css("overflow-x","scroll");')
                w.write('var venn = ["' + '","'.join(venn) + '"];')
                w.write(
                    '$.each(venn,function(index,item){var $br = $("<br>");var $img = $("<img style=\'height: 60px;width: 60px\'>");'
                    '$img.attr("src", "' + venn_adr.replace(venn[0] + ".png", "") +
                    '"+item+".png");$("#name3_1_3 .albumSlider:eq(0) div:eq(1) center table tr").append('
                    '$("<td style=\'text-align: center;\'>").append(item, $br, $img))});')
    if len(groups) > 1 and len(groups) < 6:
        if len(type) == 2:
            v_adr = "../../../3-1鉴定数量分析/3-1-3 韦恩图分析/组间/ProteinVenn/" + str(len(groups)) + "-Set-Venn.png"
            if venn:
                w.write('$("#name3_1_3 .albumSlider:eq(2) .fullview a").attr("href", "' + v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(2) .fullview a img").attr("src", "' + v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(3) .fullview a").attr("href", "' +
                        v_adr.replace("ProteinVenn", "PeptideVenn") + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(3) .fullview a img").attr("src", "' +
                        v_adr.replace("ProteinVenn", "PeptideVenn") + '");')
            else:
                w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a").attr("href", "' + v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a img").attr("src", "' +
                        v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a").attr("href", "' +
                        v_adr.replace("ProteinVenn", "PeptideVenn") + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a img").attr("src", "' +
                        v_adr.replace("ProteinVenn", "PeptideVenn") + '");')
        else:
            v_adr = "../../../3-1鉴定数量分析/3-1-3 韦恩图分析/组间/" + str(len(groups)) + "-Set-Venn.png"
            if venn:
                w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a").attr("href", "' + v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(1) .fullview a img").attr("src", "' + v_adr + '");')
            else:
                w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a").attr("href", "' + v_adr + '");')
                w.write('$("#name3_1_3 .albumSlider:eq(0) .fullview a img").attr("src", "' + v_adr + '");')

    else:
        w.write('$("#name3_1_3 .p:eq(1) span").html("该项目无法进行组间韦恩图绘制。");')
        if len(type) == 2:
            if venn:
                w.write('$("#name3_1_3 .albumSlider:eq(2)").remove();')
                w.write('$("#name3_1_3 .p1:eq(2)").remove();')
                w.write('$("#name3_1_3 .albumSlider:eq(3)").remove();')
                w.write('$("#name3_1_3 .p1:eq(3)").remove();')
            else:
                w.write('$("#name3_1_3 .albumSlider").remove();')
                w.write('$("#name3_1_3 .p1").remove();')
        else:
            if venn:
                w.write('$("#name3_1_3 .albumSlider:eq(1)").remove();')
                w.write('$("#name3_1_3 .p1:eq(1)").remove();')
            else:
                w.write('$("#name3_1_3 .albumSlider").remove();')
                w.write('$("#name3_1_3 .p1").remove();')


#标记的对应输出
def input_label(file):
    result = 'var it = ['
    sampleInfo = pd.read_csv(file, sep='\t', header=None)
    itraq_tmt = sampleInfo.T.iloc[:2, :]
    itraq_tmt.iloc[0, :] = itraq_tmt.iloc[0, :].apply(lambda x: re.split('(\.)|( )', str(x))[-1])
    if len(itraq_tmt.iloc[0, :]) != len(set(itraq_tmt.iloc[0, :])):
        newdf = pd.DataFrame()
        maxlen = max([len(i[1]) for _, i in itraq_tmt.T.groupby(0)])
        for i, j in itraq_tmt.T.groupby(0):
            if len(j[1]) < maxlen:
                tmp_list = j[1].tolist()
                tmp_list.extend([''] * (maxlen - len(j[1])))
                newdf[i] = tmp_list
            else:
                newdf[i] = j[1].tolist()
        newdf = newdf.T
        newdf.insert(0, '', newdf.index.tolist())
        newdf = newdf.T
        newdf.reset_index(inplace=True)
        newdf.drop('index', axis=1, inplace=True)
        No = newdf.index.tolist()
        No[0] = 'No.'
        newdf['No'] = No
        col = newdf.shape[1]
        for i in range(newdf.shape[0]):
            result += '{'
            for j in range(newdf.shape[1]):
                result += 'n' + str(j) + ':"' + str(newdf.iloc[i, j]) + '",'
            result += '},'
    else:
        No = itraq_tmt.index.tolist()
        No[0] = 'No.'
        itraq_tmt['No'] = No
        col = itraq_tmt.shape[1]
        for i in range(itraq_tmt.shape[0]):
            result += '{'
            for j in range(itraq_tmt.shape[1]):
                result += 'n' + str(j) + ':"' + str(itraq_tmt.iloc[i,j]) + '",'
            result += '},'
    result += '];$.each(it,function(index,item){$("#name4_1_2 table").append($("<tr>").append('
    for i in range(0, col):
        result += '$("<td>").html(item.n' + str(i) + '),'
    result += '))});'
    return result



# 形成相应的append.js文件
def append(result_file, path, type, mo_type):
    # 读取基础信息
    infomation = xlrd.open_workbook(os.path.join(path, "project_information.xls"))
    project_infomation = infomation.sheet_by_index(0)
    project_name = project_infomation.cell(0, 1).value
    school = project_infomation.cell(1, 1).value
    project = project_infomation.cell(2, 1).value
    Species = project_infomation.cell(3, 1).value
    Group = project_infomation.cell(4, 1).value
    group = Group
    project_database = project_infomation.cell(5, 1).value
    if type in ["i", "t", "pt", "pi", "at", "ai"]:
        sample_group = int(project_infomation.cell(6, 1).value)
        sample_duplicate = int(project_infomation.cell(7, 1).value)
        total_sample = int(project_infomation.cell(8, 1).value)

    # 组别信息
    groups = sample(os.path.join(path, 'samples.txt'))
    r, venn = group_information(path, groups)

    # 位点等信息统计结果或者定量定性信息统计
    all_static, all_static_list = site_static(path, type)

    # 差异蛋白统计结果
    dif_groups, fc, static_method, ratio_list = diff_group(os.path.join(path, "原始记录.xlsx"), type)
    dif_static = difference_static(path, type)

    # GO和KEGG信息
    go_data = xlrd.open_workbook(os.path.join(path, group, 'go/GO.xlsx'))
    enrichment = go_data.sheet_by_name("Enrichment")
    enrichment_go = top_five(enrichment, 12)
    enrichment_go_new = bu(enrichment_go)
    print(enrichment_go_new)
    enrichment_bp = top_five(enrichment, 12, ty="P")
    enrichment_cc = top_five(enrichment, 12, ty="C")
    enrichment_mf = top_five(enrichment, 12, ty="F")
    kegg_data = xlrd.open_workbook(os.path.join(path, group, "kegg/kegg.xlsx"))
    kegg_enrichment_sheet = kegg_data.sheet_by_name("Enrichment")
    enrichment_kegg, pathway = top_five(kegg_enrichment_sheet, 11)
    enrichment_kegg_new = bu(enrichment_kegg)

    ## kegg信息
    kegg_data = os.path.join(path, group + "/kegg/kegg.xlsx")
    map_name_data = ""
    if os.path.exists(kegg_data):
        map2query_data = xlrd.open_workbook(kegg_data)
        map2query_sheet = map2query_data.sheet_by_name("map2query")
        map2query_data = []
        if map2query_sheet.nrows > 6:
            for a in range(1, 6):
                map2query_data.append(map2query_sheet.cell_value(a, 1).strip())
        else:
            for a in range(1, map2query_sheet.nrows):
                map2query_data.append(map2query_sheet.cell_value(a, 1).strip())
        if len(map2query_data) == 1:
            map_name_data += map2query_data[0]
        else:
            map_name_data += ", ".join(map2query_data)

    # 判断能否绘制火山图
    volcano_list = os.listdir(os.path.join(path, '报告及附件/3-2表达差异分析/3-2-2火山图'))

    with open(result_file, 'w', encoding="utf-8") as w:
        w.write('$(document).ready(function(){')
        w.write('$(".cover-info table tr:eq(0) td span").html("' + project_name + '");')
        w.write('$(".cover-info table tr:eq(1) td span").html("' + school + '");')
        w.write('$(".cover-info table tr:eq(2) td span").html("' + project + '");')
        w.write('$(".cover-info table tr:eq(3) td span").html("' +
                str(time.strftime("%Y-%m-%d", time.localtime())) + '");')
        w.write('$("#name1 table:eq(0) tr:eq(2) td:eq(0)").html("' + Species + '");')
        w.write('$("#name1 table:eq(0) tr:eq(2) td:eq(1)").html("' + project_database + '");')
        w.write(r + '$.each(groups,function(index,item){$("#name1 table:eq(1)").append($("<tr>").append('
                    '$("<td>").html(item.group),$("<td width=\'70%\'>").html(item.samples)))});')
        w.write('$("#name1 table:eq(2)").append($("<tr>").append(' + all_static + '));')
        w.write('$("#name1 table:eq(3) tr:eq(1) td:eq(1) span").html("' + str(fc) + '");')
        if "l" in type:
            w.write(dif_static + '$.each(dif_groups,function(index,item){$("#name1 table:eq(3)").append($("<tr>").append('
                             '$("<td>").html(item.comparisons),$("<td>").html(item.n0),$("<td>").html(item.n1),'
                             '$("<td>").html(item.n2),$("<td>").html(item.n3),$("<td>").html(item.n4),))});')
        else:
            w.write(
                dif_static + '$.each(dif_groups,function(index,item){$("#name1 table:eq(3)").append($("<tr>").append('
                             '$("<td>").html(item.comparisons),$("<td>").html(item.n0),$("<td>").html(item.n1),'
                             '$("<td>").html(item.n2),))});')
        w.write('$("#name1 table:eq(4) tr:eq(2) td b").html("' + group + '");')
        w.write('$("#name1 table:eq(4) tr:eq(2) td:eq(1)").html("' + enrichment_go_new[0] + '");')
        for i in range(1, 5):
            w.write('$("#name1 table:eq(4) tr:eq(' + str(i + 2) + ') td").html("' + enrichment_go_new[i] + '");')
        w.write('$("#name1 table:eq(4) tr:eq(8) td b").html("' + group + '");')
        w.write('$("#name1 table:eq(4) tr:eq(8) td:eq(1)").html("' + enrichment_kegg_new[0] + '");')
        for i in range(1, 5):
            w.write(
                '$("#name1 table:eq(4) tr:eq(' + str(i + 8) + ') td").html("' + enrichment_kegg_new[i] + '");')
        if len(type) == 2:
            phos = all_static_list[2] + '、' + all_static_list[1] + '、' + all_static_list[0]
            w.write('$("#name3 .p span:eq(0)").html("' + phos + '");')
            w.write('$("#name3 .p span:eq(1)").html("' + all_static_list[5] + '");')
            w.write('$("#name3 .p span:eq(2)").html("' + all_static_list[4] + '");')
            w.write('$("#name3 .p span:eq(3)").html("' + all_static_list[3] + '");')
            w.write(ModifiedSiteAnnot(path) + '\n')
        w.write('$("#name3 table").append($("<tr>").append(' + all_static + '));')
        if type == "l":
            w.write(lf_quant(path, project_database))
            w.write('$.each(quant,function(index,item){$("#name3_1_2 table").append($("<tr>").append('
                    '$("<td>").html(item.database),$("<td>").html(item.sample),$("<td>").html(item.pg)))});')

        #venn输出
        if 'l' in type:
            venn_input(w, venn, groups, type, mo_type)

        w.write('$("#name3_2 .p:eq(1) span:eq(0)").html(' + str(fc) + ');' +
                '$("#name3_2 .p:eq(1) span:eq(1)").html(' + str(fc) + ');' +
                '$("#name3_2 .p:eq(1) span:eq(2)").html(' + str(round(1 / fc, 3)) + ');')

        # 3.2.1
        if "l" in type:
            w.write(dif_static + '$.each(dif_groups,function(index,item){$("#name3_2 table").append($("<tr>").append('
                             '$("<td>").html(item.comparisons),$("<td>").html(item.n0),$("<td>").html(item.n1),'
                             '$("<td>").html(item.n2),$("<td>").html(item.n3),$("<td>").html(item.n4),))});')
        else:
            w.write(dif_static + '$.each(dif_groups,function(index,item){$("#name3_2 table").append($("<tr>").append('
                                 '$("<td>").html(item.comparisons),$("<td>").html(item.n0),$("<td>").html(item.n1),'
                                 '$("<td>").html(item.n2),))});')

        w.write('$("#name3_2_2 .p span:eq(0)").html(' + str(round(1 / fc, 3)) + ');')
        w.write('$("#name3_2_2 .p span:eq(1)").html(' + str(fc) + ');')
        if not volcano_list:
            w.write(
                '$("#name3_2_2 .p span:eq(2)").html("该项目不是使用T检验算法，因此无法进行火山图绘制");$("#name3_2_2 .albumSlider").remove();'
                '$("#name3_2_2 .explain:eq(0)").remove();')
        else:
            vol_path = "../../../3-2表达差异分析/3-2-2火山图/" + volcano_list[0]
            w.write('$("#name3_2_2 .albumSlider .fullview a").attr("href", "' + vol_path + '");')
            w.write('$("#name3_2_2 .albumSlider .fullview img").attr("src", "' + vol_path + '");')
            if len(volcano_list) == 1:
                w.write('$("#name3_2_2 .albumSlider div:eq(1)").remove();')
            else:
                if len(volcano_list) >= 8:
                    w.write('$("#name3_2_2 .albumSlider div:eq(1)").css("overflow-x","scroll");')
                w.write('var volcano = ["' + '","'.join(volcano_list) + '"];')
                w.write(
                    '$.each(volcano,function(index,item){var $br = $("<br>");var $img = $("<img style=\'height: 60px;width: 60px\'>");'
                    '$img.attr("src", "' + vol_path.replace(volcano_list[0], "") +
                    '"+item);$("#name3_2_2 .albumSlider div:eq(1) center table tr").append('
                    '$("<td style=\'text-align: center;\'>").append(item.replace(/Volcano_Plot_/, "").'
                    'replace(/.png/, ""), $br, $img))});')
        w.write('$("#name3_2_3 .p:eq(1) span:eq(0)").html(' + str(fc) + ');')
        total_groups = [i for i in dif_groups]
        total_groups.remove(group)
        total_groups.insert(0, group)
        if len(total_groups) == 1:
            w.write('var total_groups = ["' + total_groups[0] + '"];')
        else:
            w.write('var total_groups = ["' + '","'.join(total_groups) + '"];')
        cluster_path = input_path(w, "../../../3-2表达差异分析/3-2-3聚类分析/" + total_groups[0] +
                                  "_Cluster/cluster1_sample.png", "name3_2_3")
        if len(type)  == 2:
            dirlist = ["3-3-2", "3-3-3", "3-3-4", "3-3-5", "3-3-6"]
            namelist = ["name3_3_2", "name3_3_3", "name3_3_4", "name3_3_5", "name3_3_6"]
        else:
            dirlist = ["3-3-1", "3-3-2", "3-3-3", "3-3-4", "3-3-5"]
            namelist = ["name3_3", "name3_3_2", "name3_3_3", "name3_3_4", "name3_3_5"]
        cello_path = input_path(w, "../../../3-3功能分析/" + dirlist[0] + "亚细胞定位分析/" + total_groups[0] +
                                "_Cello/Subcellular_Localization.png", namelist[0])
        domain_path = input_path(w, "../../../3-3功能分析/" + dirlist[1] + "结构域分析/" + total_groups[0] +
                                 "_Domain/TopDomainStat.png", namelist[1])
        domain_enrich_path = input_path(w, "../../../3-3功能分析/" + dirlist[1] + "结构域分析/" + total_groups[0] +
                                        "_Domain/Domain_Enrichment.png", namelist[1], num=1)
        go_path = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                             "_GO/GOLevel2.png", namelist[2])
        go_enrich_bp = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                                  "_GO/BP_Enrichment.png", namelist[2], num=1)
        go_enrich_cc = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                                  "_GO/CC_Enrichment.png", namelist[2], num=2)
        go_enrich_mf = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                                  "_GO/MF_Enrichment.png", namelist[2], num=3)
        w.write('$("#' + namelist[2] + ' .p:eq(4) span:eq(0)").html("' + group + '");')
        if (not enrichment_bp) and (not enrichment_cc) and (not enrichment_mf):
            w.write('$("#' + namelist[2] + ' .p:eq(4) span:eq(1)").html("该比较组无GO富集结果。");')
        else:
            if enrichment_bp:
                input_enrich(w, enrichment_bp, "等重要生物学过程", "GO", namelist[2])
            if enrichment_mf:
                input_enrich(w, enrichment_mf, "等分子功能", "GO", namelist[2])
            if enrichment_cc:
                input_enrich(w, enrichment_cc, "等定位蛋白质", "GO", namelist[2])
            w.write('$("#' + namelist[2] + ' .p:eq(4) span:eq(1)").append("发生了显著性变化。");')
        go_bp_dag = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                               "_GO/BP_DAG.png", namelist[2], num=4)
        go_cc_dag = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                               "_GO/CC_DAG.png", namelist[2], num=5)
        go_mf_dag = input_path(w, "../../../3-3功能分析/" + dirlist[2] + "GO功能分析/" + total_groups[0] +
                               "_GO/MF_DAG.png", namelist[2], num=6)

        w.write('$("#' + namelist[3] + ' .p:eq(4) span:eq(0)").html("' + group + '");')
        w.write('$("#' + namelist[3] + ' .p:eq(1) span").append("' + map_name_data + '");')
        kegg_path = input_path(w, "../../../3-3功能分析/" + dirlist[3] + "KEGG通路分析/" + total_groups[0] +
                               "_KEGG/TopMapStat.png", namelist[3])
        kep = os.path.join(path, "报告及附件/3-3功能分析/" + dirlist[3] + "KEGG通路分析/" + total_groups[0] +
                                        "_KEGG/KEGG_Enrichment.png")
        if enrichment_kegg:
            kegg_enrich_path = input_path(w, "../../../3-3功能分析/" + dirlist[3] + "KEGG通路分析/" + total_groups[0] +
                                      "_KEGG/KEGG_Enrichment.png", namelist[3], num=1)
            input_enrich(w, enrichment_kegg, "等重要通路发生了显著变化。", "KEGG", namelist[3])
            w.write('$("#' + namelist[3] + ' .p:eq(4) span:eq(2)").html("以' + enrichment_kegg[0] + '通路进行可视化展示，如下图。");')
            w.write('$("#' + namelist[3] + ' .albumSlider:eq(2) .fullview a").attr("href", '
                    '"../../../3-3功能分析/' + dirlist[3] + 'KEGG通路分析/' + group + '_KEGG/map/' + pathway + '.png");')
            w.write('$("#' + namelist[3] + ' .albumSlider:eq(2) .fullview a img").attr("src", '
                    '"../../../3-3功能分析/' + dirlist[3] + 'KEGG通路分析/' + group + '_KEGG/map/' + pathway + '.png");')
        else:
            w.write('$("#' + namelist[3] + ' .p:eq(4) span:eq(1)").html("该比较组无KEGG富集结果。");')
            if os.path.exists(kep):
                kegg_enrich_path = input_path(w, "../../../3-3功能分析/" + dirlist[3] + "KEGG通路分析/" + total_groups[0] +
                                      "_KEGG/KEGG_Enrichment.png", namelist[3], num=1)
                w.write('$("#' + namelist[3] + ' .albumSlider:eq(2) .fullview a").attr("href", '
                    '"../../../3-3功能分析/' + dirlist[3] + 'KEGG通路分析/' + group + '_KEGG/map/' + pathway + '.png");')
                w.write('$("#' + namelist[3] + ' .albumSlider:eq(2) .fullview a img").attr("src", '
                    '"../../../3-3功能分析/' + dirlist[3] + 'KEGG通路分析/' + group + '_KEGG/map/' + pathway + '.png");')
            else:
                w.write('$("#' + namelist[3] + ' .albumSlider:eq(1)").remove();')
                w.write('$("#' + namelist[3] + ' .albumSlider:eq(1)").remove();')
        path_ppi = os.path.join(path, "报告及附件/3-3功能分析/" + dirlist[4] + "蛋白互作网络分析/" + total_groups[0] +
                                "_PPI/ppi.png")
        path_ppi_module = os.path.join(path, "报告及附件/3-3功能分析/" + dirlist[4] + "蛋白互作网络分析/" + total_groups[0] +
                                       "_PPI/Module_ppi.png")
        if os.path.exists(path_ppi):
            ppi_path = input_path(w, "../../../3-3功能分析/" + dirlist[4] + "蛋白互作网络分析/" + total_groups[0] +
                                  "_PPI/ppi.png", namelist[4])
            if os.path.exists(path_ppi_module):
                ppi_module_path = input_path(w, "../../../3-3功能分析/" + dirlist[4] + "蛋白互作网络分析/" + total_groups[0] +
                                             "_PPI/Module_ppi.png", namelist[4], num=1)
            else:
                w.write('$("#' + namelist[4] + ' .p:eq(2) span").html("该项目PPI结果无法进行蛋白网络模块分析。");')
                w.write('$("#' + namelist[4] + ' .albumSlider:eq(1)").remove();')
            if len(total_groups) == 1:
                w.write('$("#' + namelist[4] + ' .albumSlider:eq(0) div:eq(1)").remove();')
                if "ppi_module_path" in vars():
                    w.write('$("#' + namelist[4] + ' .albumSlider:eq(1) div:eq(1)").remove();')
            else:
                input_groups(w, ppi_path, total_groups, "无相互网络作用", namelist[4], "_PPI/ppi.png", 0)
                if "ppi_module_path" in vars():
                    input_groups(w, ppi_module_path, total_groups, "无相互网络module分析", namelist[4],
                                 "_PPI/Module_ppi.png", 1)
                else:
                    w.write('$("#' + namelist[4] + ' .p:eq(2) span").html("该项目PPI结果无法进行蛋白网络模块分析。");')
                    w.write('$("#' + namelist[4] + ' .albumSlider:eq(1)").remove();')
        else:
            w.write('$("#' + namelist[4] + ' .p:eq(1) span").html("结果表明该项目所属差异蛋白无相互作用网络");')
            w.write('$("#' + namelist[4] + ' .albumSlider:eq(0)").remove();')
            w.write('$("#' + namelist[4] + ' .p:eq(2) span").html("该项目PPI结果无法进行蛋白网络模块分析。");')
            w.write('$("#' + namelist[4] + ' .albumSlider:eq(1)").remove();')

        if len(total_groups) == 1:
            w.write('$("#name3_2_3 .albumSlider div:eq(1)").remove();')
            w.write('$("#' + namelist[0] + ' .albumSlider div:eq(1)").remove();')
            w.write('$("#' + namelist[1] + ' .albumSlider:eq(0) div:eq(1)").remove();')
            w.write('$("#' + namelist[1] + ' .albumSlider:eq(1) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(0) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(1) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(2) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(3) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(4) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(5) div:eq(1)").remove();')
            w.write('$("#' + namelist[2] + ' .albumSlider:eq(6) div:eq(1)").remove();')
            w.write('$("#' + namelist[3] + ' .albumSlider:eq(0) div:eq(1)").remove();')
            w.write('$("#' + namelist[3] + ' .albumSlider:eq(1) div:eq(1)").remove();')
        else:
            input_groups(w, cluster_path, total_groups, "无聚类分析结果", "name3_2_3", "_Cluster/cluster1_sample.png", 0)
            input_groups(w, cello_path, total_groups, "无亚细胞定位结果", namelist[0], "_Cello/Subcellular_Localization.png",
                         0)
            input_groups(w, domain_path, total_groups, "无结构域分析结果", namelist[1], "_Domain/TopDomainStat.png", 0)
            input_groups(w, domain_enrich_path, total_groups, "无结构域分析富集结果", namelist[1],
                         "_Domain/Domain_Enrichment.png", 1)
            input_groups(w, go_path, total_groups, "无GO二级功能注释结果", namelist[2], "_GO/GOLevel2.png", 0)
            input_groups(w, go_enrich_bp, total_groups, "无GO富集分析结果", namelist[2], "_GO/BP_Enrichment.png", 1)
            input_groups(w, go_enrich_cc, total_groups, "无GO富集分析结果", namelist[2], "_GO/CC_Enrichment.png", 2)
            input_groups(w, go_enrich_mf, total_groups, "无GO富集分析结果", namelist[2], "_GO/MF_Enrichment.png", 3)
            input_groups(w, go_bp_dag, total_groups, "无有向无环图结果", namelist[2], "_GO/BP_DAG.png", 4)
            input_groups(w, go_cc_dag, total_groups, "无有向无环图结果", namelist[2], "_GO/CC_DAG.png", 5)
            input_groups(w, go_mf_dag, total_groups, "无有向无环图结果", namelist[2], "_GO/MF_DAG.png", 6)
            input_groups(w, kegg_path, total_groups, "无KEGG分析结果", namelist[3], "_KEGG/TopMapStat.png", 0)
            input_groups(w, kegg_enrich_path, total_groups, "无KEGG分析富集结果", namelist[3], "_KEGG/KEGG_Enrichment.png",
                         1)
        if len(type) == 2:
            #进行motif操作
            # motif需要填充的图
            motif_list = get_motif(os.path.join(path, 'motif/motif_fold.txt'))
            motif_up_list = get_motif(os.path.join(path, group + '/motif/up/motif_fold.txt'))
            motif_down_list = get_motif(os.path.join(path, group + '/motif/down/motif_fold.txt'))
            if motif_list:
                motif_list = [i[0] for i in motif_list[:6]]
                if len(motif_list) > 3:
                    input_motif(w, motif_list[0:3], "All", "all")
                    input_motif(w, motif_list[3:6], "All", "all", num=1, index=4)
                else:
                    w.write('$("#name3_3 #all table").width("' + str(50 / 3 * len(motif_list)) + '%");')
                    input_motif(w, motif_list[0:3], "All", "all", "")
            else:
                w.write('$("#name3_3 .p1:eq(0) center span").html("无motif结果");')
                w.write('$("#name3_3 div:eq(12)").remove();$("#name3_3 div:eq(12)").remove();$("#name3_3 div:eq(12)").remove();$("#name3_3 div:eq(12)").remove();')
            if motif_up_list:
                motif_up_list = [i[0] for i in motif_up_list[:3]]
                w.write('$("#name3_3 #up table").width("' + str(50 / 3 * len(motif_up_list)) + '%");')
                input_motif(w, motif_up_list, group, "up")
                w.write('$("#name3_3 .p1:eq(1) center span").html("' + group + '");')
            else:
                w.write('$("#name3_3 .p1:eq(1) center").html("' + group + '组上调表达' + mo_type + '肽段无motif结果");')
            if motif_down_list:
                motif_down_list = [i[0] for i in motif_down_list[:3]]
                w.write('$("#name3_3 #down table").width("' + str(50 / 3 * len(motif_down_list)) + '%");')
                input_motif(w, motif_down_list, group, "down")
                w.write('$("#name3_3 .p1:eq(2) center span").html("' + group + '");')
            else:
                w.write('$("#name3_3 .p1:eq(2) center").html("' + group + '组下调表达' + mo_type + '肽段无motif结果");')

        #表格中数据库填写
        if len(type) == 2:
            w.write('$("#name4_1_4 table tr:eq(8) td:eq(1) span").html("' + project_database + '");')
            if type in ["pt", "pi", "at", "ai"]:
                w.write('$("#name4_1_6 table tr:eq(7) td:eq(1) span").html("' + project_database + '");')
                #iTRAQ和TMT中4.1.2中标记的输出
                w.write('$("#name4_1_2 .p span:eq(0)").html("' + str(sample_group) + '");')
                w.write('$("#name4_1_2 .p span:eq(1)").html("' + str(sample_duplicate) + '");')
                w.write('$("#name4_1_2 .p span:eq(2)").html("' + str(total_sample) + '");')
                w.write(input_label(os.path.join(path, 'samples.txt')))
        else:
            if type == "l":
                w.write('$("#name4_1_3 table tr:eq(8) td:eq(1) span").html("' + project_database + '");')
            else:
                w.write('$("#name4_1_5 table tr:eq(6) td:eq(1) span").html("' + project_database + '");')
                #iTRAQ和TMT中4.1.2中标记的输出
                w.write('$("#name4_1_2 .p span:eq(0)").html("' + str(sample_group) + '");')
                w.write('$("#name4_1_2 .p span:eq(1)").html("' + str(sample_duplicate) + '");')
                w.write('$("#name4_1_2 .p span:eq(2)").html("' + str(total_sample) + '");')
                w.write(input_label(os.path.join(path, 'samples.txt')))

        # 5.2
        with open(os.path.join(path, "Evaluation/PeptideScore.txt"), 'r') as file:
            for line in file:
                searchobj1 = re.search(r'Median Score = (.*)', line, re.M | re.I)
                searchobj2 = re.search(r'Percentage =(.*) \(Score>', line, re.M | re.I)
                if searchobj1:
                    Median_Score = searchobj1.group(1)
                if searchobj2:
                    Percentage = searchobj2.group(1)
        if (not os.path.exists(os.path.join(path, 'Evaluation/Mass_Error_Distribution.png'))) and (not os.path.exists(os.path.join(path, 'Evaluation/MassError_Distribution.png'))):
            w.write('$("#name5_2 .p b:eq(0)").remove();')
            w.write('$("#name5_2 .p b:eq(0) strong").html("1");')
            w.write('$("#name5_2 .p b:eq(0) span:eq(0)").html("' + Percentage + '");')
            w.write('$("#name5_2 .p b:eq(1) strong").html("2");')
            w.write('$("#name5_2 .p b:eq(0) span:eq(1)").html("' + Median_Score + '");')
            w.write('$("#name5_2_1").remove();')
            w.write('$("#name5_2_2 h3").html("5.2.1 肽段离子得分分布");')
            w.write('$("#name5_2_3 h3").html("5.2.2 肽段丰度比分布");')
            w.write('$(".menu-ul .menu-has-sub:eq(2) ul li:eq(2)").remove();')
            w.write('$(".menu-ul .menu-has-sub:eq(2) ul li:eq(2) a").html("5.2.1 肽段离子得分分布");')
            w.write('$(".menu-ul .menu-has-sub:eq(2) ul li:eq(3) a").html("5.2.2 蛋白质丰度比分布");')
        else:
            w.write('$("#name5_2 .p b:eq(1) span:eq(0)").html("' + Percentage + '");')
            w.write('$("#name5_2 .p b:eq(1) span:eq(1)").html("' + Median_Score + '");')

        # ratio图
        ratio_path = "../../../5附件与说明文档/5-2质量控制（QC）/Ratio_Distribution_" + ratio_list[0] + ".png"
        w.write('$("#name5_2_3 .albumSlider .fullview a").attr("href", "' + ratio_path + '");')
        w.write('$("#name5_2_3 .albumSlider .fullview img").attr("src", "' + ratio_path + '");')
        if len(ratio_list) == 1:
            w.write('$("#name5_2_3 .albumSlider div:eq(1)").remove();')
        else:
            if len(ratio_list) >= 8:
                w.write('$("#name5_2_3 .albumSlider div:eq(1)").css("overflow-x","scroll");')
            w.write('var ratio = ["' + '","'.join(ratio_list) + '"];')
            w.write(
                '$.each(ratio,function(index,item){var $br = $("<br>");var $img = $("<img style=\'height: 60px;width: 60px\'>");'
                '$img.attr("src", "' + ratio_path.replace(ratio_list[0] + ".png", "") +
                '"+item+".png");$("#name5_2_3 .albumSlider div:eq(1) center table tr").append('
                '$("<td style=\'text-align: center;\'>").append(item, $br, $img))});')
        w.write('})')


def arg():
    # 参数： 1.项目路径 2. c项目类型（非修饰：labelfree是l, itraq是i TMT是t）; （修饰：p代表磷酸化，a代表乙酰化，n代表糖基化，d代表甲基化，g代表泛素化，s代表琥珀酰化，
    #y代表络氨酸磷酸化, m代表丙二酰化...； 如果需要填写修饰类的项目类型，如果是磷酸化labelfree，则填写的参数是pl，如果是乙酰化TMT，则填写的参数是at，以此类推。）
    script_path = os.path.split(os.path.realpath(__file__))[0]
    target_path = sys.argv[1]
    type = sys.argv[2]
    mo_type = "常规"
    report_path = os.path.join(target_path, '报告及附件/网页版报告')
    if not os.path.exists(report_path):
        os.makedirs(report_path)
    if len(type) == 2:
        if type[0] == "p":
            mo = "phospho"
            mo_type = "磷酸化"
        if type[0] == "a":
            mo = "acetyl"
            mo_type = "乙酰化"
        if type[0] == "n":
            mo = "deamidation"
            mo_type = "N糖基化"
        if type[0] == "g":
            mo = "glyGly"
            mo_type = "泛素化"
        if type[0] == "d":
            mo = "dimethyl"
            mo_type = "甲基化"
        if type[0] == "s":
            mo = "succinyl"
            mo_type = "琥珀酰化"
        if type[0] == "y":
            mo = "phospho(Y)"
            mo_type = "络氨酸磷酸化"
        if type[0] == "m":
            mo = "mal"
            mo_type = "丙二酰化"
        if type[1] == "l":
            experiment = "labelfree"
        if type[1] == "i":
            experiment = "itraq"
        if type[1] == "t":
            experiment = "TMT"
        if type[1] == "l":
            shutil.copytree(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:] + '/src'), os.path.join(report_path, 'src'))
            shutil.copyfile(os.path.join(script_path, 'modification_labelfree/' + mo[0].upper() + mo[1:] + '/report.html'), os.path.join(report_path, 'report.html'))
        else:
            shutil.copytree(os.path.join(script_path, 'itraqOrtmt_modification/' + mo.capitalize() + '/' + experiment + '/src'), os.path.join(report_path, 'src'))
            shutil.copyfile(os.path.join(script_path, 'itraqOrtmt_modification/' + mo.capitalize() + '/' + experiment + '/report.html'), os.path.join(report_path, 'report.html'))
    if type == "l":
        shutil.copytree(os.path.join(script_path, 'labelfree/src'), os.path.join(report_path, 'src'))
        shutil.copyfile(os.path.join(script_path, 'labelfree/report.html'), os.path.join(report_path, 'report.html'))
    if type == "t":
        shutil.copytree(os.path.join(script_path, 'iTRAQOrTMT/TMT/src'), os.path.join(report_path, 'src'))
        shutil.copyfile(os.path.join(script_path, 'iTRAQOrTMT/TMT/report.html'), os.path.join(report_path, 'report.html'))
    if type == "i":
        shutil.copytree(os.path.join(script_path, 'iTRAQOrTMT/itraq/src'), os.path.join(report_path, 'src'))
        shutil.copyfile(os.path.join(script_path, 'iTRAQOrTMT/itraq/report.html'), os.path.join(report_path, 'report.html'))
    append(os.path.join(target_path, '报告及附件/网页版报告/src/js/append.js'), target_path, type, mo_type)


if __name__ == "__main__":
    arg()
