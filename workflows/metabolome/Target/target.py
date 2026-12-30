# 03.17 在生成报告及附件时，只将QC_RSD.png挪至报告及附件，不考虑无QC备注txt
# 03.26 groupvs.txt中有空格时，会无法确认路径，以folders.txt读取文件夹信息
# import sys
import re
import os
import glob
import time
import requests
import shutil
# import pandas as pd
from collections import defaultdict
from openpyxl import Workbook

tmp_dict = {'能量代谢': 'nl', u'神经递质': 'sj', u'氨基酸及其衍生物': 'aj', u'植物激素': 'zw', u'胆汁酸': 'dz', u'类黄酮': 'lh', 'P200': 'p', u'短链脂肪酸': 'dl', u'中长链脂肪酸': 'zc'}

def log(path, tmp_type, species, unit):
    unit1 = '' if unit == 'None' else unit
    with open(os.path.join(path, 'log.txt'), 'a+', encoding='utf-8') as f:
        f.write(time.strftime('%Y-%m-%d %H:%M:%S',time.localtime(time.time())) + '\n')
        f.write("类型：{}\n物种:{}\n计量单位：{}\n命令：Rscript {} {} {} {}\n=============\n".format(tmp_type, species, unit, os.path.join(os.getcwd(), 'res\\Target-auto.R'), tmp_dict[tmp_type], path, unit1))

def sub_data(path):
    os.system('Rscript {} {}'.format(os.path.join(os.getcwd(), 'res\\Extract_target_tw_sigA_sigB.R'), path))


def target(path, tmp_type, unit):
    
    if not tmp_dict[tmp_type] in ['dl', 'zc']:
        if unit == 'None':
            os.system('Rscript {} {} {}'.format(os.path.join(os.getcwd(), 'res\\Target-auto.R'), tmp_dict[tmp_type], path))
        else:
            os.system('Rscript {} {} {} {}'.format(os.path.join(os.getcwd(), 'res\\Target-auto.R'), tmp_dict[tmp_type], path, unit))
    else:
        # return 'Rscript {} {} {}'.format(os.path.join(os.getcwd(), 'res\\GCMS.R'), tmp_dict[tmp_type], path)
        os.system('Rscript {} {} {}'.format(os.path.join(os.getcwd(), 'res\\GCMS.R'), path , tmp_dict[tmp_type]))


def groupvsList(path):
    with open(os.path.join(path, 'folders.txt')) as fg:
        groupvs_list = [i.strip().replace('|', '_') for i in fg]
        return groupvs_list

def kegg(path, species):
    with open(os.path.join(os.getcwd(), f'res\\database\\species_specific\\kegg_{species}.Compound')) as fs:
        specific = fs.read()

    with open(os.path.join(os.getcwd(), 'res\\database\\species_specific\\br08901.list')) as fb:
        fb_dict = {line.strip().split('\t')[0]: '\t'.join(line.strip().split('\t')[1:]) for line in fb}

    with open(os.path.join(os.getcwd(), 'res\\database\\metabo.txt')) as fm:
        fm_dict = {}
        for line in fm:
            line = line.strip().split('\t')
            if len(line) > 1:
                fm_dict[line[0]] = line[1]
            else:
                fm_dict[line[0]] = ''

    for groupvs in groupvsList(path):
        fd = open(os.path.join(path, groupvs, 'KEGG', 'diff.txt'))
        fq = open(os.path.join(path, groupvs, 'KEGG', 'query.cpd'), 'w')
        query_cpd_dict = {}
        for line in fd:
            fq.write(f'{line.strip()}\t{fm_dict.get(line.strip())}\n')
            query_cpd_dict[line.strip()] = fm_dict.get(line.strip()) if fm_dict.get(line.strip()) else ''

        wb = Workbook()
        ws1 = wb.create_sheet(0, 'query2map')
        ws2 = wb.create_sheet(1, 'map2query')
        ws3 = wb.create_sheet(2, 'IDmapping')
        wb.remove_sheet(wb.worksheets[3])

        ws1.append(['Metabolite', 'cpdID', 'cpdName', 'Map_ID', 'Map_Name', 'URL'])
        ws2.append('Pathway_Hierarchy1\tPathway_Hierarchy2\tMap_ID\tMap_Name\tcpdName\tcpdID\tNum_cpd\tURL'.split('\t'))
        ws3.append(['Metabolite', 'C_ID'])
        # with open(os.path.join(path, groupvs, 'KEGG', 'query2map.txt'), 'w') as f1:
        f1 = open(os.path.join(path, groupvs, 'KEGG', 'query2map.txt'), 'w')
        f1.write('Metabolite\tcpdID\tcpdName\tMap_ID\tMap_Name\tURL\n')
            # with open(os.path.join(path, groupvs, 'KEGG', 'map2query.txt'), 'w') as f2:
        f2 = open(os.path.join(path, groupvs, 'KEGG', 'map2query.txt'), 'w')
        f2.write('Pathway_Hierarchy1\tPathway_Hierarchy2\tMap_ID\tMap_Name\tcpdName\tcpdID\tNum_cpd\tURL\n')
        cpdID_list, cpdName_list = defaultdict(list), defaultdict(list)

        for i, j in query_cpd_dict.items():
            if j:
                ws3.append(f'{i}\t{j}'.split('\t'))
                url = f'http://rest.kegg.jp/get/cpd:{j}'
                tmp = requests.get(url).text.replace('\n', '')  #替换全文中的换行符
                ##代谢物名称
                name_com = re.compile('NAME(.*)FORMULA')
                cpdName = name_com.search(tmp).group(1).replace(' ', '') if name_com.search(tmp) else ''
                # ##代谢物通路
                if re.search('MODULE', tmp):
                    pathway_com = re.compile('PATHWAY(.*)MODULE')
                    pathway_search = pathway_com.search(tmp)
                else:
                    pathway_com = re.compile('PATHWAY(.*)ENZYME')
                    pathway_search = pathway_com.search(tmp)
                if pathway_search:
                    pathwayList = pathway_search.group(1).split('   ')
                    pathwayList = [i.strip() for i in pathwayList if i]
                    for p in pathwayList:
                        p = p.split('  ')
                        map_id = p[0]
                        ko_id = map_id.replace('map', species)
                        if ko_id in specific:
                            map_name = p[1]
                            cpdID_list[map_id].append(j)
                            cpdName_list[map_name].append(cpdName)
                            map_url = f'http://www.kegg.jp/kegg-bin/show_pathway?{map_id}+{j}'
                            f1.write(f'{i}\t{j}\t{cpdName}\t{map_id}\t{map_name}\t{map_url}\n')
                            ws1.append(f'{i}\t{j}\t{cpdName}\t{map_id}\t{map_name}\t{map_url}'.split('\t'))
                else:
                    f1.write(f'{i}\t{j}\t{cpdName}\n')
                    ws1.append(f'{i}\t{j}\t{cpdName}'.split('\t'))
            else:
                f1.write(f'{i}\n')
                ws1.append(f'{i}\t'.split('\t'))
                ws3.append(f'{i}\t'.split('\t'))
        for k, v in zip(cpdID_list.items(), cpdName_list.items()):
            pathway1 = fb_dict.get(k[0]).split('\t')[-1] if fb_dict.get(k[0]) else ''
            pathway2 = fb_dict.get(k[0]).split('\t')[1] if fb_dict.get(k[0]) else ''
            new_cpdName = '|'.join(v[1])
            new_cpdID = '+'.join(k[1])
            numcpd = str(len(k[1]))
            url = f'http://www.kegg.jp/kegg-bin/show_pathway?{k[0]}+{new_cpdID}'
            f2.write(f'{pathway1}\t{pathway2}\t{k[0]}\t{v[0]}\t{new_cpdName}\t{new_cpdID}\t{numcpd}\t{url}\n')
            ws2.append(f'{pathway1}\t{pathway2}\t{k[0]}\t{v[0]}\t{new_cpdName}\t{new_cpdID}\t{numcpd}\t{url}'.split('\t'))
        wb.save(os.path.join(path, groupvs, 'KEGG', 'kegg.xlsx'))
        fd.close()
        fq.close()
        f1.close()
        f2.close()

def download_map(path):
    for groupvs in groupvsList(path):
        os.system('Rscript {} {} {}'.format(os.path.join(os.getcwd(), 'res\\kegg_html_meta.R'), f'{path}\\{groupvs}\\KEGG\\', os.path.join(os.getcwd(), 'res\\database\\template.html')))

def check(path):
    for groupvs in groupvsList(path):
        with open(os.path.join(path, groupvs, 'KEGG', 'map2query.txt')) as f:
            f.readline()
            c1 = 0
            map_list1 = [i.split('\t')[2] for i in f]
            map_list2 = [os.path.basename(i).split('.')[0] for i in glob.glob(os.path.join(path, groupvs, 'KEGG', 'map', '*.png'))]

            check = set(map_list1) - set(map_list2)
            if check:
                return check
            else:
                return 'OK'


def CpReport(path, tmp_type):
    if not tmp_dict[tmp_type] in ['dl', 'zc']:

        if os.path.exists(f'{path}\\报告及附件'):
            shutil.rmtree(f'{path}\\报告及附件')
        os.makedirs(f'{path}\\报告及附件')
        for file in os.listdir(path):
            if re.search('QC_RSD|定量结果|sheetnames|newname', file, re.I):
                shutil.copy(os.path.join(path, file), f'{path}\\报告及附件')

        for groupvs in groupvsList(path):
            os.makedirs(f'{path}\\报告及附件\\{groupvs}\\Metaboanalyst_Data')
            shutil.copy(f'{path}\\{groupvs}\\data_metaboanalyst.xls', f'{path}\\报告及附件\\{groupvs}')
            shutil.copy(f'{path}\\{groupvs}\\flitered_data_metaboanalyst.xls', f'{path}\\报告及附件\\{groupvs}')
            shutil.copytree(f'{path}\\{groupvs}\\Metaboanalyst_Data\\Heatmap', f'{path}\\报告及附件\\{groupvs}\\Metaboanalyst_Data\\Heatmap')
            shutil.copytree(f'{path}\\{groupvs}\\Metaboanalyst_Data\\Overview', f'{path}\\报告及附件\\{groupvs}\\Metaboanalyst_Data\\Overview')
            shutil.copytree(f'{path}\\{groupvs}\\Metaboanalyst_Data\\Boxplot', f'{path}\\报告及附件\\{groupvs}\\Metaboanalyst_Data\\Boxplot')

            if os.path.exists(f'{path}\\{groupvs}\\Metaboanalyst_Data\\Barplot'):
                shutil.copytree(f'{path}\\{groupvs}\\Metaboanalyst_Data\\Barplot', f'{path}\\报告及附件\\{groupvs}\\Metaboanalyst_Data\\Barplot')

            if os.path.exists(f'{path}\\{groupvs}\\KEGG\\kegg.xlsx'):
                os.makedirs(f'{path}\\报告及附件\\{groupvs}\\KEGG')
                shutil.copy(f'{path}\\{groupvs}\\KEGG\\kegg.xlsx', f'{path}\\报告及附件\\{groupvs}\\KEGG')
                shutil.copytree(f'{path}\\{groupvs}\\KEGG\\map', f'{path}\\报告及附件\\{groupvs}\\KEGG\\map')

