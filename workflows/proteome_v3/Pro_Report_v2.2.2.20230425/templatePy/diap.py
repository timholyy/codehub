# -*- coding: future_fstrings -*-     # should work even without -*-

import os
import re
import sys
import math
import datetime
import pandas as pd
#import self as self

pd.options.mode.chained_assignment = None
from templatePy.template import extract_top
from templatePy.template import Template
from collections import Counter
from collections import OrderedDict
# from docx import Document
from docx.shared import Inches
from docx.shared import Cm
from docx.shared import Pt
from docx.shared import RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.oxml.ns import qn

def statistic_dda(file):
    df = pd.read_csv(file,header=0,sep="\t")
    a = df.ModifiedPeptide.dropna().tolist()
    b = list(set(a))
    dda_pep = 0
    for each in b:
        n = each.count("[Phospho")
        if n > 0:
            dda_pep += 1
    a = df.ProteinGroups.dropna().tolist()
    b = list(set(a))
    dda_pro = len(b)
    ModifiedPeptide = df.ModifiedPeptide.dropna().tolist()
    c = list(set(ModifiedPeptide))
    setn = 0
    for each in c:
        n = each.count("[Phospho")
        setn += n
    return setn,dda_pep,dda_pro

class DIAP(Template):
    def __init__(self, path,types):
        os.chdir(path)
        self.types = types

        information_file = [i for i in os.listdir('.') if re.search('infor?mation', i, re.I)]
        if information_file:
            if 'xls' in information_file[0]:
                projectinfo = pd.read_excel(information_file[0], index_col=0, header=None)
            elif information_file[0].endswith('csv'):
                projectinfo = pd.read_csv(information_file[0], index_col=0, header=None)
            elif information_file[0].endswith('txt'):
                projectinfo = pd.read_csv(information_file[0], index_col=0, sep='\t', header=None)
        else:
            print('Error:该项目下无project information表')

        index_list = projectinfo.index.tolist()
        groupvs = [i for i in index_list if re.search('比较组', i)]
        self.sampleInfo = pd.read_csv('samples.txt', sep='\t', header=None)
        def ab(df):return len(df.values)
        self.samples_data = pd.DataFrame(self.sampleInfo.groupby(2)[1].apply(ab))  ## 多行合并一行
        self.samples_data.insert(0,'group', self.samples_data.index.tolist())
        self.samples_data = self.samples_data[self.samples_data["group"] != "QC"]
        self.samples_data.insert(0,'index', range(1, self.samples_data.shape[0] + 1))

        self.school = projectinfo.loc['委托单位'][1]
        self.project_name = projectinfo.loc['项目名称'][1]
        self.project_num = projectinfo.loc['项目编号'][1]
        self.sample_num = projectinfo.loc['样品数量'][1]
        self.species = projectinfo.loc['物种'][1]
        self.groupvs = str(projectinfo.loc[groupvs[0]][1])
        self.database = projectinfo.loc['数据库'][1]


        ### DDA文件读写
        #DDAlist = [i for i in os.listdir(path) if "_phospho_" in i]
        #for each in DDAlist:
        #    if "phospho_DirectDIA_Library.xls" in each:
        #        DDA1 = each
        #        continue
        #setn,dda_pep,dda_pro = statistic_dda(DDA1)
        #self.setn = setn
        #self.dda_pep = dda_pep
        #self.dda_pro = dda_pro

        # DDA鉴定结果表
        ddastatistic = pd.read_csv(os.path.join('Evaluation', 'DDAPhosphoStatistic.csv'))
        self.ddastatistic = [str(j) for i in ddastatistic.values.T.tolist() for j in i]
        self.setn = self.ddastatistic[0]
        self.dda_pep = self.ddastatistic[1]
        self.dda_pro = self.ddastatistic[2]
        
        # 鉴定结果表
        statistic = pd.read_csv(os.path.join('Evaluation', 'AllPhosphoStatistic.csv'))
        self.statistic_list = [str(j) for i in statistic.values.T.tolist() for j in i]

        # 单个样本鉴定结果表
        self.statistics = pd.read_csv(os.path.join('Evaluation', 'singlePhosphoStatistic.csv'))

        # 原始记录
        self.origi_record = pd.read_excel('原始记录.xls', sheet_name=0).fillna('')
        self.fc = float(self.origi_record[self.origi_record.iloc[:, 0] == '差异倍数'].iloc[0, 1])

        # Kinase文件“
        self.PhosphoSitesIdentified = 0
        self.PhosphoSitesQuantified = 0
        self.PhosphoPeptidesIdentified = 0
        self.PhosphoPeptidesQuantified = 0
        self.PhosphoProteinsIdentified = 0
        self.PhosphoProteinsQuantified = 0
        self.diff_kinase_df = pd.DataFrame()
        filelist = os.listdir(path)
        for each in filelist:
            if "_vs_" in each:
                if os.path.exists(os.path.join(path,each,"Kinase")):
                    kinasatistic = os.path.join(path,each,"Kinase/KinaseSatistic.txt")
                    KinaData = pd.read_csv(kinasatistic,header=None,index_col=0, sep='\t',)
                    self.PhosphoSitesIdentified += KinaData.loc["PhosphoSitesIdentified"]
                    self.PhosphoSitesQuantified += KinaData.loc["PhosphoSitesQuantified"]
                    self.PhosphoPeptidesIdentified += KinaData.loc["PhosphoPeptidesIdentified"]
                    self.PhosphoPeptidesQuantified += KinaData.loc["PhosphoPeptidesQuantified"]
                    self.PhosphoProteinsIdentified += KinaData.loc["PhosphoProteinsIdentified"]
                    self.PhosphoProteinsQuantified += KinaData.loc["PhosphoProteinsQuantified"]
                    diff_series = pd.Series([each,str(int(KinaData.loc["SignificantlyUp"])),str(int(KinaData.loc["SignificantlyDown"])),
                                         str(int(KinaData.loc["Presence"])),str(int(KinaData.loc["Absence"]))])
                    self.diff_kinase_df = self.diff_kinase_df.append(diff_series,ignore_index=True)


        go_file = os.path.join(self.groupvs, 'go', 'GO.xlsx')
        self.go = pd.read_excel(go_file, sheet_name=None)
        self.goEnrich_top5 = extract_top(self.go, 'goEnrich')[0]


        kegg_file = os.path.join(self.groupvs, 'kegg', 'kegg.xlsx')
        kegg = pd.read_excel(kegg_file, sheet_name=None)
        self.keggEnrich_top5, self.pathway = extract_top(kegg, 'keggEnrich')
        self.keggID = extract_top(kegg, 'keggID')[0][0]

        if self.groupvs != 'nan':
            go_file = os.path.join(self.groupvs, 'go', 'GO.xlsx')
            self.go = pd.read_excel(go_file, sheet_name=None)
            self.goEnrich_top5 = extract_top(self.go, 'goEnrich')[0]

            kegg_file = os.path.join(self.groupvs, 'kegg', 'kegg.xlsx')
            self.kegg = pd.read_excel(kegg_file, sheet_name=None)
            self.keggEnrich_top5, self.pathway = extract_top(self.kegg, 'keggEnrich')
            self.keggID = extract_top(self.kegg, 'keggID')[0][0]
        else:
            self.go = self.goEnrich_top5 = None
            self.kegg = self.keggEnrich_top5 = self.pathway = None
            self.keggID = None



    def header(self, paragraphs):
        today = str(datetime.date.today())
        pa = paragraphs[5].add_run(self.project_name)
        self.paragraph_format(pa, size=12, family=u'微软雅黑')
        pa = paragraphs[6].add_run(self.school)
        self.paragraph_format(pa, size=12, family=u'微软雅黑')
        pa = paragraphs[7].add_run(self.project_num)
        self.paragraph_format(pa, size=12, family=u'微软雅黑')
        pa = paragraphs[8].add_run(today)
        self.paragraph_format(pa, size=12, family="微软雅黑")


    def table_data(self, tables):
        # 表一
        summary1 = tables[0]
        self.paragraph_format(summary1.cell(2, 0).paragraphs[0].add_run(self.species), size=9, family='Arial')
        self.paragraph_format(summary1.cell(2, 1).paragraphs[0].add_run(self.database), size=9, family='Arial')

        # sampleInfo.iloc[:, 0] = sampleInfo.iloc[:, 0].apply(lambda x: re.sub('-\d+$', '', x))
        def ab(df):
            return ';'.join(df.values)
        # 表二
        samples_data = pd.DataFrame(self.sampleInfo.groupby(2)[1].apply(ab))  ## 多行合并一行
        samples_data.insert(0, '', samples_data.index.tolist())
        self.insert_table(samples_data, tables[1])

        # 表三 建库结果：
        self.paragraph_format(tables[2].cell(2, 1).paragraphs[0].add_run(str(int(self.setn))), size=10,
                              family='Arial')
        self.paragraph_format(tables[2].cell(2, 2).paragraphs[0].add_run(str(int(self.dda_pep))), size=10,
                              family='Arial')
        self.paragraph_format(tables[2].cell(2, 3).paragraphs[0].add_run(str(int(self.dda_pro))), size=10,
                              family='Arial')

        # 表四 鉴定结果表 表八
        statistic_df4 = pd.DataFrame([self.statistic_list[i] for i in range(0,7,2)]).T
        statistic_df = pd.DataFrame(self.statistic_list).T
        self.insert_table(statistic_df4, tables[3])
        self.insert_table(statistic_df, tables[7])

        # 表五 差异分析 表十
        diff_table = tables[4]
        tmp_text = diff_table.cell(1, 1).text
        if 'upRatio' in tmp_text:
            tmp_text = tmp_text.replace('upRatio', str(self.fc))
            diff_table.cell(1, 1).text = ''
            diff_table.cell(1, 1).paragraphs[0].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
            diff_table.cell(1, 1).vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            self.paragraph_format(diff_table.cell(1, 1).paragraphs[0].add_run(tmp_text), size=9, family='Arial')
        record_diff = self.record(self.origi_record)
        self.insert_table(record_diff, tables[4])
        self.insert_table(record_diff, tables[9])

        # 表六  功能分析表
        func_table = tables[5]
        self.paragraph_format(func_table.cell(2, 0).paragraphs[0].add_run(self.groupvs), size=9, family='Arial')
        self.paragraph_format(func_table.cell(8, 0).paragraphs[0].add_run(self.groupvs), size=9, family='Arial')
        if self.goEnrich_top5:
            for i in range(len(self.goEnrich_top5)):
                self.paragraph_format(func_table.cell(i + 2, 1).paragraphs[0].add_run(self.goEnrich_top5[i]), size=9,
                                      family='Arial')
        if self.keggEnrich_top5:
            for i in range(len(self.keggEnrich_top5)):
                self.paragraph_format(func_table.cell(i + 8, 1).paragraphs[0].add_run(self.keggEnrich_top5[i]), size=9,
                                      family='Arial')

        # 表七，建库结果统计表
        self.paragraph_format(tables[6].cell(1, 1).paragraphs[0].add_run(str(int(self.setn))), size=10,
                              family='Arial')
        self.paragraph_format(tables[6].cell(1, 2).paragraphs[0].add_run(str(int(self.dda_pep))), size=10,
                              family='Arial')
        self.paragraph_format(tables[6].cell(1, 3).paragraphs[0].add_run(str(int(self.dda_pro))), size=10,
                              family='Arial')

       # 表九，单个样本鉴定结果统计表
        self.insert_table(self.statistics, tables[8])

        # 表十一 激酶中磷酸化位点、肽段数量统计表
        self.paragraph_format(
            tables[10].cell(2, 0).paragraphs[0].add_run(str(int(self.PhosphoSitesIdentified))), size=10,
            family='Arial')
        self.paragraph_format(
            tables[10].cell(2, 1).paragraphs[0].add_run(str(int(self.PhosphoSitesQuantified))), size=10,
            family='Arial')
        self.paragraph_format(
            tables[10].cell(2, 2).paragraphs[0].add_run(str(int(self.PhosphoPeptidesIdentified))), size=10,
            family='Arial')
        self.paragraph_format(
            tables[10].cell(2, 3).paragraphs[0].add_run(str(int(self.PhosphoPeptidesQuantified))), size=10,
            family='Arial')
        self.paragraph_format(
            tables[10].cell(2, 4).paragraphs[0].add_run(str(int(self.PhosphoProteinsIdentified))), size=10,
            family='Arial')
        self.paragraph_format(
            tables[10].cell(2, 5).paragraphs[0].add_run(str(int(self.PhosphoProteinsQuantified))), size=10,
            family='Arial')

        # 表十二 激酶中磷酸化肽段定量差异结果统计表
        if os.path.exists(os.path.join(self.groupvs, 'Kinase')):
            self.insert_table(self.diff_kinase_df, tables[11])



    def text_png_data(self, document, paragraphs):
        if os.path.exists(os.path.join('Venn')):
            pep_venns = [i for i in os.listdir(os.path.join('Venn')) if re.search('png', i)]
            pep_venn2 = [i for i in pep_venns if re.search("Set",i)]
        if os.path.exists(os.path.join('Vennpro')):
            pro_venns = [i for i in os.listdir(os.path.join('Vennpro')) if re.search('png', i)]
            pro_venn2 = [i for i in pro_venns if re.search("Set",i)]
        if all([self.go, self.kegg]):
            keggID = extract_top(self.kegg, 'keggID')[0][0]
            bp_top = extract_top(self.go, 'BP')[0]
            mf_top = extract_top(self.go, 'MF')[0]
            cc_top = extract_top(self.go, 'CC')[0]
            map2query_top5 = extract_top(self.kegg, 'map2query')[0]
        else:
            keggID = bp_top = mf_top = cc_top = map2query_top5 = ''
        groupNum = str(len(set(self.sampleInfo.iloc[:, 2])))
        Num = list(Counter(self.sampleInfo.iloc[:, 2]).values())
        Num = [str(i) for i in Num]
        Num = ','.join(list(set(Num))) if len(set(Num)) > 1 else str(Num[0])
        total_num = str(len(self.sampleInfo.iloc[:, 2]))
        if os.path.exists(os.path.join('Evaluation', 'ModifiedSiteAnnot.txt')):
            with open(os.path.join('Evaluation', 'ModifiedSiteAnnot.txt')) as fs:
                tmp1 = fs.readline().strip().split('>=')
                percent_pro = tmp1[0].strip('"')
                site_num1 = tmp1[1].split('sites')[0].strip()
                tmp2 = fs.readline().strip().split('=')
                xx_pro = tmp2[0].strip('"')
                site_num2 = tmp2[1].split('sites')[0].strip()
                mean_freq = fs.readline().strip().split('=')[1].strip('"').replace('%', '')

        #######  dia相关
        if os.path.exists('WGCNA'):
            color = 'blue'
            if os.path.exists(os.path.join('WGCNA', 'Module_Enrichment', color)):
                wgcna_enrich = os.path.join('WGCNA', 'Module_Enrichment', color)
            else:
                wgcna_enrich = os.listdir(os.path.join('WGCNA', 'Module_Enrichment'))[0]
                color = os.path.basename(wgcna_enrich)

        cv_png = [i for i in os.listdir(os.path.join('附件3')) if re.search('.*?CV.png', i, re.I)]
        #if cv_png:
        #    CV_median = cv_png[0].split(' ')[1].replace('%.png','')

########################## 插入图片
        for i, p in enumerate(paragraphs):
            if 'sample_num' in p.text:
                find_num = len(re.findall("sample_num",p.text))
                self.text_replace(p,['sample_num']*find_num,[str(self.sample_num)]*find_num)
            if 'upRatio' in p.text:
                find_num = len(re.findall('upRatio', p.text))
                self.text_replace(p, ['upRatio'] * find_num, [str(self.fc)] * find_num)
            if 'downRatio' in p.text:
                find_num = len(re.findall('downRatio', p.text))
                self.text_replace(p, ['downRatio'] * find_num, [str(round(1 / self.fc, 2))] * find_num)
            if 'groupvs' in p.text:
                self.text_replace(p, ['groupvs'], [self.groupvs])
            if 'BP-TOP5' in p.text:
                if all([len(bp_top) == 0, len(mf_top) == 0, len(cc_top) == 0]):
                    self.text_replace(p, ['，发生了显著性变化'], [''])
                if bp_top:
                    self.text_replace(p, ['BP-TOP5'], [', '.join(bp_top)])
                else:
                    self.text_replace(p, ['BP-TOP5等重要生物学过程'], ['无P值小于0.05的显著性生物学过程'])
            if 'MF-TOP5' in p.text:
                if mf_top:
                    self.text_replace(p, ['MF-TOP5'], [', '.join(mf_top)])
                else:
                    self.text_replace(p, ['MF-TOP5等分子功能'], ['无P值小于0.05的显著性分子功能'])
            if 'CC-TOP5' in p.text:
                if cc_top:
                    self.text_replace(p, ['CC-TOP5'], [', '.join(cc_top)])
                else:
                    self.text_replace(p, ['CC-TOP5等定位蛋白质'], ['无P值小于0.05的显著性定位蛋白'])
            if 'kegg-map2query-top5' in p.text:
                self.text_replace(p, ['kegg-map2query-top5'], [', '.join(map2query_top5)])
            if 'KeggEnrich-top5' in p.text:
                if self.keggEnrich_top5:
                    self.text_replace(p, ['KeggEnrich-top5', 'KeggEnrich-top1'],
                                      [', '.join(self.keggEnrich_top5), self.pathway])
                else:
                    if self.pathway:
                        self.text_replace(p, ['KeggEnrich-top5等重要通路发生了显著变化', 'KeggEnrich-top1'],
                                          ['该比较组无P值小于0.05的显著性富集通路', self.pathway])
            if 'Percentage' in p.text:
                self.text_replace(p, ['Percentage', 'Median Score'], [self.percentage, self.medianScore])
            if 'groupNum' in p.text:
                self.text_replace(p, ['groupNum', 'Num', 'total'], [groupNum, Num, total_num])

            if '[Statistic]' in p.text:
                statistic_file = [i for i in os.listdir('Evaluation') if re.search('PhosphoStatistic.png', i, re.I)]
                if statistic_file:
                    self.insert_png(p, '[Statistic]', os.path.join('Evaluation', statistic_file[0]))
            if '[venn1]' in p.text:
                is_replace = self.insert_png(p, '[venn1]', os.path.join('Evaluation', 'Venn', '组内',
                                                                        f'venn_{self.groupvs.split("_vs_")[0]}.png'))
                if is_replace == False:
                    p.clear()
                    self.paragraph_format(p.add_run('该项目无组内韦恩图'), size=10.5, family=u'微软雅黑')
            if '[venn2]' in p.text:
                if venn2:
                    self.insert_png(p, '[venn2]', os.path.join('Evaluation', 'Venn', '组间', f'{venn2[0]}'))
                else:
                    p.clear()
                    self.paragraph_format(p.add_run('该项目无法进行组间韦恩图绘制'), size=10.5, family=u'微软雅黑')
                    self.delete_paragraph(paragraphs, [i + 1])
            if '[pro_diff]' in p.text:
                self.insert_png(p, '[pro_diff]', os.path.join('Evaluation', 'dif_display_pro.png'))
            if '[volcano]' in p.text:
                is_replace = self.insert_png(p, '[volcano]', os.path.join('Volcano', f'Volcano_Plot_{self.groupvs}.png'))
                if is_replace == False:
                    self.text_replace(paragraphs[i - 1], ['，如下图'], [''])
                    p.clear()
                    self.paragraph_format(p.add_run('该项目结果无法进行火山图绘制。'), size=10.5, family=u'微软雅黑')
                    self.delete_paragraph(paragraphs, list(range(i + 1, i + 6)))
            if '[cluster]' in p.text:
                if os.path.exists(os.path.join(self.groupvs, 'CLUSTER')):
                    self.insert_png(p, '[cluster]', os.path.join(self.groupvs, 'CLUSTER', 'cluster1.png'))
                elif os.path.exists(os.path.join(self.groupvs, 'cluster')):
                    self.insert_png(p, '[cluster]', os.path.join(self.groupvs, 'cluster', 'cluster1.png'))
            if '[cluster_fc]' in p.text:
                if os.path.exists(os.path.join(self.groupvs, 'CLUSTER')):
                    self.insert_png(p, '[cluster_fc]', os.path.join('Evaluation','cluster_FC.png'))
                elif os.path.exists(os.path.join(self.groupvs, 'cluster')):
                    self.insert_png(p, '[cluster_fc]', os.path.join('Evaluation','cluster_FC.png'))
            if '[Subcellular_Localization]' in p.text:
                self.insert_png(p, '[Subcellular_Localization]',
                                os.path.join(self.groupvs, 'cello', 'Subcellular_Localization.png'))
            if '[TopDomainStat]' in p.text:
                self.insert_png(p, '[TopDomainStat]', os.path.join(self.groupvs, 'domain', 'TopDomainStat.png'))
            if '[Domain_Enrichment]' in p.text:
                self.insert_png(p, '[Domain_Enrichment]', os.path.join(self.groupvs, 'domain', 'Domain_Enrichment.png'))
            if '[GOLevel2]' in p.text:
                self.insert_png(p, '[GOLevel2]', os.path.join(self.groupvs, 'go', 'GOLevel2.png'))
            if '[BP_Enrichment]' in p.text:
                self.insert_png(p, '[BP_Enrichment]', os.path.join(self.groupvs, 'go', 'BP_Enrichment.png'))
            if '[CC_Enrichment]' in p.text:
                self.insert_png(p, '[CC_Enrichment]', os.path.join(self.groupvs, 'go', 'CC_Enrichment.png'))
            if '[MF_Enrichment]' in p.text:
                self.insert_png(p, '[MF_Enrichment]', os.path.join(self.groupvs, 'go', 'MF_Enrichment.png'))
            if '[BP_DAG]' in p.text:
                self.insert_png(p, '[BP_DAG]', os.path.join(self.groupvs, 'go', 'BP_DAG.png'))
            if '[CC_DAG]' in p.text:
                self.insert_png(p, '[CC_DAG]', os.path.join(self.groupvs, 'go', 'CC_DAG.png'))
            if '[MF_DAG]' in p.text:
                self.insert_png(p, '[MF_DAG]', os.path.join(self.groupvs, 'go', 'MF_DAG.png'))
            if '[TopMapStat]' in p.text:
                self.insert_png(p, '[TopMapStat]', os.path.join(self.groupvs, 'kegg', 'TopMapStat.png'))
            if '[TopMapStat_level2]' in p.text:
                self.insert_png(p, '[TopMapStat_level2]', os.path.join(self.groupvs, 'kegg', 'TopMapStat_level2.png'))
            if '[KEGG_Enrichment]' in p.text:
                self.insert_png(p, '[KEGG_Enrichment]', os.path.join(self.groupvs, 'kegg', 'KEGG_Enrichment.png'))
            if '[kegg_pathway]' in p.text:
                self.insert_png(p, '[kegg_pathway]', os.path.join(self.groupvs, 'kegg', 'map', f'{keggID}.png'))
            if '[ppi]' in p.text:
                self.insert_png(p, '[ppi]', os.path.join(self.groupvs, 'ppi', 'ppi.png'))
            if '[Module_ppi]' in p.text:
                is_replace = self.insert_png(p, '[Module_ppi]', os.path.join(self.groupvs, 'ppi', 'Module_ppi.png'))
                if is_replace == False:
                    paragraphs[i - 1].clear()
                    self.paragraph_format(paragraphs[i - 1].add_run('该比较组PPI结果无法进行蛋白网络模块分析。'), size=10.5,
                                          family=u'微软雅黑')
                    self.delete_paragraph(paragraphs, [i, i + 1])
            if '[mass_error]' in p.text:
                mass_error_file = [i for i in os.listdir('Evaluation') if re.search('mass.*.png', i, re.I)]
                if mass_error_file:
                    self.insert_png(p, '[mass_error]', os.path.join('Evaluation', mass_error_file[0]))
                else:
                    if '图3' in paragraphs[i - 2].text:
                        self.text_replace(paragraphs[i - 2],
                                          ['如下图1所示，所有鉴定肽段的质量偏差主要分布在10ppm以内，说明鉴定结果准确可靠。然后', '图2', '图3'],
                                          ['', '图1', '图2'], family_ch=u'微软雅黑', family_en=u'微软雅黑')
                        self.delete_paragraph(paragraphs, list(range(i - 1, i + 5)))
                        self.text_replace(paragraphs[i + 5], ['5.2.2'], ['5.2.1'], size=12, bold=True)
                        self.text_replace(paragraphs[i + 11], ['5.2.3'], ['5.2.2'], size=12, bold=True)
            if '[Andromeda_Score_Distribution]' in p.text:
                score_file = [i for i in os.listdir('Evaluation') if re.search('score.*.png', i, re.I)]
                if score_file:
                    self.insert_png(p, '[Andromeda_Score_Distribution]', os.path.join('Evaluation', score_file[0]))
            if '[Ratio_Distribution]' in p.text:
                self.insert_png(p, '[Ratio_Distribution]',
                                os.path.join('Ratio_distribution', f'Ratio_Distribution_{self.groupvs}.png'))
            if '[MW_Distribution]' in p.text:
                self.insert_png(p, '[MW_Distribution]', os.path.join('Evaluation', 'Molecular_Weight_Distribution.png'))
            if '[pI_Distribution]' in p.text:
                self.insert_png(p, '[pI_Distribution]', os.path.join('Evaluation', 'pI_Distribution.png'))
            if '[PepLength_Distribution]' in p.text:
                pepLen_file = [i for i in os.listdir('Evaluation') if re.search('Length', i, re.I)]
                if pepLen_file:
                    self.insert_png(p, '[PepLength_Distribution]', os.path.join('Evaluation', pepLen_file[0]))
            if '[Protein_Sequence_Coverage_Distribution]' in p.text:
                self.insert_png(p, '[Protein_Sequence_Coverage_Distribution]',
                                os.path.join('Evaluation', 'Protein_Sequence_Coverage_Distribution.png'))
            if '[Peptide_Count_Distribution]' in p.text:
                self.insert_png(p, '[Peptide_Count_Distribution]',
                                os.path.join('Evaluation', 'Peptide_Count_Distribution.png'))

            ### 磷酸化####
            if 'pro_pep_site' in p.text:
                pro_pep_site = '、'.join([self.statistic_list[4], self.statistic_list[2], self.statistic_list[0]])
                self.text_replace(p, ['pro_pep_site', 'pho_num1', 'pho_num2', 'pho_num3'],
                                  [pro_pep_site, self.statistic_list[-1], self.statistic_list[3],
                                   self.statistic_list[1]])
            if 'percent_pro' in p.text:
                self.text_replace(p, ['percent_pro', 'site_num1', 'xx_pro', 'site_num2'],
                                  [percent_pro, site_num1, xx_pro, site_num2])
            if 'mean_freq' in p.text:
                self.text_replace(p, ['mean_freq'], [mean_freq])
            if 'group1' in p.text:
                if self.groupvs != 'nan':
                    self.text_replace(p, ['group1', 'group2'],
                                      [self.groupvs.split('_vs_')[0], self.groupvs.split('_vs_')[1]])
            if '[PhosphorylatedSitesInPro]' in p.text:
                siteinpro_file = [i for i in os.listdir('Evaluation') if re.search('sitesinpro.png', i, re.I)]
                if siteinpro_file:
                    self.insert_png(p, '[PhosphorylatedSitesInPro]', os.path.join('Evaluation', siteinpro_file[0]))
            if '[PhosphorylatedFrequency]' in p.text:
                frequency_file = [i for i in os.listdir('Evaluation') if re.search('Frequency.png', i, re.I)]
                if frequency_file:
                    self.insert_png(p, '[PhosphorylatedFrequency]', os.path.join('Evaluation', frequency_file[0]))
            if '[Phospho_STY_Distribution]' in p.text:
                self.insert_png(p, '[Phospho_STY_Distribution]',
                                os.path.join('Evaluation', 'Phospho_STY_Distribution.png'))
            if '[inner1_venn]' in p.text:
                is_replace = self.insert_png(p, '[inner1_venn]', os.path.join('Evaluation', 'Venn', '组内',
                                                                              f'venn_Pro_{self.groupvs.split("_vs_")[0]}.png'))
                if is_replace == False:
                    p.clear()
                    self.paragraph_format(p.add_run('该项目无法进行韦恩图绘制'), size=10.5, family=u'微软雅黑')
            if '[inner2_venn]' in p.text:
                is_replace = self.insert_png(p, '[inner2_venn]', os.path.join('Evaluation', 'Venn', '组内',
                                                                              f'venn_Pep_{self.groupvs.split("_vs_")[0]}.png'))
                if is_replace == False:
                    p.clear()
                    self.paragraph_format(p.add_run('该项目无法进行韦恩图绘制'), size=10.5, family=u'微软雅黑')
            if '[all_pro_venn]' in p.text:
                if pro_venn2:
                    self.insert_png(p, '[all_pro_venn]', os.path.join('Vennpro', pro_venn2[0]))
            if '[all_pep_venn]' in p.text:
                if pep_venn2:
                    self.insert_png(p, '[all_pep_venn]',os.path.join('Venn', pep_venn2[0]))
            if os.path.exists('motif'):
                if '[motif_count]' in p.text:
                    self.insert_png(p, '[motif_count]', os.path.join('motif', 'motif_count.png'))
                if '[motif_fold]' in p.text:
                    self.insert_png(p, '[motif_fold]', os.path.join('motif', 'motif_fold.png'))
                if '[motif_fold_all]' in p.text:
                    if os.path.exists(os.path.join('motif', 'motif_fold.txt')):
                        self.delete_paragraph(paragraphs, [i])
                        motif_all = pd.read_csv(os.path.join('motif', 'motif_fold.txt'), sep='\t', header=None).head(6)
                        motif_all_list = motif_all.iloc[:, 1].tolist()
                        if len(motif_all_list) < 4:
                            motif_all_table = document.add_table(rows=2, cols=len(motif_all_list), style='Table Grid')
                        elif len(motif_all_list) == 4:
                            motif_all_table = document.add_table(rows=4, cols=2, style='Table Grid')
                        else:
                            motif_all_table = document.add_table(rows=4, cols=3, style='Table Grid')
                        self.table_center(motif_all_table)
                        self.move_table_after(motif_all_table, paragraphs[i - 1])
                        for j in range(len(motif_all_list)):
                            if j < 2:
                                self.paragraph_format(motif_all_table.cell(0, j).paragraphs[0].add_run(
                                    f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial', bold=True)
                                run = motif_all_table.cell(1, j).paragraphs[0].add_run()
                                run.add_picture(os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                                width=Inches(1.5))
                            elif j == 2 or j == 3:
                                if len(motif_all_list) < 4:
                                    self.paragraph_format(motif_all_table.cell(0, j).paragraphs[0].add_run(
                                        f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial', bold=True)
                                    run = motif_all_table.cell(1, j).paragraphs[0].add_run()
                                    run.add_picture(os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                                    width=Inches(1.5))
                                elif len(motif_all_list) == 4:
                                    self.paragraph_format(motif_all_table.cell(2, j - 2).paragraphs[0].add_run(
                                        f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial', bold=True)
                                    run = motif_all_table.cell(3, j - 2).paragraphs[0].add_run()
                                    run.add_picture(os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                                    width=Inches(1.5))
                                else:
                                    if j == 2:
                                        self.paragraph_format(motif_all_table.cell(0, j).paragraphs[0].add_run(
                                            f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial',
                                                              bold=True)
                                        run = motif_all_table.cell(1, j).paragraphs[0].add_run()
                                        run.add_picture(
                                            os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                            width=Inches(1.5))
                                    else:
                                        self.paragraph_format(motif_all_table.cell(2, j - 3).paragraphs[0].add_run(
                                            f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial',
                                                              bold=True)
                                        run = motif_all_table.cell(3, j - 3).paragraphs[0].add_run()
                                        run.add_picture(
                                            os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                            width=Inches(1.5))
                            else:
                                self.paragraph_format(motif_all_table.cell(2, j - 3).paragraphs[0].add_run(
                                    f'Motif{str(j + 1)}:{motif_all_list[j]}'), size=10.5, family='Arial', bold=True)
                                run = motif_all_table.cell(3, j - 3).paragraphs[0].add_run()
                                run.add_picture(os.path.join('motif', f'{motif_all_list[j].replace(".", "x")}.png'),
                                                width=Inches(1.5))
                    else:
                        p.clear()
                        if 'p' in self.types:
                            self.paragraph_format(p.add_run('磷酸化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'a' in self.types:
                            self.paragraph_format(p.add_run('乙酰化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'g' in self.types:
                            self.paragraph_format(p.add_run('泛素化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'n' in self.types:
                            self.paragraph_format(p.add_run('糖基化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 's' in self.types:
                            self.paragraph_format(p.add_run('琥珀酰化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'y' in self.types:
                            self.paragraph_format(p.add_run('酪氨酸磷酸化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑',
                                                  bold=True)
                        if 'm' in self.types:
                            self.paragraph_format(p.add_run('丙二酰化肽段在数据库中无motif'), size=10.5, family=u'微软雅黑', bold=True)

                        self.delete_paragraph(paragraphs, list(range(i + 6, i + 13)))

                if '[motif_up]' in p.text:
                    if os.path.exists(os.path.join(self.groupvs, 'motif', 'up', 'motif_fold.txt')):
                        self.delete_paragraph(paragraphs, [i])
                        motif_up = pd.read_csv(os.path.join(self.groupvs, 'motif', 'up', 'motif_fold.txt'), sep='\t',
                                               header=None).head(3)
                        motif_up_list = motif_up.iloc[:, 1].tolist()
                        motif_up_table = document.add_table(rows=2, cols=len(motif_up_list), style='Table Grid')
                        self.table_center(motif_up_table)
                        self.move_table_after(motif_up_table, paragraphs[i - 1])
                        for j in range(len(motif_up_list)):
                            self.paragraph_format(motif_up_table.cell(0, j).paragraphs[0].add_run(
                                f'Motif{str(j + 1)}:{motif_up_list[j]}'), size=10.5, family='Arial', bold=True)
                            run = motif_up_table.cell(1, j).paragraphs[0].add_run()
                            run.add_picture(
                                os.path.join(self.groupvs, 'motif', 'up', f'{motif_up_list[j].replace(".", "x")}.png'),
                                width=Inches(1.5))
                    else:
                        p.clear()
                        if 'p' in self.types:
                            self.paragraph_format(p.add_run('上调磷酸化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'a' in self.types:
                            self.paragraph_format(p.add_run('上调乙酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'g' in self.types:
                            self.paragraph_format(p.add_run('上调泛素化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'n' in self.types:
                            self.paragraph_format(p.add_run('上调糖基化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 's' in self.types:
                            self.paragraph_format(p.add_run('上调琥珀酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'y' in self.types:
                            self.paragraph_format(p.add_run('上调酪氨酸磷酸化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'm' in self.types:
                            self.paragraph_format(p.add_run('上调丙二酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)

                if '[motif_down]' in p.text:
                    if os.path.exists(os.path.join(self.groupvs, 'motif', 'down', 'motif_fold.txt')):
                        self.delete_paragraph(paragraphs, [i])
                        motif_down = pd.read_csv(os.path.join(self.groupvs, 'motif', 'down', 'motif_fold.txt'),
                                                 sep='\t', header=None).head(3)
                        motif_down_list = motif_down.iloc[:, 1].tolist()
                        motif_down_table = document.add_table(rows=2, cols=len(motif_down_list), style='Table Grid')
                        self.table_center(motif_down_table)
                        self.move_table_after(motif_down_table, paragraphs[i - 1])
                        for j in range(len(motif_down_list)):
                            self.paragraph_format(motif_down_table.cell(0, j).paragraphs[0].add_run(
                                f'Motif{str(j + 1)}:{motif_down_list[j]}'), size=10.5, family='Arial', bold=True)
                            run = motif_down_table.cell(1, j).paragraphs[0].add_run()
                            run.add_picture(os.path.join(self.groupvs, 'motif', 'down',
                                                         f'{motif_down_list[j].replace(".", "x")}.png'),
                                            width=Inches(1.5))
                    else:
                        p.clear()
                        if 'p' in self.types:
                            self.paragraph_format(p.add_run('下调磷酸化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'a' in self.types:
                            self.paragraph_format(p.add_run('下调乙酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'g' in self.types:
                            self.paragraph_format(p.add_run('下调泛素化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'n' in self.types:
                            self.paragraph_format(p.add_run('下调糖基化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 's' in self.types:
                            self.paragraph_format(p.add_run('下调琥珀酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'y' in self.types:
                            self.paragraph_format(p.add_run('下调酪氨酸磷酸化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)
                        if 'm' in self.types:
                            self.paragraph_format(p.add_run('下调丙二酰化肽段无motif'), size=10.5, family=u'微软雅黑', bold=True)


########################################  dia 报告相关
            if os.path.exists('WGCNA'):
                if "[PlotModule.png]" in p.text:
                    self.insert_png(p, "[PlotModule.png]", os.path.join('WGCNA', 'Module', 'PlotModule.png'))
                if "[WGCNA_Peptide_ModulePlot]" in p.text:
                    self.insert_png(p, "[WGCNA_Peptide_ModulePlot]", os.path.join('WGCNA', 'Peptide_ModulePlot', f'{color}.module.heatmap_barplot.png'))

                if "[WGCNA_GO_enrichment]" in p.text:
                    self.insert_png(p, "[WGCNA_GO_enrichment]", os.path.join(wgcna_enrich, 'go', 'GO_Enrichment.png'))
                if "[WGCNA_KEGG_enrichment]" in p.text:
                    self.insert_png(p, "[WGCNA_KEGG_enrichment]", os.path.join(wgcna_enrich, 'kegg', 'KEGG_Enrichment.png'))
                if "[WGCNA_ppi.png]" in p.text:
                    self.insert_png(p, "[WGCNA_ppi.png]", os.path.join(wgcna_enrich,'ppi','ppi.png'))
                # if "[GS_vs_MM.png]" in p.text:
                #     protein_corr = [i for i in os.listdir(os.path.join('WGCNA', 'Protein_relationship')) if os.path.isdir(os.path.join('WGCNA', 'Protein_relationship', i))]
                #     self.insert_png(p, "[GS_vs_MM.png]", os.path.join('WGCNA', 'Protein_relationship', protein_corr[0], f'{color}.moduel.GS_vs_MM.png'))
                # if "[Module-trait.relationships.png]" in p.text:
                #     self.insert_png(p, "[Module-trait.relationships.png]", os.path.join('WGCNA', 'Module', 'Module-trait.relationships.png'))
                # if "[Eigengene.dendrogram.heatmap.png]" in p.text:
                #     if os.path.join(os.path.join('WGCNA', 'Eigengene.dendrogram.heatmap.png')):
                #         self.insert_png(p, "[Eigengene.dendrogram.heatmap.png]",
                #                         os.path.join('WGCNA', 'Eigengene.dendrogram.heatmap.png'))
                #     else:
                #         self.text_replace(p, ["[Eigengene.dendrogram.heatmap.png]"], ['模块较少，无法进行关联聚类'],
                #                           family_ch=u'微软雅黑', family_en='微软雅黑')
                # if "[ProteinNetwork_heatmap_plot.png]" in p.text:
                #     self.insert_png(p, "[ProteinNetwork_heatmap_plot.png]", os.path.join('WGCNA', 'Module', 'ProteinNetwork_heatmap_plot.png'))
                # if "[module.heatmap_barplot.png]" in p.text:
                #     png_path = os.path.join('WGCNA', 'Protein_ModulePlot')
                #     png = [i for i in os.listdir(png_path) if re.search(color, i, re.I)]
                #     if png:
                #         self.insert_png(p, "[module.heatmap_barplot.png]", os.path.join(png_path, png[0]))
            if '[PCA.png]' in p.text:
                self.insert_png(p, "[PCA.png]", os.path.join('PCA', 'PCA.png'))
##################### dia 相关
            if '[cv.png]' in p.text:
                try:
                    self.insert_png(p, '[cv.png]', os.path.join('附件3', [i for i in cv_png if "Distribution" in i][0]))
                except:
                    pass
            if '[QC_CV.png]' in p.text:
                try:
                    self.insert_png(p, '[QC_CV.png]', os.path.join('附件3', [i for i in cv_png if not "Distribution"  in i][0]))
                except:
                    pass
            if '[qc_pca.png]' in p.text:
                self.insert_png(p, '[qc_pca.png]', os.path.join('PCA_QC', 'PCA.png'))

            if '[correlation.png]' in p.text:
                self.insert_png(p, '[correlation.png]', os.path.join('附件3', 'Scatterplot QC.png'))
            if '[Abundance_boxplot]' in p.text:
                self.insert_png(p, '[Abundance_boxplot]', os.path.join('附件3', 'Scatterplot QC.png'))


            if "[AVERAGE_DATA_POINT_PER_PEAK.png]" in p.text:
                point = [i for i in os.listdir(os.path.join('附件3')) if re.search('point.*.png', i, re.I)]
                if point:
                    self.insert_png(p, "[AVERAGE_DATA_POINT_PER_PEAK.png]", os.path.join('附件3', point[0]))

            if "[Peak_Capacity.png]" in p.text:
                self.insert_png(p, "[Peak_Capacity.png]", os.path.join('附件3', 'Peak Capacity.png'))
            if "[iRT.png]" in p.text:
                self.insert_png(p, "[iRT.png]", os.path.join('附件3', 'iRT.png'))


            # 激酶相关
            if '[volcano_kinase]' in p.text:
                self.insert_png(p, '[volcano_kinase]', os.path.join(self.groupvs, 'Kinase', 'VolcanoKinase.png'))
            if '[cluster_kinase]' in p.text:
                self.insert_png(p, '[cluster_kinase]', os.path.join(self.groupvs, 'Kinase', 'cluster1.png'))
            if '[chord]' in p.text:
                self.insert_png(p, '[chord]', os.path.join(self.groupvs, 'Kinase', 'Chord.png'))




    def save(self, document):
        document.save(f'{self.project_num}{self.school}DIA报告.docx')
        print('报告生成完成')

