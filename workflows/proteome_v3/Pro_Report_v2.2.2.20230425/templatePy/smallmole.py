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

class SMALLMOLE(Template):
    def __init__(self, path):
        os.chdir(path)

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
            sys.exit()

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
        self.groupvs = projectinfo.loc[groupvs[0]][1]
        self.specie = projectinfo.loc['物种'][1]

        origi_record = pd.read_excel('原始记录.xls', sheet_name=0).fillna('')
        self.diff_groupvs = origi_record[origi_record.loc[:, 'group'].str.contains('vs|oneway|twoway')]
        tmp = self.diff_groupvs.iloc[:, 1:].applymap(lambda x: x if '-' in str(x) else int(float(x)))  # applymap对每个元素进行处理
        self.diff_groupvs = pd.concat([self.diff_groupvs.iloc[:, 0], tmp], axis=1)

        sample_pro_file = os.path.join('报告及附件',  '3生物信息学分析',  '3-1鉴定数量分析', '蛋白和肽段鉴定与定量结果统计表.xlsx')
        sample_pro_group = pd.read_excel(sample_pro_file, header=None)
        self.total_pro_num = sample_pro_group[sample_pro_group.iloc[:, 0] == '总鉴定量'].iloc[0, 1]
        self.total_pep_num = sample_pro_group[sample_pro_group.iloc[:, 0] == '总鉴定量'].iloc[0, 2]
        self.sample_pro_group = sample_pro_group.iloc[1:, [0, 2, 1]]
        rowNum = math.ceil(sample_pro_group.shape[0] / 2)
        self.pro_data = sample_pro_group.iloc[:rowNum,]
        data = sample_pro_group.iloc[rowNum:,]
        list1 = data.iloc[:,0].tolist()
        list1.extend((rowNum - len(list1)) * [''])
        list2 = data.iloc[:,1].tolist()
        list2.extend((rowNum - len(list2)) * [''])
        list3 = data.iloc[:, 2].tolist()
        list3.extend((rowNum - len(list3)) * [''])
        self.pro_data['sample'] = list1
        self.pro_data['pep'] = list3
        self.pro_data['pro'] = list2

        go_file = os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析',  'GO.xlsx')
        go = pd.read_excel(go_file, sheet_name=None)
        self.bp_top = extract_top(go, 'BP')[0]
        self.mf_top = extract_top(go, 'MF')[0]
        self.cc_top = extract_top(go, 'CC')[0]

        kegg_file = os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析',  'kegg.xlsx')
        kegg = pd.read_excel(kegg_file, sheet_name=None)
        self.keggEnrich_top5, self.pathway = extract_top(kegg, 'keggEnrich')
        self.keggID = extract_top(kegg, 'keggID')[0][0]


    def header(self, paragraphs, start_row=8):
        today = str(datetime.date.today())
        pa = paragraphs[start_row].add_run(self.project_name)
        self.paragraph_format(pa, size=12, family=u'微软雅黑', bold=True)
        pa = paragraphs[start_row + 1].add_run(self.school)
        self.paragraph_format(pa, size=12, family=u'微软雅黑', bold=True)
        pa = paragraphs[start_row + 2].add_run(self.project_num)
        self.paragraph_format(pa, size=12, family=u'微软雅黑', bold=True)
        pa = paragraphs[start_row + 3].add_run(today)
        self.paragraph_format(pa, size=12, family="微软雅黑", bold=True)

    def table_data(self, tables):
        self.paragraph_format(tables[1].cell(1, 0).paragraphs[0].add_run(str(self.specie)), size=10, family='Arial')
        self.paragraph_format(tables[1].cell(1, 1).paragraphs[0].add_run(str(int(self.total_pro_num))), size=10, family='Arial')
        self.paragraph_format(tables[1].cell(1, 2).paragraphs[0].add_run(str(int(self.total_pep_num))), size=10, family='Arial')
        self.insert_table(self.samples_data, tables[0], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')
        self.insert_table(self.sample_pro_group, tables[2], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')
        self.insert_table(self.diff_groupvs, tables[3], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')

    def text_png_data(self, paragraphs):
        if os.path.exists('WGCNA'):
            color = 'yellow'
            if os.path.exists(os.path.join('WGCNA', 'Module_Enrichment', color)):
                wgcna_enrich = os.path.join('WGCNA', 'Module_Enrichment', color)
            else:
                wgcna_enrich = os.listdir(os.path.join('WGCNA', 'Module_Enrichment'))[0]
                color = os.path.basename(wgcna_enrich)
                wgcna_enrich = os.path.join('WGCNA', 'Module_Enrichment', color)

        for i, p in enumerate(paragraphs):
            if 'groupvs' in p.text:
                self.text_replace(p, ['groupvs'], [self.groupvs])
            if 'sample_num' in p.text:
                self.text_replace(p, ['sample_num'], [str(self.sample_num)], family_ch=u'微软雅黑', family_en='微软雅黑')
            if 'CV_median' in p.text:
                self.text_replace(p, ['CV_median'], [CV_median], family_ch=u'微软雅黑', family_en='微软雅黑')
            if '[statistics.png]' in p.text:
                self.insert_png(p, "[statistics.png]", os.path.join('报告及附件','3生物信息学分析','3-1鉴定数量分析','蛋白和肽段鉴定与定量结果统计柱状图.png'))
            if '[venn.png]' in p.text:
                self.insert_png(p, "[venn.png]", os.path.join('Venn', 'venn.png'))
            if '[PCA.png]' in p.text:
                self.insert_png(p, "[PCA.png]", os.path.join('PCA', 'PCA.png'))
            if '[dif_display.png]' in p.text:
                self.insert_png(p, "[dif_display.png]", os.path.join('Evaluation', 'dif_display.png'))
            if '[dif_display.png]' in p.text:
                self.insert_png(p, "[dif_display.png]", os.path.join('Evaluation', 'dif_display.png'))
            if '[Volcano_Plot.png]' in p.text:
                self.insert_png(p, "[Volcano_Plot.png]", os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs, '3-2表达差异分析',  '3-2-2火山图',  f'Volcano_Plot_{self.groupvs}.png'))
            if "[cluster.png]" in p.text:
                self.insert_png(p, "[cluster.png]", os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs, '3-2表达差异分析',  '3-2-3聚类分析', 'cluster1.png'))
            if '[mfuzz.png]' in p.text:
                self.mfuzz = [i for i in os.listdir(os.path.join("报告及附件","3生物信息学分析","3-5模糊C均值聚类分析")) if re.search(".*oneway", i, re.I)]
                self.insert_png(p, "[mfuzz.png]", os.path.join('报告及附件','3生物信息学分析','3-5模糊C均值聚类分析',self.mfuzz[0], 'mfuzz.png'))
            if '[Subcellular_Localization]' in p.text:
                self.insert_png(p, '[Subcellular_Localization]', os.path.join(self.groupvs, 'cello', 'Subcellular_Localization.png'))
            if '[TopDomainStat]' in p.text:
                self.insert_png(p, '[TopDomainStat]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-2结构域分析',  'TopDomainStat.png'))
            if '[Domain_Enrichment]' in p.text:
                self.insert_png(p, '[Domain_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-2结构域分析',  'Domain_Enrichment.png'))
            if '[特征Domain_Enrichment]' in p.text:
                self.insert_png(p, '[特征Domain_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-4特征序列分析' ,  '3-4-3特征序列功能分析',  '3-4-3-2结构域分析',  'Domain_Enrichment.png'))
            if '[GOLevel2]' in p.text:
                self.insert_png(p, '[GOLevel2]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析', 'GOLevel2.png'))
            if '[BP_Enrichment]' in p.text:
                self.insert_png(p, '[BP_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析','BP_Enrichment.png'))
            if '[CC_Enrichment]' in p.text:
                self.insert_png(p, '[CC_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析', 'CC_Enrichment.png'))
            if '[MF_Enrichment]' in p.text:
                self.insert_png(p, '[MF_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析', 'MF_Enrichment.png'))
            if '[特征BP_Enrichment]' in p.text:
                self.insert_png(p, '[特征BP_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-4特征序列分析' ,  '3-4-3特征序列功能分析',  '3-4-3-3GO功能分析','BP_Enrichment.png'))
            if '[特征CC_Enrichment]' in p.text:
                self.insert_png(p, '[特征CC_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-4特征序列分析' ,  '3-4-3特征序列功能分析',  '3-4-3-3GO功能分析', 'CC_Enrichment.png'))
            if '[特征MF_Enrichment]' in p.text:
                self.insert_png(p, '[特征MF_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs, '3-4特征序列分析' ,  '3-4-3特征序列功能分析',  '3-4-3-3GO功能分析', 'MF_Enrichment.png'))
            if '[BP_DAG]' in p.text:
                self.insert_png(p, '[BP_DAG]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析', 'BP_DAG.png'))
            if '[CC_DAG]' in p.text:
                self.insert_png(p, '[CC_DAG]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析','CC_DAG.png'))
            if '[MF_DAG]' in p.text:
                self.insert_png(p, '[MF_DAG]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-3GO功能分析', 'MF_DAG.png'))
            if '[TopMapStat]' in p.text:
                self.insert_png(p, '[TopMapStat]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析',  'TopMapStat.png'))
            if '[TopMapStat_level2]' in p.text:
                self.insert_png(p, '[TopMapStat_level2]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析',  'TopMapStat_level2.png'))
            if '[KEGG_Enrichment]' in p.text:
                self.insert_png(p, '[KEGG_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析',  'KEGG_Enrichment.png'))
            if '[特征KEGG_Enrichment]' in p.text:
                self.insert_png(p, '[特征KEGG_Enrichment]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-4特征序列分析' ,  '3-4-3特征序列功能分析',  '3-4-3-4KEGG通路分析',  'KEGG_Enrichment.png'))
            if '[Enrich_Up_Down]' in p.text:
                self.insert_png(p, '[Enrich_Up_Down]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析',  'Enrich_Up_Down.png'))
            if '[kegg_pathway]' in p.text:
                self.insert_png(p, '[kegg_pathway]', os.path.join('报告及附件',  '3生物信息学分析',  self.groupvs,  '3-3功能分析',  '3-3-4KEGG通路分析', 'map', f'{self.keggID}.png'))

            if '[cv.png]' in p.text:
                self.insert_png(p, '[cv.png]', os.path.join('Evaluation', cv_png[0]))
            if '[QC_CV.png]' in p.text:
                self.insert_png(p, '[QC_CV.png]', os.path.join('Evaluation', 'QC_CV.png'))
            if '[Identifications_boxplot]' in p.text:
                self.insert_png(p, '[Identifications_boxplot]', os.path.join(self.groupvs, 'Identifications_boxplot.png'))
            if '[qc_pca.png]' in p.text:
                self.insert_png(p, '[qc_pca.png]', os.path.join('PCA_QC', 'PCA.png'))
            if '[correlation.png]' in p.text:
                self.insert_png(p, '[correlation.png]', os.path.join('Evaluation', 'correlation.png'))
            if '[Abundance_boxplot]' in p.text:
                self.insert_png(p, '[Abundance_boxplot]', os.path.join('Evaluation', 'Abundance_boxplot.png'))
            if "[AVERAGE_DATA_POINT_PER_PEAK.png]" in p.text:
                point = [i for i in os.listdir(os.path.join('报告及附件', '附件3')) if re.search('point.*.png', i, re.I)]
                if point:
                    self.insert_png(p, "[AVERAGE_DATA_POINT_PER_PEAK.png]", os.path.join('报告及附件','附件3', point[0]))
            if "[Peak_Capacity.png]" in p.text:
                self.insert_png(p, "[Peak_Capacity.png]", os.path.join('报告及附件','附件3', 'Peak Capacity.png'))
            if "[iRT.png]" in p.text:
                self.insert_png(p, "[iRT.png]", os.path.join('报告及附件','附件3', 'iRT.png'))
            if "[Protein_FDR.png]" in p.text:
                self.insert_png(p, "[Protein_FDR.png]", os.path.join('报告及附件','附件3', 'Protein FDR.png'))

    def save(self, document):
        document.save(f'{self.project_num}{self.school}药物靶点蛋白质组学DIA报告.docx')
        print('报告生成完成')

