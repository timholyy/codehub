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

class DIADIF(Template):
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

        
        dda_count = pd.read_csv("DDA.xls",header=0,sep="\t")
        dda_count['CountPeptide'] =  dda_count['StrippedPeptide'] +  dda_count['PrecursorCharge'].map(str) +  dda_count['ProteinGroups']
        a = dda_count['CountPeptide'].dropna().tolist()
        b = list(set(a))
        self.dda_pep = len(b)
        a = dda_count['ProteinGroups'].dropna().tolist()
        b = list(set(a))
        self.dda_pro = len(b)

        origi_record = pd.read_excel('原始记录.xls', sheet_name=0).fillna('')
        self.diff_groupvs = origi_record[origi_record.loc[:, 'group'].str.contains('vs|oneway|twoway')]
        tmp = self.diff_groupvs.iloc[:, 1:].applymap(lambda x: x if '-' in str(x) else int(float(x)))  # applymap对每个元素进行处理
        self.diff_groupvs = pd.concat([self.diff_groupvs.iloc[:, 0], tmp], axis=1)
        self.fc = float(origi_record[origi_record.iloc[:, 0] == '差异倍数'].iloc[0, 1])
        self.total_pro_num = origi_record[origi_record.iloc[:, 0] == '附件1'].iloc[0, 1]
        self.total_pep_num = origi_record[origi_record.iloc[:, 0] == '附件2'].iloc[0, 1]
        #self.half_pro_num = origi_record[origi_record.iloc[:, 0] == '一半以上存在定量值'].iloc[0, 1]

        sample_pro_group = pd.read_excel('sample_protein_group.xls', header=None)
        self.sample_pro_group = sample_pro_group.iloc[:, [0, 2, 1]]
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

        go_file = os.path.join(self.groupvs, 'go', 'GO.xlsx')
        go = pd.read_excel(go_file, sheet_name=None)
        self.bp_top = extract_top(go, 'BP')[0]
        self.mf_top = extract_top(go, 'MF')[0]
        self.cc_top = extract_top(go, 'CC')[0]

        kegg_file = os.path.join(self.groupvs, 'kegg', 'kegg.xlsx')
        kegg = pd.read_excel(kegg_file, sheet_name=None)
        self.keggEnrich_top5, self.pathway = extract_top(kegg, 'keggEnrich')
        self.keggID = extract_top(kegg, 'keggID')[0][0]


    def header(self, paragraphs, start_row=3):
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
        # self.paragraph_format(tables[2].cell(1,1).paragraphs[0].add_run(str(self.DDA_protein)), size=10, family=u'微软雅黑')
        # self.paragraph_format(tables[2].cell(1,2).paragraphs[0].add_run(str(self.DDA_peptide)), size=10, family=u'微软雅黑')
        self.paragraph_format(tables[1].cell(1, 1).paragraphs[0].add_run(str(int(self.dda_pro))), size=10, family='Arial')
        self.paragraph_format(tables[1].cell(1, 2).paragraphs[0].add_run(str(int(self.dda_pep))), size=10, family='Arial')
        self.paragraph_format(tables[2].cell(1, 0).paragraphs[0].add_run(str(self.specie)), size=10, family='Arial')
        self.paragraph_format(tables[2].cell(1, 1).paragraphs[0].add_run(str(int(self.total_pro_num))), size=10, family='Arial')
        self.paragraph_format(tables[2].cell(1, 2).paragraphs[0].add_run(str(int(self.total_pep_num))), size=10, family='Arial')
        self.insert_table(self.samples_data, tables[0], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')
        self.insert_table(self.sample_pro_group, tables[3], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')
        self.insert_table(self.diff_groupvs, tables[4], size=10, family_ch=u'微软雅黑', family_en='微软雅黑')

    def text_png_data(self, paragraphs):
        if os.path.exists('WGCNA'):
            color = 'yellow'
            if os.path.exists(os.path.join('WGCNA', 'Module_Enrichment', color)):
                wgcna_enrich = os.path.join('WGCNA', 'Module_Enrichment', color)
            else:
                wgcna_enrich = os.listdir(os.path.join('WGCNA', 'Module_Enrichment'))[0]
                color = os.path.basename(wgcna_enrich)
                wgcna_enrich = os.path.join('WGCNA', 'Module_Enrichment', color)

        cv_png = [i for i in os.listdir(os.path.join('Evaluation')) if re.search('CV.+\.png', i, re.I)]
        if cv_png:
            CV_median = cv_png[0].split(' ')[1].replace('%.png','')

        for i, p in enumerate(paragraphs):
            if 'groupvs' in p.text:
                self.text_replace(p, ['groupvs'], [self.groupvs])
            if 'sample_num' in p.text:
                self.text_replace(p, ['sample_num'], [str(self.sample_num)], family_ch=u'微软雅黑', family_en='微软雅黑')
            if 'CV_median' in p.text:
                self.text_replace(p, ['CV_median'], [CV_median], family_ch=u'微软雅黑', family_en='微软雅黑')
            if '[statistics.png]' in p.text:
                self.insert_png(p, "[statistics.png]", os.path.join('Evaluation', 'statistics.png'))
            if '[venn.png]' in p.text:
                self.insert_png(p, "[venn.png]", os.path.join('Venn', 'venn.png'))
            if '[PCA.png]' in p.text:
                self.insert_png(p, "[PCA.png]", os.path.join('PCA', 'PCA.png'))
            if '[Heatmap.png]' in p.text:
                self.insert_png(p, "[Heatmap.png]", os.path.join('附件3', 'Heatmap.png'))
            if '[dif_display.png]' in p.text:
                self.insert_png(p, "[dif_display.png]", os.path.join('Evaluation', 'dif_display.png'))
            if '[dif_display.png]' in p.text:
                self.insert_png(p, "[dif_display.png]", os.path.join('Evaluation', 'dif_display.png'))
            if '[Volcano_Plot.png]' in p.text:
                volcano_path = os.path.join('Volcano', f'Volcano_Plot_{self.groupvs}.png')
                if os.path.exists(volcano_path):
                    self.insert_png(p, "[Volcano_Plot.png]", os.path.join('Volcano', f'Volcano_Plot_{self.groupvs}.png'))
                else:
                    self.text_replace(p, ["[Volcano_Plot.png]"], ['无火山图'], family_ch=u'微软雅黑', family_en='微软雅黑')
            if '[differential_expression.png]' in p.text:
                self.insert_png(p, "[differential_expression.png]", os.path.join(self.groupvs, 'differential_expression.png'))
            if "[cluster.png]" in p.text:
                if os.path.exists(os.path.join(self.groupvs, 'cluster')):
                    self.insert_png(p, "[cluster.png]", os.path.join(self.groupvs, 'cluster', 'cluster1.png'))
                elif os.path.exists(os.path.join(self.groupvs, 'CLUSTER')):
                    self.insert_png(p, "[cluster.png]", os.path.join(self.groupvs, 'CLUSTER', 'cluster1.png'))
            if '[mfuzz.png]' in p.text:
                if os.path.exists(os.path.join("Evaluation", "mfuzz.png")):
                    self.insert_png(p, "[mfuzz.png]", os.path.join("Evaluation", 'mfuzz.png'))
                else:
                    self.text_replace(p, ['mfuzz.png'], ['无法进行聚类分析'], family_ch=u'微软雅黑', family_en='微软雅黑')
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
            if '[Enrich_Up_Down]' in p.text:
                self.insert_png(p, '[Enrich_Up_Down]', os.path.join(self.groupvs, 'kegg', 'Enrich_Up_Down.png'))
            if '[kegg_pathway]' in p.text:
                self.insert_png(p, '[kegg_pathway]', os.path.join(self.groupvs, 'kegg', 'map', f'{self.keggID}.png'))
            if '[ppi]' in p.text:
                self.insert_png(p, '[ppi]', os.path.join(self.groupvs, 'ppi', 'ppi.png'))
            if '[Module_ppi]' in p.text:
                is_replace = self.insert_png(p, '[Module_ppi]', os.path.join(self.groupvs, 'ppi', 'Module_ppi.png'))
                if is_replace == False:
                    paragraphs[i - 1].clear()
                    self.paragraph_format(paragraphs[i - 1].add_run('该比较组PPI结果无法进行蛋白网络模块分析。'), size=10.5,
                                          family=u'微软雅黑')
                    self.delete_paragraph(paragraphs, [i, i + 1])
            if os.path.exists('WGCNA'):
                if "[PlotModule.png]" in p.text:
                    self.insert_png(p, "[PlotModule.png]", os.path.join('WGCNA', 'Module', 'PlotModule.png'))
                if "[Module-trait.relationships.png]" in p.text:
                    self.insert_png(p, "[Module-trait.relationships.png]", os.path.join('WGCNA', 'Module', 'Module-trait.relationships.png'))
                if "[Eigengene.dendrogram.heatmap.png]" in p.text:
                    if os.path.join(os.path.join('WGCNA', 'Eigengene.dendrogram.heatmap.png')):
                        self.insert_png(p, "[Eigengene.dendrogram.heatmap.png]",
                                        os.path.join('WGCNA', 'Eigengene.dendrogram.heatmap.png'))
                    else:
                        self.text_replace(p, ["[Eigengene.dendrogram.heatmap.png]"], ['模块较少，无法进行关联聚类'],
                                          family_ch=u'微软雅黑', family_en='微软雅黑')
                if "[ProteinNetwork_heatmap_plot.png]" in p.text:
                    self.insert_png(p, "[ProteinNetwork_heatmap_plot.png]", os.path.join('WGCNA', 'Module', 'ProteinNetwork_heatmap_plot.png'))
                if "[module.heatmap_barplot.png]" in p.text:
                    png_path = os.path.join('WGCNA', 'Protein_ModulePlot')
                    png = [i for i in os.listdir(png_path) if re.search(color, i, re.I)]
                    if png:
                        self.insert_png(p, "[module.heatmap_barplot.png]", os.path.join(png_path, png[0]))
                if "[WGCNA_GO_enrichment]" in p.text:
                    self.insert_png(p, "[WGCNA_GO_enrichment]", os.path.join(wgcna_enrich, 'go', 'GO_Enrichment.png'))
                if "[WGCNA_KEGG_enrichment]" in p.text:
                    self.insert_png(p, "[WGCNA_KEGG_enrichment]", os.path.join(wgcna_enrich, 'kegg', 'KEGG_Enrichment.png'))
                if "[WGCNA_ppi.png]" in p.text:
                    self.insert_png(p, "[WGCNA_ppi.png]", os.path.join('WGCNA', 'Module_visualization', f'{color}_ppi.png'))
                if "[GS_vs_MM.png]" in p.text:
                    protein_corr = [i for i in os.listdir(os.path.join('WGCNA', 'Protein_relationship')) if os.path.isdir(os.path.join('WGCNA', 'Protein_relationship', i))]
                    self.insert_png(p, "[GS_vs_MM.png]", os.path.join('WGCNA', 'Protein_relationship', protein_corr[0], f'{color}.moduel.GS_vs_MM.png'))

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
                point = [i for i in os.listdir(os.path.join('附件3')) if re.search('point.*.png', i, re.I)]
                if point:
                    self.insert_png(p, "[AVERAGE_DATA_POINT_PER_PEAK.png]", os.path.join('附件3', point[0]))
            if "[Peak_Capacity.png]" in p.text:
                self.insert_png(p, "[Peak_Capacity.png]", os.path.join('附件3', 'Peak Capacity.png'))
            if "[iRT.png]" in p.text:
                self.insert_png(p, "[iRT.png]", os.path.join('附件3', 'iRT.png'))
            if "[Protein_FDR.png]" in p.text:
                self.insert_png(p, "[Protein_FDR.png]", os.path.join('附件3', 'Protein FDR.png'))

    def save(self, document):
        document.save(f'{self.project_num}{self.school}DIA报告.docx')
        print('报告生成完成')

