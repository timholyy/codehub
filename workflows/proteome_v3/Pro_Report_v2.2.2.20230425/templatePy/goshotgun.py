# -*- coding: future_fstrings -*-     # should work even without -*-

import os
import sys
import re
import datetime
import pandas as pd
pd.options.mode.chained_assignment = None
# import modin.pandas as pd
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
pd.options.mode.chained_assignment = None
from templatePy.template import extract_top
from templatePy.template import Template
# import win32com.client



class GOShotgun(Template):
	def __init__(self, path, types):
		self.types = types
		os.chdir(path)

		information_file = [i for i in os.listdir('.') if re.search('infor?mation', i, re.I)]
		if information_file:
			if 'xls' in information_file[0]:
				self.projectinfo = pd.read_excel(information_file[0], index_col=0, header=None)
			elif information_file[0].endswith('csv'):
				self.projectinfo = pd.read_csv(information_file[0], index_col=0, header=None)
			elif information_file[0].endswith('txt'):
				self.projectinfo = pd.read_csv(information_file[0], index_col=0, sep='\t', header=None)
		else:
			raise Exception('Error:该项目下无project_information表')

		# index_list = ['项目名称', '委托单位', '项目编号', '物种', '比较组', '数据库', '样品组数', '每组生物学重复数', ' 样品总数']
		# self.projectinfo.index = index_list
		index_list = self.projectinfo.index.tolist()
		groupvs = [str(i) for i in index_list if re.search('比较组', str(i))]
		# index_list[index_list.index(groupvs[0])] = '比较组'
		# self.projectinfo.index = index_list

		self.project = self.projectinfo.loc['项目名称'][1]
		self.school = self.projectinfo.loc['委托单位'][1]
		self.projectNum = self.projectinfo.loc['项目编号'][1]
		self.species = self.projectinfo.loc['物种'][1]
		self.groupvs = str(self.projectinfo.loc[groupvs[0]][1])
		self.database = self.projectinfo.loc['数据库'][1]
		
		self.modi = str([i for i in os.listdir(path) if re.search('^(.(?!_))*Sites.*txt$', i, re.I)])
		self.moditype = " ".join(re.findall("^\\[\\'(.+?)Sites.txt",self.modi))
		
		self.sampleInfo = pd.read_csv('samples.txt', sep='\t', header=None)
		self.statistic = pd.read_csv('原始记录.xls', sep='\t', header=None)

		peptideScore_file = [i for i in os.listdir('Evaluation') if re.search('PeptideScore', i, re.I)]
		if peptideScore_file:
			peptideScore = os.path.join('Evaluation', peptideScore_file[0])
			with open(peptideScore) as f:
				self.medianScore = f.readline().split('=')[-1].strip()
				self.percentage = re.split('[=(]', f.readline())[1].strip()

	
	def paragraph_format(self, pa, size, family, r = 0x00, g = 0x00, b = 0x00, bold = None):
		pa.font.size = Pt(size)
		pa.font.name = family
		if bold == True:
			pa.font.bold = True
		pa.font.color.rgb = RGBColor(r, g, b)
		pa._element.rPr.rFonts.set(qn('w:eastAsia'), family)

	def delete_paragraph(self, paragraphs, p_index_list):
		'''
		p_index_list:需要删除段落索引的列表
		'''
		for i in p_index_list:
			p = paragraphs[i]
			p = p._element
			if p.getparent() is not None:
				p.getparent().remove(p)
				p._p = p._element = None

	def text_replace(self, p, text1_list, text2_list, size=10.5, family_ch=u'微软雅黑', family_en='Arial', bold=None):
		'''
		p:段落
		text1_list: 需要替换的文本列表
		text2_list: 替换的文本列表,与上面列表长度相等
		'''
		text1_list = [i.strip('[]') for i in text1_list]
		text1_list = text1_list[0] if len(text1_list) == 1 else '|'.join(text1_list)
		text = p.text.strip()
		text_list = re.split(text1_list, text)
		p.clear()
		for i in range(len(text_list) - 1):
			self.paragraph_format(p.add_run(text_list[i]), size = size, family = family_ch, bold=bold)
			if '无P值小于0.05' in text2_list[i]:
				self.paragraph_format(p.add_run(text2_list[i]), size = size, family = family_ch, bold=bold)
			else:
				self.paragraph_format(p.add_run(text2_list[i]), size = size, family = family_en, bold=bold)
		self.paragraph_format(p.add_run(text_list[-1]), size = size, family = family_ch, bold=bold)

	def insert_table(self, data, table, axis=0, size=9, family_ch=u'微软雅黑', family_en='Arial', bold=None):
		'''
		data:插入的数据，格式为dataframe
		table:待插入数据的表格
		axis : 0为行添加，1为列添加
		'''
		total_row = len(table.rows)
		total_columns = len(table.columns)
		if axis == 0:
			row_cells = table.rows[total_row - 1].cells
			for row_num in range(data.shape[0]):
				if row_num > 0:
					row_line = table.add_row()
					row_line.height = Cm(0.7)
					row_cells = row_line.cells
					# row_cells = table.rows[total_row + row_num -1].cells			
				for col_num in range(data.shape[1]):
					tmp = data.iloc[row_num, col_num]
					if type(tmp) == 'float':
						tmp = int(tmp)
					pa = row_cells[col_num].paragraphs[0].add_run(str(tmp))
					row_cells[col_num].paragraphs[0].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
					row_cells[col_num].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
					self.paragraph_format(pa, size=size, family=family_en, bold=bold)
		else:
			if data.shape[0] > 2:
				for i in range(data.shape[0] - 2):
					row_line = table.add_row()
					row_line.height = Cm(1)
					row_cells = row_line.cells
					pa = row_cells[0].paragraphs[0].add_run('样本名称')
					row_cells[0].paragraphs[0].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
					row_cells[0].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
					self.paragraph_format(pa, size=size, family=family_ch, bold=bold)

			col_cells = table.columns[total_columns - 1].cells
			for col_num in range(data.shape[1]):
				if col_num > 0:
					col_line = table.add_column(Inches(0.7))
					col_cells = col_line.cells
					col_cells = table.columns[total_columns + col_num -1].cells
				for row_num in range(data.shape[0]):
					tmp = data.iloc[row_num, col_num]
					pa = col_cells[row_num].paragraphs[0].add_run(str(tmp))
					col_cells[row_num].paragraphs[0].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
					col_cells[row_num].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
					self.paragraph_format(pa, size=size, family=family_en, bold=bold)

	def table_center(self, table):
		'''
		table 表格数据居中
		'''
		for i in range(len(table.rows)):
			for j in range(len(table.columns)):
				table.cell(i, j).paragraphs[0].paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
				table.cell(i, j).vertical_alignment = WD_ALIGN_VERTICAL.CENTER
		# return table

	def move_table_after(self, table, paragraph):
		'''
		移动表格到指定位置
		'''
		tbl, p = table._tbl, paragraph._p
		p.addnext(tbl)

	def insert_png(self, p, png1, png2, png3=None):
		if os.path.exists(png2):
			p.text = p.text.strip().replace(png1, '')
			run = p.add_run()
			if png3:
				run.add_picture(png2, width=Inches(2.5))
				run.add_picture(png3, width=Inches(2.5))
			else:
				run.add_picture(png2, width=Inches(4.5))
			return True
		else:
			return False

	def record(self, record):		
		record_diff = record[record.loc[:, 'group'].str.contains('vs|oneway|twoway')]
		# f1 = lambda x: re.sub(r'\(.*\)', '', str(x))
		# f2 = lambda x: int(float(x))
		tmp = record_diff.iloc[:, 1:].applymap(lambda x: re.sub(r'\(.*\)', '', str(x)))  # applymap对每个元素进行处理
		tmp = tmp.applymap(lambda x: x if '-' in str(x) else int(float(x)))
		record_diff = pd.concat([record_diff.iloc[:, 0], tmp], axis=1)
		return record_diff

	def header(self, paragraphs, start_row=10):
		today = str(datetime.date.today())
		pa = paragraphs[start_row].add_run(self.project)
		self.paragraph_format(pa, size=14, family=u'微软雅黑', bold=True)
		pa = paragraphs[start_row + 1].add_run(self.school)
		self.paragraph_format(pa, size=14, family=u'微软雅黑', bold=True)
		pa = paragraphs[start_row + 2].add_run(self.projectNum)
		self.paragraph_format(pa, size=14, family="Arial", bold=True) #### family = 'Calibri'
		pa = paragraphs[start_row + 3].add_run(today)
		self.paragraph_format(pa, size=14, family="Arial", bold=True)

	# =============================================================================
	# 插入表格数据
	# =============================================================================

	def table_data(self, tables):
		protein = pd.read_excel(os.path.join('质谱鉴定和定量结果', '附件1_蛋白质鉴定列表.xlsx'), sheet_name=0)
		LFQ_list = [i for i in protein.columns if re.search('Intensity', i)]
		sample = [i.split(' ')[-1] for i in LFQ_list]
		database_list = [self.database] * len(sample)
		species_list = [self.species] * len(sample)
		data_frame = pd.DataFrame(columns=['sample', 'species', 'database'])
		data_frame['sample'] = sample
		data_frame['species'] = species_list
		data_frame['database'] = database_list
		self.insert_table(data_frame, tables[0])
		
		statistic_df = pd.DataFrame(self.statistic)
		self.insert_table(statistic_df, tables[1])


	def save(self, document):
		document.save('Shotgun简版GO无生信分析报告.docx')
		print(f'报告生成完成，报告路径为：{os.path.join(os.getcwd(), "Shotgun简版GO无生信分析报告.docx")}')

