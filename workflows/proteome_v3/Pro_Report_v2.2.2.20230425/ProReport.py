# -*- coding: future_fstrings -*-     # should work even without -*-

import os
import sys
import click
from docx import Document
from templatePy.update import get_version
from templatePy.update import update

version = 1.18
#newversion = get_version()

#if version < newversion:
	#print('服务器上发现最新版本，开始下载更新代码。\n服务器(192.168.130.252)上代码地址：/database/proteome/ProReport')
	#update(os.path.abspath(os.path.dirname(sys.argv[0])))
	#exit()

platform = sys.platform

def labfree(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Labfree
	labfree = Labfree(input_path, types)
	if nobioinfo:
		labfree.nobioinfo(paragraphs)
	labfree.header(paragraphs)
	labfree.table_data(tables)
	labfree.text_png_data(document, paragraphs)
	labfree.save(document)
	if platform == 'win32':
		if nobioinfo:
			labfree.update()

def fourdlabfree(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Labfree
	fourdlabfree = Labfree(input_path, types)
	if nobioinfo:
		fourdlabfree.nobioinfo(paragraphs)
	fourdlabfree.header(paragraphs, start_row=3)
	fourdlabfree.table_data(tables)
	fourdlabfree.text_png_data(document, paragraphs)
	fourdlabfree.save(document)
	if platform == 'win32':
		if nobioinfo:
			fourdlabfree.update()

def goshotgun(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.goshotgun import GOShotgun
	goshotgun = GOShotgun(input_path,types)
	goshotgun.header(paragraphs)
	goshotgun.table_data(tables)
	goshotgun.save(document)
	if platform == 'win32':
		if nobioinfo:
			goshotgun.update()

def shotgun(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Shotgun
	shotgun = Shotgun(input_path, types)
	if nobioinfo:
		shotgun.nobioinfo(paragraphs)
	shotgun.header(paragraphs)
	shotgun.table_data(tables)
	shotgun.text_png_data(document, paragraphs)
	shotgun.save(document)
	if platform == 'win32':
		if nobioinfo:
			shotgun.update()

def modishot(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Modishot
	modishot = Modishot(input_path, types)
	if nobioinfo:
		modishot.nobioinfo(paragraphs)
	modishot.header(paragraphs)
	modishot.table_data(tables)
	modishot.text_png_data(document, paragraphs)
	modishot.save(document)
	if platform == 'win32':
		if nobioinfo:
			modishot.update()

def nodifshotgun(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Nodifshot
	nodifshotgun = Nodifshot(input_path, types)
	if nobioinfo:
		nodifshotgun.nobioinfo(paragraphs)
	nodifshotgun.header(paragraphs)
	nodifshotgun.table_data(tables)
	nodifshotgun.text_png_data(document, paragraphs)
	nodifshotgun.save(document)
	if platform == 'win32':
		if nobioinfo:
			nodifshotgun.update()

def nodifmodis(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Nodifmos
	nodifmodis = Nodifmos(input_path, types)
	if nobioinfo:
		nodifmodis.nobioinfo(paragraphs)
	nodifmodis.header(paragraphs, start_row=5)
	nodifmodis.table_data(tables)
	nodifmodis.text_png_data(document, paragraphs)
	nodifmodis.save(document)
	if platform == 'win32':
		if nobioinfo:
			nodifmodis.update()

def itrq(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import Itraq
	itraq = Itraq(input_path, types)
	if nobioinfo:
		itraq.nobioinfo(paragraphs)
	itraq.header(paragraphs, start_row=13)
	itraq.table_data(tables)
	itraq.text_png_data(document, paragraphs)
	itraq.save(document)
	if platform == 'win32':
		if nobioinfo:
			itraq.update()

def tmt(*args):
	input_path, types, document, paragraphs, tables, nobioinfo = args
	from templatePy.project import TMT
	tmt = TMT(input_path, types)
	if nobioinfo:
		tmt.nobioinfo(paragraphs)
	tmt.header(paragraphs, start_row=13)
	tmt.table_data(tables)
	tmt.text_png_data(document, paragraphs)
	tmt.save(document)
	if platform == 'win32':
		if nobioinfo:
			tmt.update()

def dia(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.dia import DIA
	dia = DIA(input_path)
	dia.header(paragraphs, start_row=4)
	dia.table_data(tables)
	dia.text_png_data(paragraphs)
	dia.save(document)

def diadif(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.diadif import DIADIF
	diadif = DIADIF(input_path)
	diadif.header(paragraphs, start_row=4)
	diadif.table_data(tables)
	diadif.text_png_data(paragraphs)
	diadif.save(document)

def microdia(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.mircodia import MICRODIA
	microdia = MICRODIA(input_path)
	microdia.header(paragraphs, start_row=4)
	microdia.table_data(tables)
	microdia.text_png_data(paragraphs)
	microdia.save(document)

def olink(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.olink import OLINK
	olink = OLINK(input_path)
	olink.header(paragraphs, start_row=0)
	olink.table_data(tables)
	olink.text_png_data(paragraphs)
	olink.save(document)

def smallmole(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.smallmole import SMALLMOLE
	smallmole = SMALLMOLE(input_path)
	smallmole.header(paragraphs, start_row=8)
	smallmole.table_data(tables)
	smallmole.text_png_data(paragraphs)
	smallmole.save(document)

def fourddia(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.dia import DIA
	dia = DIA(input_path)
	dia.header(paragraphs, start_row=4)
	dia.table_data(tables)
	dia.text_png_data(paragraphs)
	dia.save(document)

def phoDia(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.diap import DIAP
	from templatePy.diap import statistic_dda
	diap = DIAP(input_path,types)
	diap.header(paragraphs)
	diap.table_data(tables)
	diap.text_png_data(document,paragraphs)
	diap.save(document)


def pholabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import PhoLabfree
	pholabfree = PhoLabfree(input_path, types)
	pholabfree.header(paragraphs)
	pholabfree.table_data(tables)
	pholabfree.text_png_data(document, paragraphs)
	pholabfree.save(document)

def fdpholabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import PhoLabfree
	pholabfree = PhoLabfree(input_path, types)
	pholabfree.header(paragraphs, start_row=5)
	pholabfree.table_data(tables)
	pholabfree.text_png_data(document, paragraphs)
	pholabfree.save(document)

def glylabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import GlyLabfree
	glylabfree = GlyLabfree(input_path, types)
	glylabfree.header(paragraphs, start_row=5)
	glylabfree.table_data(tables)
	glylabfree.text_png_data(document, paragraphs)
	glylabfree.save(document)

def nlabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import NLabfree
	nlabfree = NLabfree(input_path, types)
	nlabfree.header(paragraphs, start_row=5)
	nlabfree.table_data(tables)
	nlabfree.text_png_data(document, paragraphs)
	nlabfree.save(document)

def suclabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import SucLabfree
	suclabfree = SucLabfree(input_path, types)
	suclabfree.header(paragraphs, start_row=5)
	suclabfree.table_data(tables)
	suclabfree.text_png_data(document, paragraphs)
	suclabfree.save(document)

def oglcnaclabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import OGlcNacLabfree
	oglcnaclabfree = OGlcNacLabfree(input_path, types)
	oglcnaclabfree.header(paragraphs, start_row=5)
	oglcnaclabfree.table_data(tables)
	oglcnaclabfree.text_png_data(document, paragraphs)
	oglcnaclabfree.save(document)

def tyrlabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import TyrLabfree
	tyrlabfree = TyrLabfree(input_path, types)
	tyrlabfree.header(paragraphs, start_row=5)
	tyrlabfree.table_data(tables)
	tyrlabfree.text_png_data(document, paragraphs)
	tyrlabfree.save(document)

def acelabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import AceLabfree
	acelabfree = AceLabfree(input_path, types)
	acelabfree.header(paragraphs, start_row=5)
	acelabfree.table_data(tables)
	acelabfree.text_png_data(document, paragraphs)
	acelabfree.save(document)

def mallabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import MalLabfree
	mallabfree = MalLabfree(input_path, types)
	mallabfree.header(paragraphs, start_row=5)
	mallabfree.table_data(tables)
	mallabfree.text_png_data(document, paragraphs)
	mallabfree.save(document)

def metlabfree(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import MetLabfree
	metlabfree = MetLabfree(input_path, types)
	metlabfree.header(paragraphs, start_row=5)
	metlabfree.table_data(tables)
	metlabfree.text_png_data(document, paragraphs)
	metlabfree.save(document)

def photmt(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import PhoTMT
	photmt = PhoTMT(input_path, types)
	photmt.header(paragraphs, start_row=19)
	photmt.table_data(tables)
	photmt.text_png_data(document, paragraphs)
	photmt.save(document)

def acetmt(*args):
	input_path, types, document, paragraphs, tables, _ = args
	from templatePy.project import AceTMT
	acetmt = AceTMT(input_path, types)
	acetmt.header(paragraphs, start_row=19)
	acetmt.table_data(tables)
	acetmt.text_png_data(document, paragraphs)
	acetmt.save(document)

def ipi(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.conjoint import Conjoint
	ipi = Conjoint(input_path)
	ipi.header(paragraphs)
	ipi.table_data(tables)
	ipi.text_png_data(paragraphs)
	ipi.save(document)

def imi(*args):
	input_path, _, document, paragraphs, tables, _ = args
	from templatePy.conjointm import Conjoint
	ipi = Conjoint(input_path)
	ipi.header(paragraphs)
	ipi.table_data(tables)
	ipi.text_png_data(paragraphs)
	ipi.save(document)

@click.command()
@click.option("--input_path", '-i', required=True, help="项目路径")
@click.option("--types", '-t', required=True, help='''项目类型, l：labfree; i：Itraq; t：TMT; d：DIA; pl：磷酸化Labfree; gl:泛素化labfree;
				nl:糖基化labfree; sl:琥珀酰化labfree; yl:络氨酸磷酸化labfree; al:乙酰化labfree; ml:丙二酰化labfree; pt：磷酸化TMT; 
				at：乙酰化TMT; ipi:蛋白磷酸化联合; pd:磷酸化DIA; s:shotgun; mos:修饰shotgun; fdl:4dlabelfree''')
@click.option('--nobioinfo/--no-nobioinfo', '-y/-n', default=False, help='是否出无生信版报告，默认为否')
def main(input_path, types, nobioinfo):
	if nobioinfo:
		print('无生信版报告')
	types = types.lower()
	types_dict = {'l': 'Labelfree报告模板-20200309.docx',
				                  'lnl': 'Labelfree报告模板-20210706-无LOGO及拓展建议.docx',
				  'i': 'iTRAQ报告模板-20200325-4标8标.docx',
				  't': 'TMT报告模板-2020709-6标10标16标.docx',
				                  'lnt': 'TMT报告模板-20210706-6标10标16标-无LOGO及拓展建议.docx',
				  'd': 'DIA蛋白质研究报告模板-20220705-生信更新.docx',
				                  'lnd': 'DIA蛋白质组研究正式实验报告模板-20210709-无LOGO版.docx',
				  'pl': '磷酸化Labelfree报告模板无激酶分析版.docx',
                                  'pl2': '磷酸化2.0Label free离子淌度报告模板无激酶分析-20201111.docx',
				  'gl': '泛素化label free-报告模板调整-20200517.docx',
                                  'gl2': '泛素化2.0label free-报告模板-20201111.docx',
				  'nl': 'N-糖基化label free-报告模板调整-20200520.docx',
				  'sl': '琥珀酰化label free-报告模板调整-20200517.docx',
				  'al': '乙酰化label free-报告模板调整-20200517.docx',
                                  'al2': '乙酰化2.0label free离子淌度报告模板20201111.docx',
				  'ml': '丙二酰化label free-报告模板调整-20200517.docx',
				  'yl': '酪氨酸磷酸化label free-报告模板调整-20200517.docx',
				  'dl': '精氨酸对称双甲基化label free-报告模板调整-20200517.docx',
				  'pdl': 'peaks-精氨酸对称双甲基化4D label free-报告模板调整-20220224.docx',
				  'pll': 'peaks-赖氨酸甲基化4D label free-报告模板调整-20220523.docx',
				  'pt': '磷酸化TMT6plex 10plex TMT16相对定量蛋白质组学报告模板-自动化用20200519.docx',
				  'at': '乙酰化TMT6plex 10plex TMT16相对定量蛋白质组学报告模板-自动化用20200519.docx',
				  'ipi': '蛋白+磷酸化联合分析项目报告模板-定稿20200513.docx',
				  'imi': '蛋白+其他修饰联合（表达差异一致）分析报告模板-自动化用.docx',
				  's': 'Shotgun蛋白表达谱报告模板-有差异比较-20210108自动化用.docx',
				  'gos': 'Shotgun蛋白表达谱报告模板-简版GO.docx',
				  'nos': 'Shotgun蛋白表达谱报告模板-无差异比较-20210108自动化用.docx',
				  'mos': 'Shotgun修饰表达谱报告模板-有差异比较-20210108自动化用.docx',
				  'noms': 'Shotgun修饰表达谱报告模板-无差异比较-20210108自动化用.docx',
				  'pd': 'DIA磷酸化项目报告模板-20220819.docx',
				  'fdl': '4D-Labelfree项目报告模板-20230328.docx',
				  'fdd': '4D-DIA报告模板-20220705-生信更新.docx',
				                  'lnfd': '4D-DIA报告模板_20210706-无LOGO及拓展建议.docx',
				  'fdb': '深度血液4D-DIA报告模板-20220818.docx',
				  'fds': '单细胞蛋白组组学（生殖细胞类）的蛋白质组项目报告模板.docx',
				  'mid': '极微量蛋白质组项目报告模板-20220704.docx',
				  'fdpl': 'maxquant-磷酸化4D label free-报告模板调整-20220905.docx',
				  'ppl': 'peaks-磷酸化4D label free项目报告模板-20220817.docx',
				  'fdal': 'maxquant-乙酰化4D label free-报告模板调整-20220523.docx',
				  'pal': 'peaks-乙酰化4D label free-报告模板调整-20220303.docx',
				  'pgl': 'peaks-泛素化4D label free-报告模板调整-20220303.docx',
				  'pml': 'peaks-丙二酰化4D-Labelfree生物信息学分析报告-20221122.docx',
				  'fdgl': '泛素化4D-label free(离子淌度)-报告模板-20200924.docx',
				  'psl': 'peaks-琥珀酰化4D label free-报告模板调整-20220126.docx',
				  'fdsl': '琥珀酰化4D label free-报告模板调整-20211229(1).docx',
				  'ol': 'peaks-O-GlcNAc糖基化4D label free-报告模板调整-20220126.docx',
				  'olin': 'olink报告模板.docx',
				  'smol': '小分子靶标报告模板.docx'
				}

	project_dict = {'l': labfree, 'i': itrq, 't': tmt, 'd': dia, 'pl': pholabfree,'pl2': pholabfree, 'gl': glylabfree,'gl2': glylabfree, 'nl': nlabfree, 'sl': suclabfree,
					'yl': tyrlabfree, 'al': acelabfree, 'al2': acelabfree, 'ml': mallabfree, 'dl': metlabfree, 'pt': photmt, 'at': acetmt, 'ipi': ipi, 'imi': imi, 
					'pd': phoDia, 's': shotgun, 'mos': modishot, 'gos': goshotgun,'nos': nodifshotgun, 'noms': nodifmodis, 
					'fdl': fourdlabfree, 'fdd': fourddia, 'fds': diadif, 'fdb': diadif, 'fdpl': fdpholabfree, 'ppl': fdpholabfree, 
					'fdal': acelabfree, 'pal': acelabfree, 'fdgl': glylabfree, 'fdsl': suclabfree,
					'psl': suclabfree,'ol': oglcnaclabfree,'pdl': metlabfree,'pll': metlabfree,'pgl': glylabfree,'pml': mallabfree,
					'lnl': labfree, 'lnt': tmt, 'lnd': dia, 'lnfd': fourddia, 'mid': microdia, 'olin': olink, 'smol': smallmole}

	template_file = os.path.join(os.path.abspath(os.path.dirname(sys.argv[0])), 'template', types_dict.get(types))
	document = Document(template_file)
	paragraphs = document.paragraphs
	tables = document.tables

	project_dict.get(types)(input_path, types, document, paragraphs, tables, nobioinfo)

if __name__ == '__main__':
	main()
	

