# -*- coding: utf-8 -*-
"""
Created on Tue Sep 18 15:33:59 2018

@author: cqin
"""
import getopt,sys,os
import pandas as pd
from bs4 import BeautifulSoup
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm,Pt
from docx.oxml.ns import qn
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT,WD_CELL_VERTICAL_ALIGNMENT

#==========================================
def usagehelp():
    """
    Parameters: [-m] <modifyType> [-o] <occurrences> [-s] <significance> [-b] <background> [-d] <dir> \n
    Eg. python3 this.py -m phos -o 50 -s 0.00018 -b ensembl_human -d ./ \n
    modifyType list: 磷酸化---pho
                     乙酰化---ace
                     泛素化---ubi
                     糖基化---gly
    """
try:
    opt,arg=getopt.getopt(sys.argv[1:],"m:o:s:b:d",
                          ["modifyType=","occurrences=","significance=","background=","dir="])
except getopt.GetoptError:
    print(usagehelp.__doc__)
    sys.exit()
for name,value in opt:
    if name in ('-m','--modifyType'):
        modifyType=str(value)
    elif name in ('-o','--occurrences'):
        occurrences=int(value)
    elif name in ('-s','--significance'):
        significance=float(value)
    elif name in ('-b','--background'):
        background=str(value)
    elif name in ('-d','--dir'):
        path=os.path.abspath(value)
    elif name in ('-h','--help'):
        print(usagehelp.__doc__)
        sys.exit()

print('dir:'+path)

#print('m:'+modifyType+'\no:'+str(occurrences)+'\ns:'+str(significance)+'\nb:'+background)
#==========================================
#data clean up
#motif_fold===============================
#path='D:/Users/cqin/Desktop/temporary/motif/'
#path='D:/My/py/'
#momo1=pd.read_table(path+'/momo.tsv',sep='\t',header=0,skiprows=0)
momo1=pd.read_table(path+'/momo.tsv',sep='\t',header=None)
try:
    if type(momo1.iat[0, 1]) == str:
        momo1.drop(0, inplace=True)

    momo1 = momo1.iloc[0:momo1.shape[0] - 3, [0, 1, 6]]
    print(momo1)
    momo1.columns = ['Motif', 'Motif Score',
                     'Fold Increase']
    momo1['Motif'] = momo1['Motif'].str.replace('x', '.')
    momo1.to_csv(path + '/motif_fold.txt', sep='\t', header=False, index=True)

    # motif_detail=============================
    html_doc = open(path + '/momo.html', 'r').read()
    momo2 = BeautifulSoup(html_doc, features="lxml")

    motifNum = len(momo2.select('.console'))

    motif_detail = open(path + '/motif_detail.txt', 'w')
    motif_picture = []
    for i in range(motifNum):
        name = momo2.select("li img")[i].attrs['src']
        motif_picture.append(name)
        name = name[0:name.find('.')]
        name = name.replace('x', '.')
        print(name)
        seq = momo2.select('.console')[i].string
        # print(seq)
        motif_detail.write(name)
        motif_detail.write(seq + '\n')

    motif_detail.close()

    # output png
    command = "perl /database/proteome/code_Version2/Motif/motif_count.pl motif_detail.txt motif_fold.txt " + path
    os.system(command)
    command1 = "bash /database/proteome/code_Version2/MoMo/LogoChange.sh"
    os.system(command1)


    # ==========================================
    ##############################################
    ##############################################

    # 选择修饰类型
    def ModifyType(var):
        return {
            'pho': '磷酸化',
            'ace': '乙酰化',
            'ubi': '泛素化',
            'gly': '糖基化',
            'suc': '琥珀酰化',
            'phoy': '酪氨酸磷酸化',
            'mal': '丙二酰化',
            'met': '甲基化'
        }.get(var, 'xxxxx')


    # ==========================================
    # motif-x input parameters for test
    # modifyType=ModifyType('pho') #修饰类型
    '''
    occurrences='50' #occurrences
    significance='0.00018' #significance
    background='ensembl_Mus_musculus' #数据库/background
    '''
    modifyType = ModifyType(modifyType)
    # ==========================================
    document = Document()
    globalstyle = document.styles['Normal']
    globalstyle.font.name = '微软雅黑'  # 字体
    # globalstyle.font.size=Pt(12)
    globalstyle.font._element.rPr.rFonts.set(qn('w:eastAsia'), '微软雅黑')

    section = document.sections[0]
    section.left_margin = Cm(2.5)
    section.right_margin = Cm(2.5)

    # 标题----------------------------
    dochead = document.add_heading('修饰肽段motif识别报告', 0)
    dochead.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER

    # 第一段--------------------------
    preinfo1 = '蛋白质翻译后修饰是调节蛋白质生物学功能的关键步骤之一，' + \
               '是蛋白质动态反应和相互作用的一个重要分子基础，' + \
               '同时也是细胞信号网络调控的重要靶点。' + \
               '蛋白质翻译后修饰一般需要通过上游的酶去识别底物特定的motif来完成，因此，' + \
               '识别和研究修饰蛋白质的保守motif对于蛋白质翻译后修饰和修饰位点的预测，' + \
               '以及细胞信号通路的发现具有重要意义。'
    doc1 = document.add_paragraph(preinfo1)
    doc1.paragraph_format.first_line_indent = Cm(0.5)
    doc1.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    doc1.style.font.size = Pt(12)

    # 第二段--------------------------
    preinfo2 = '我们利用MEME软件对鉴定到的' + \
               modifyType + \
               '修饰肽段的motif进行了分析，分析结果见表1。'
    doc2 = document.add_paragraph(preinfo2)
    doc2.paragraph_format.first_line_indent = Cm(0.5)
    doc2.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    doc2.style.font.size = Pt(12)

    # 表格---------------------------

    # 表头
    tablehead = document.add_paragraph()
    runth = tablehead.add_run('表1 ')
    runth.font.size = Pt(10)
    runth.bold = True
    runth2 = tablehead.add_run(modifyType + '修饰肽段motif分析结果统计(occurrences = ' +
                               str(occurrences) + ',significance = ' +
                               str(significance) + ',background = ' +
                               background + ')')
    runth2.font.size = Pt(10)
    runth2.bold = True
    tablehead.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER

    # 新section
    new_section = document.add_section(WD_SECTION.CONTINUOUS)
    new_section.left_margin = Cm(1)
    new_section.right_margin = Cm(1)

    # 表格主体
    table = document.add_table(rows=momo1.shape[0] + 1, cols=5)
    table.style = 'Table Grid'
    table.alignment = WD_TABLE_ALIGNMENT.LEFT
    table.style.font.size = Pt(10)
    table.autofit = False

    # 各列宽度
    widths = [Cm(1.75), Cm(6), Cm(4.75)] + [Cm(4)] * 2
    for row in table.rows:
        for idx, width in enumerate(widths):
            row.cells[idx].width = width
    # 固定表头
    fixedHead = ['#', 'Motif Logo', 'Motif', 'Score',
                 'Fold Increase']

    for idx, name in enumerate(fixedHead):
        # table.rows[0].cells[idx].text=name
        table.rows[0].cells[idx].vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        table.rows[0].cells[idx].add_paragraph().add_run(name).bold = True

    # 数据填充
    for cols in range(5):
        for row in range(1, momo1.shape[0] + 1):
            column = table.columns[cols]
            if cols == 0:
                cell = column.cells[row]  # .text=str(row)
                cell.text = str(row)
                # cell.width=Cm(1)
            elif cols == 1:
                cell = column.cells[row]
                # cell.width=Cm(5)
                cell1 = cell.add_paragraph()
                cell1.paragraph_format.left_indent = Cm(-0.3)
                cell2 = cell1.add_run()
                cell2.add_picture(path + '/' + motif_picture[row - 1], width=Cm(4.5), height=Cm(2.5))
            else:
                cell = column.cells[row]  # .text=str(momo1.iat[row-1,cols-2])
                # cell.width=Cm(3)
                cell.text = str(momo1.iat[row - 1, cols - 2])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER

    # 备注
    #tablenote = document.add_paragraph()
    #posinfo1 = '备注：参数设置中significance未经Bonferroni校正，' + \
               #'motif-x significance = 0.00018大致相当于' + \
               #'Bonferroni corrected P-value = 0.005'
    #runtn = tablenote.add_run(posinfo1)
    #runtn.blod = True
    #runtn.font.size = Pt(10)

    #tablenote.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.LEFT

    # 保存输出
    print('output:' + path + '/修饰肽段的motif识别报告_' + modifyType + '.docx')
    document.save(path + '/修饰肽段的motif识别报告_' + modifyType + '.docx')
except:
    with open(os.path.join(path, '备注.txt'), 'w') as f:
        f.write('肽段在数据库中无motif!')

# ==========================================
# 运行motif.pl
# command1="bash /database/proteome/code_Version1/MoMo/LogoChange.sh"
# os.system(command1)
# command="perl D:/Work_code/motif/motif_count.pl motif_detail.txt motif_fold.txt " + path

