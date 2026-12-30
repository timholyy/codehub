#!/PERSONALBIO/work/microbio/m00/project/MetaDenovo_V1/envs/miniconda3/envs/R3.6.1/bin/python
# -*- coding: utf-8 -*-

from sys import argv
from jinja2 import Template
import re

example = """
# 菌群宏基因组学研究报告

## 项目整体流程概况

### 项目信息

&[](./overview/projInfo.tsv)

### 分析流程
![分析流程图](./static/icon/flow.png)
### 分析目录

| 分析项目                                 | 分析要求                                                     |
| :--------------------------------------- | ------------------------------------------------------------ |
|2 项目分析结果                            |                                                              |
|  2.1 序列处理分析                        |                                                              |
|      2.1.1 测序数据质控                  |                                                              |
|        2.1.1.1 质控统计表                |                                                              |
|        2.1.1.2 碱基质量分布              |                                                              |
|        2.1.1.3 碱基预期错误率分布        |                                                              |
|        2.1.1.4 碱基含量分布              |                                                              |
|        2.1.1.5 非目标读长去除            |                                                              |
|      2.1.2 reads序列物种注释             |                                                              |
|        2.1.2.1 reads序列物种注释         |                                                              |
|        2.1.2.2 reads序列物种丰度表       |                                                              |
|      2.1.3 序列组装与基因预测            |                                                              |
|        2.1.3.1 拼接结果统计表            |                                                              |
|        2.1.3.2 基因预测结果统计表        |                                                              |
|        2.1.3.3 非冗余基因集统计表        |                                                              |
|      2.1.4 基因丰度计算                  |                                                              |
|        2.1.4.1 序列比对统计表            |                                                              |
|        2.1.4.2 基因丰度表                |                                                              |
|      2.1.5 基因序列物种与功能注释        |                                                              |
|        2.1.5.1 物种注释统计表            |                                                              |
|        2.1.5.2 物种丰度表                |                                                              |
|        2.1.5.3 功能注释统计表            |                                                              |
|        2.1.5.4 功能丰度表                |                                                              |
<small><b>注1</b>：部分项目可以在不满足基本要求的情况输出结果，但可能统计上并没有意义 (<i>P</i> 值永远不会小于 0.05)，也不具有生物学意义，并不适合发表，需要引起注意。样本数不少于 10 个时，一般可以实现全部的分析项目。</small></br>

<small><b>注2</b>：对于随机森林分析，一般建议总样本数不少于50个时，可用于构建具有现实意义的分类器模型(如用于医学诊断)；当总样本数少于50个时，仅可以作为标志物种的查找手段，而分类器准确性容易过拟合而不具有参考价值。</small>

"""

html = """
<!DOCTYPE html>
<html lang="en">
    <head>
        <meta charset="UTF-8">
        <meta name="renderer" content="webkit">
        <meta name="viewport" content="width=device-width, initial-scale=1, shrink-to-fit=no">
        <title>{{ title }}</title>
        <link type="text/css" rel="stylesheet" href="static/css/bootstrap.min.css">
        <link type="text/css" rel="stylesheet" href="static/css/report.css">
        <link type="text/css" rel="stylesheet" href="static/css/bootstrap-table.css">
        <link type="text/css" rel="stylesheet" href="static/css/table.css">
        <script src="static/js/jquery-3.1.0.min.js" type="text/javascript"></script>
        <script src="static/js/bootstrap.min.js" type="text/javascript"></script>
        <script src="static/js/tables.js" type="text/javascript"></script>
        <script src="static/js/base.js" type="text/javascript"></script>
        <script src="static/js/bootstrap-table.js"></script>
        <script src="static/js/tableExport.js"></script>
        <script src="static/js/bootstrap-table-export.js"></script>
        <script src="static/js/tableList.js"></script>
        <script type="text/javascript" src="http://cdn.mathjax.org/mathjax/latest/MathJax.js?config=AM_HTMLorMML-full"></script>
    </head>
    <body data-spy="scroll" data-target=".scrollspy">
        <div id="slide-nav">
            <a href="http://www.personalbio.cn/" class="slide-nav-logo">
                <img src="./images/img/cor-logo.png" alt="" align="left">
            </a>
            <h2 class="slide-nav-title">{{ title }}</h2>
        </div>
        <div id="sidebar" class="fixed-column fixed-column-top bg-blue d-print-none bg-color">
            <ul class="nav justify-content-center">
            {% for page in pages %}
                {% if loop.first %}
                <li class="mb-3 justify-item{{ page.id }}">
                    <a class="active" data-toggle="pill" href="#part{{ page.id }}_tab_pane">{{ page.title }}</a>
                </li>
                {% else %}
                <li class="mb-3 justify-item{{ page.id }}">
                    <a class="" data-toggle="pill" href="#part{{ page.id }}_tab_pane">{{ page.title }}</a>
                </li>
                {% endif %}
            {% endfor %}
            </ul>
        </div>
        <div id="frontpage" class="d-none d-print-block">
            <img src="static/icon/page_bg.jpg">
            <div id="pageTitle">
                <p>项目名称：{{ title }}</p>
                <p>委托单位：XXXXXXXX</p>
                <p>制定日期：2020年XX月XX日</p>
            </div>
        </div>
        
        <div id="floatbar" class="d-print-none">
            <div id="floatbar_goTop">
                <span class="glyphicon glyphicon-chevron-up"></span>
                <p>返回顶部</p>
            </div>
            <div class="floatbar-wrap">
                <div class="floatbar-file float-mouse">
                    <a href="">
                        <span class="glyphicon glyphicon-save-file"></span>
                        <p>文件下载</p>
                    </a>
                </div>
                <div class="float_btn float-mouse">
                    <span class="glyphicon glyphicon-envelope"></span>
                    <p>联系方式</p>
                </div>
                <!-- <div class="float_btn"><span class="glyphicon glyphicon-qrcode"></span><p>微信订阅号</p></div> -->
                <div class="floatbar-info float-mouse">
                    <a id="fankui" href="http://c.eqxiu.com/s/U1PFE5Pk" target="_blank">
                        <span class="glyphicon glyphicon-info-sign"></span>
                        <p>信息反馈</p>
                    </a>
                </div>
                <!-- <div id="floatbar_remove"><span class="glyphicon glyphicon-remove"></span></div> -->
                <!-- <div id="floatbar_goTop"><span class="glyphicon glyphicon-chevron-up"></span><p>返回顶部</p></div> -->
            </div>
            <div class="packup packup-active">
                <i class="glyphicon glyphicon-plus"></i>
            </div>
        </div>
        <div class="float_tips tel-box">
            <div class="tel-left">
                <p class="tel-left-p">
                    <b>版权所有：</b>
                    <br>派森诺生物微生物组事业部
                </p>
                <p class="tel-left-p">
                    <b>邮箱：</b>
                    <br>metasupport@personalbio.cn
                </p>
            </div>
            <div class="tel-left-border">
                <div></div>
            </div>
            <img src="static/icon/2Dplot_1.jpg" alt="" class="tel-right">
        </div>
        <div class="float_tips">
            <img src="static/icon/2Dplot_1.jpg" alt="">
        </div>
        <div class="float_tips">
            <img src="static/icon/2Dplot_2.png" alt="">
        </div>
        <div class="tab-content">
            {% for page in pages %}
            <div id="part{{ page.id }}_tab_pane" class="tab-pane {% if loop.first %}active{% endif %} bg-gray d-print-block">
                <div class="catalog fixed-column bg-white d-print-none catalog-id1">
                    <!-- <a href="http://www.personalbio.cn" target="_blank" class="tab-content-a"><img src="static/icon/logo.png" link="www.personalbio.cn"></a> -->
                    <nav class="nav-pills scrollspy nav-pills-top nav-pills-one">
                    {% for part in page.parts %}
                        <a class="nav-link {% if loop.first %}active-color{% endif %}" href="#part{{ page.id }}_ch{{ part.id }}">{{ page.id }}.{{ part.id }} &nbsp;{{ part.title }}</a>
                        {% if part.subparts|length > 0 %}
                        <nav class="nav-pills nav-pills-two">
                            {% for subpart in part.subparts %}
                            <a class="nav-link" href="#part{{ page.id }}_ch{{ part.id }}_{{ subpart.id }}">{{ page.id }}.{{ part.id }}.{{ subpart.id }} &nbsp;{{ subpart.title }}</a>
                            {% endfor %}
                        </nav>
                        {% endif %}
                    {% endfor %}
                    </nav>
                </div>
                <div class="content bg-white content-id{{ page.id }}">
                    <div class="col-12 border-bottom mb-5 d-none d-print-block" style="page-break-before: always;">
                        <img src="static/icon/logo.png" class="col-2 offset-10 mb-2"/>
                    </div>
                    <div class="partSeg row text-center d-none d-print-block" style="margin-top: 40%">
                        <h1 class="display-4 font-weight-bold">{{ page.title }}</h1>
                    </div>
                    {% for part in page.parts %}
                    <div id="part{{ page.id }}_ch{{ part.id }}" class="mar-bot-80">
                        <div class="col-12 border-bottom mb-5 d-none d-print-block" style="page-break-before: always;">
                            <img src="static/icon/logo.png" class="col-2 offset-10 mb-2"/>
                        </div>
                        <h2 class="chapter-title base-item1">{{ page.id }}.{{ part.id }} &nbsp;{{ part.title }}</h2>
                        {% if part.subparts|length > 0 %}
                        {% for subpart in part.subparts %}
                        <div id="part{{ page.id }}_ch{{ part.id }}_{{ subpart.id }}" class="mar-bot-80">
                            <div class="col-12 border-bottom mb-5 d-none d-print-block" style="page-break-before: always;">
                                <img src="static/icon/logo.png" class="col-2 offset-10 mb-2"/>
                            </div>
                            <h3 class="section-title base-item10">{{ page.id }}.{{ part.id }}.{{ subpart.id }} &nbsp;{{ subpart.title }}</h3>
                            {{ subpart.text }}
                        </div>
                        {% endfor %}
                        {% else %}
                        {{ part.text }}
                        {% endif %}
                    </div>
                    {% endfor %}
                </div>
            </div>
            {% endfor %}
        </div>
        <div class="carousel-img-zoom">
            <img src="./result/img/1.png" alt="">
        </div>
        <script src="static/js/main.js"></script>
    </body>
</html>
"""

para = """
<p class="paragraph">{text}</p>
"""

bold = """<strong>{text}</strong>"""

link = """<a href="{url}" target="_blank">{name}</a>"""

img = """
                            <div component_type="img">
                                <div class="row" style="text-align: center;">
                                    <div class="col-xl-10 col-lg-10 col-10 offset-xl-1 offset-lg-1 offset-1">
                                        <img class="img-fluid" alt="" src="{url}">
                                        <b class="imgname col-12">{title}</b>
                                        <p class="tablenote col-12">
                                        {text}
                                        </p>
                                    </div>
                                </div>
                            </div>
"""
iframe = """
                            <div component_type="img">
                                <div class="row">
                                    <div class="col-xl-10 col-lg-10 col-10 offset-xl-1 offset-lg-1 offset-1">
                                        <iframe width=800px height=800px alt="" src="{url}"></iframe>
                                        <b class="imgname col-12">{title}</b>
                                        <p class="tablenote col-12">
                                        {text}
                                        </p>
                                    </div>
                                </div>
                            </div>
"""

table = """
                            <div class="row" component_type="table">
                                <div class="col-xl-8 col-lg-8 col-8 offset-xl-2 offset-lg-2 offset-2">
                                    <table class="onehead_table three-line-table table-sm" id="">
                                        <tbody>
                                        {% for item in table %}
                                        <tr>
                                            {% for it in item %}
                                            {{ it }}
                                            {% endfor %}
                                        </tr>
                                        {% endfor %}
                                        </tbody>
                                    </table>
                                    </div>
                            </div>
"""

table_link = """
                            <div class="row" component_type="table">
                                <div class="col-xl-10 col-lg-10 col-12 offset-xl-1 offset-lg-1">
                                    <b class="tablename col-12">{{ title }}</b>
                                    <div id="reportTableDiv">
                                    <table id="reportTable{{ num }}"></table>
                                    </div>
                                    <script type="text/javascript">
                                        $('#reportTable{{ num }}').bootstrapTable({
                                            height: 300,
                                            pagination: true,
                                            pageSize: 10,
                                            pageNumber: 1,
                                            showColumns: true,
                                            showExport: true,
                                            exportDataType: 'basic',
                                            exportTypes: ['csv', 'xls', 'doc', 'txt'],
                                            search: true,
                                            tableTitle: '{{ table.title }}',
                                            optionalParams: {
                                                fileName: '{{ table.title }}',
                                            },
                                            titleContent: {{ table.content }},
                                            columns: [
                                            {% for col in table.cols %}
                                            {field:"{{ col }}",title:"{{ col }}",align:"center",valign:"middle",sortable:"true"},
                                            {% endfor %}
                                            ],
                                            data: [
                                            {% for data in table.datas %}
                                            {{ data.__str__() }},
                                            {% endfor %}
                                            ],
                                            ellipsis: false,
                                            formatLoadingMessage: function () {
                                                return "请稍等，正在加载中...";
                                            },
                                            onSearch: function (text) {
                                            },
                                            onPageChange: function (size, number) {

                                            },
                                            formatNoMatches: function() {
                                                return '暂无相关内容！';
                                            }
                                        });
                                        $(window).resize(function () {
                                            $('#reportTable{{ num }}').bootstrapTable('resetView');
                                        });
                                    </script>
                                </div>
                            </div>
"""

def parse_table(item):
    with open(item) as t:
        content = t.read().strip().split("\n")

    content = [ line.split("\t") for line in content ]
    data = [ dict(zip(content[0], line)) for line in content[1:] ]
    table = {
        "title" : "",
        "cols" : content[0],
        "content" : content[0].__str__(),
        "datas" : data
    }
    return table

def insert_table(tbl):
    global table
    t = Template(table)
    return t.render(table=tbl)

def cons_page(page):
    pages = []
    for p in page:
        if p["level"] == "h2":
            pages.append(p)
        elif p["level"] == "h3":
            pages[-1]["parts"].append(p)
        elif p["level"] == "h4":
            pages[-1]["parts"][-1]["subparts"].append(p)
    return pages
    
    
def parse(md_f):
    html_text = ""
    global html
    page = []
    table = []
    table_cnt = 0
    id = 0
    num = 0
    subnum = 0
    text = ""
    with open(md_f) as md:
        for line in md:
            line = line.strip()
            if not line:
                continue
                
            if line.startswith("|"):
                if not "----" in line:
                    row = line.split("|")
                    row = [ item.strip() for item in row ]
                    table.append(row[1:-1])
                else:
                    row = line.split("|")
                    row = [ item.strip() for item in row ]
                    t_flag = []
                    for i in range(1, len(row)-1):
                        if row[i].startswith(":") and not row[i].endswith(":"):
                            t_flag.append("left")
                        elif row[i].endswith(":"):
                            t_flag.append("right")
                        else:
                            t_flag.append("center")
            else:
                if table:
                    for i in range(len(table)):
                        for j in range(len(t_flag)):
                            table[i][j] = '<th style="text-align: {}">{}</th>'.format(t_flag[j], table[i][j])
                    text += insert_table(table)
                    table = []
                
            row = line.split(" ")
            title = " ".join(row[1:])

            if row[0] == "#":
                main_title = title
                id=-1
            elif row[0] == "##":
                if page:
                    page[-1]["text"] = text
                    text = ""
                id += 1
                num = 0
                subnum = 0
                page.append({
                    "level" : "h2",
                    "id" : id,
                    "title" : title,
                    "parts" : []
                })
                
            elif row[0] == "###":
                if page:
                    page[-1]["text"] = text
                    text = ""
                num += 1
                subnum = 0
                page.append({
                    "level" : "h3",
                    "id" : num,
                    "title" : title,
                    "text" : "",
                    "subparts" : []
                })
            elif row[0] == "####":
                if page:
                    page[-1]["text"] = text
                    text = ""
                subnum += 1
                page.append({
                    "level" : "h4",
                    "id" : subnum,
                    "title" : title,
                    "text" : "",
                })
            elif row[0] == "#####":
                text += '<h4 class="chapter-title base-item8">{}</h4>'.format(title.replace(' ', ' &nbsp;'))
            elif line.startswith("!"):
                name = line[2:line.find("]")]
                url = line[line.find("(")+1:line.find(")")]
                global img
                text += img.format(url=url, title=name, text="")
            elif line.startswith("^"):
                name = line[2:line.find("]")]
                url = line[line.find("(")+1:line.find(")")]
                global iframe
                text += iframe.format(url=url, title=name, text="")
            elif line.startswith("&"):
                name = line[2:line.find("]")]
                url = line[line.find("(")+1:line.find(")")]
                table_cnt += 1
                global table_link
                t = Template(table_link)
                text += t.render(table=parse_table(url), title=name, num=table_cnt)
            elif line.startswith("|"):
                pass
            elif line.startswith("<"):
                text += line
            elif line.endswith(">"):
                text += line
            else:
                # bold
                strong = re.compile('\*\*([^\*]*)\*\*')
                image = re.compile('\[([^\[\]]*)\]\(([^\(\)]*)\)')
                italic = re.compile('\*([^\*]*)\*')
                line = re.sub(strong, lambda x: bold.format(text=x.groups()[0]), line)
                line = re.sub(image, lambda x: link.format(name=x.groups()[0], url=x.groups()[1]), line)
                line = re.sub(italic, lambda x: '<i>{}</i>'.format(x.groups()[0]), line)
                text += para.format(text=line)
                
    page[-1]["text"] = text
    pages = cons_page(page)
    global html
    t = Template(html)
    return t.render(pages=pages, title=main_title)
    
def main():
    print(parse(argv[1]))
    

if __name__ == "__main__":
    main()
