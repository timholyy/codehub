# lefse分析

```
python 3.3.4_funcLEfSe.py 3.3.4_funcLEfSe_1.conf
```
## 输入文件
```
输入文件为${database}_${level}_${abundance}.tsv；来源于1.5.4_FuncAbdByGenes/input
```
**注意，需要使用一个默认设置的 3.3.4_funcLEfSe_2.conf和3.3.4_funcLEfSe_3.conf**


### 线上分析分为2种情况

#### 1.此时浏览器显示为柱状图，且客户修改了“图表调整”并点击修改按钮；
#### 此时 前端应传输1个修改后的*2.conf文件。
#### 将进行完整的柱状图的绘图步骤
```
Rscript 3.3.4_funcLEfSe_1.R 3.3.4_funcLEfSe_2.conf
```

#### 2.此时浏览器显示为分支图，且客户只修改了“图表调整”并点击修改按钮；
#### 此时 前端应传输1个修改后的*3.conf文件；且其中analysis参数设置为"FALSE";注意，其他参数也必须提供完整
#### 默认将跳过lefse分析步骤；进行简化的分支图的绘图步骤
#### 但若调整了颜色，最高分类水平，丰度过滤阈值，则进行的是完整的分支图绘图步骤（所以参数必须提供完整）
```
Rscript 3.3.4_funcLEfSe_2.R 3.3.4_funcLEfSe_3.conf
```

#### 输入的分组文件（无subclass）：

```
RawSampleID	NewSampleName	Treat1
11	11	A
13	13	A
19	19	A
20	20	B
21	21	B
59	59	B
```


#### 输入的分组文件（有subclass）：

```
RawSampleID	NewSampleName	Treat1	Treat2
11	11	A	U1
13	13	A	U2
19	19	A	U3
20	20	B	U1
21	21	B	U2
59	59	B	U3
```

**需要注意的是第一列和第三列，分别代表样本名和对应的组名，如果存在第四列，且属于线上分析的情况1，则会subclass 的willcoxon分析，反之则不会；第二列改名的暂不使用**


#### 配置文件：
##### 详见各文件内注释


#### 输出文件：

```
output/
├── lefse_results.xls
├── lefse_effect_size_rank.png
├── lefse_effect_size_rank.svg
├── lefse_effect_size_rank.pdf
├── lefse_cladogram.png
├── lefse_cladogram.svg
└── lefse_cladogram.pdf
```


##### lefse_results.xls

```
Taxa	Abundace	Group	LDA_score	Pvalue
Bacteria.Chloroflexi.SHA_26.SHA_26.SHA_26	3.68034899991	group1	3.17994691786	4.25606133147e-06
Bacteria.Cyanobacteria.Oxyphotobacteria.Synechococcales.Synechococcaceae.Synechococcus_PCC_7942	2.30383056031			-
Bacteria.Proteobacteria.Deltaproteobacteria.Desulfarculales.Desulfarculaceae	3.81506092766	group2	3.39955804463	1.3749035434e-06
```

**第一列为分类单元名，第二列为转化后的丰度值，第三列为显著且丰度最高的组，第四列为LDA值，第五列为kw检验的P值**
