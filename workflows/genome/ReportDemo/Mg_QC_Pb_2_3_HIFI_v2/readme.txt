#pacbio
mkdir pacbio #在与1_RawData同级目录下创建
#把pacbio原始数据和长度分布图放到pacbio/ 下
#命名如下：
└── pacbio
    ├── ${name}.bam
    ├── ${name}.fastq.gz
    ├── ${name}.summary 
    ├── reads_length.pdf 
    └── reads_length.png
#生成报告，填写好project.txt里的相关信息,开题单号写好，最后生成: 开题单号.html
cp /PERSONALBIO/Work/Mg/Mg01/Report_temlate/Complete_genome_bac_pb/project.txt .
python3  /PERSONALBIO/Work/Mg/Mg01/Report_temlate/Complete_genome_bac_pb/report_stat.py  project.txt
python3  /PERSONALBIO/Work/Mg/Mg01/Report_temlate/Complete_genome_bac_pb/report_web.py   project.txt report_stat
#在1_RawData下创建illumina/
mv 1_RawData/* illumina/ #将二代数据放到 illumina/
#将 pacbio/ 放到 1_RawData/ 下与 illumina/ 并列
mv pacbio/ 1_RawData/

