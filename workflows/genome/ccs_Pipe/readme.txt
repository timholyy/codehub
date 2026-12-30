        流程目录：/PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/
        1.准备文件：
                根据项目信息从228把原始下机数据 xxx.subreads.bam 和 xxx.subreads.bam.pbi 考到自己的工作目录。（不需要改名字，考到自己能找到的地方即可）。
        2.处理数据：
                perl /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/pipe_ccs.pl   -i  xxx.subreads.bam  -n  XXX -c 20 -s TTTT
                	-i    <subread file>    subread.bam 文件 （pbi文件需要跟subread.bam放在一起）
	                -n   <samplename>      样品名
	                -c    <chunk>           <optional> ccs步骤拆分的数量，默认是分20个运行
	                -s    <string>           <optional> default:TTTT  rawstat->ccs->mergebam->ccsstat  控制做哪些步骤。这个参数可以不给，默认是都做，偶尔跑断了需要重新跑的时候按需要设置。
               
                简单描述：这个程序会在运行程序的目录下创建1_RawData，2_HiFiRead，然后把 -i 参数提供的 xxx.subreads.bam 软连接到1_RawData/ 样品名.subreads.bam进行处理。
                                 程序里拆分运行ccs的时候会投任务出去，所以这一步需要投到batch3去运行。（batch3上的节点是可以投任务的 batch1 batch2不行）
                echo " perl /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/pipe_ccs.pl   -i  xxx.subreads.bam  -n  XXX -c 20 -s TTTT" | qsub -N  pipe-ccs  -d $(pwd) -l nodes=1:ppn=2 -q Batch3  
        3.生成报告：
                cp /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/Report/project.txt .
                python3 /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/Report/report_stat.py project.txt
                python3 /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/Report/report.py project.txt  report_stat
        4.准备交付文件：
                perl /PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe/file_tree_scp.pl
                最后把Scp_tmp下面的文件全考到193服务器交付。
        5.目录结构：
├── 1_RawData
│   ├── HZ_G_1.subreads.bam
│   ├── HZ_G_1.subreads.bam.md5
│   ├── HZ_G_1.subreads.bam.pbi
│   ├── HZ_G_1.subreads.fastq.gz
│   ├── HZ_G_1.subreads.fastq.gz.md5
│   ├── HZ_G_1_subreads_length.pdf
│   ├── HZ_G_1_subreads_length.png
│   └── HZ_G_1.subreads.summary
├── 2_HiFiRead
│   ├── HZ_G_1.ccs.bam
│   ├── HZ_G_1.ccs.bam.md5
│   ├── HZ_G_1.ccs.fastq.gz
│   ├── HZ_G_1.ccs.fastq.gz.md5
│   ├── HZ_G_1_ccs_length.pdf
│   ├── HZ_G_1_ccs_length.png
│   └── HZ_G_1.ccs.summary
└── report
