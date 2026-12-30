rawDataCommand=\
r'''
cut -f 1 raw_fastq.txt |xargs -i mkdir -p {}/1_RawData

awk '{{if(!a[$1]++){ op=">" }else{op=">>"} ;print "cat "$3" "op" "$1"/1_RawData/"$1"_PE400_R1.fq.gz"}}' raw_fastq.txt |sh
awk '{{if(!a[$1]++){ op=">" }else{op=">>"} ;print "cat "$4" "op" "$1"/1_RawData/"$1"_PE400_R2.fq.gz"}}' raw_fastq.txt |sh
'''

fastqcCommand=\
r"""
mkdir -p {sample}/1_RawData/fastQC 
fastqc -o {sample}/1_RawData/fastQC -t 2 {sample}/1_RawData/*gz
cd {sample}/1_RawData/fastQC
ls *zip|xargs -i unzip {{}}
"""
       
ntCommand=\
r"""
cd {sample}/2_HQData/

perl -e 'system("zcat {sample}_HQ_R1.fq.gz|head -n 40000 |seqkit fq2fa > {sample}.fasta ")'
blastn -db /PERSONALBIO/work/genome/g01/database/NCBI/NT/nt -query {sample}.fasta -out {sample}.blast -num_threads 16 -num_descriptions 1 -num_alignments 1 -dust no
perl /PERSONALBIO/work/genome/g04/bin/Survey/xml_blast_parser.pl {sample}.blast {sample}.result

awk '{{if(!a[$1]++||FNR>1)print}}' {sample}.result |cut -f 7|perl -alne 'shift @F if $F[0]=~/PREDICTED/;$x++;$hash{{join(" ",@F[0,1])}}++;END{{foreach (sort {{$hash{{$b}}<=>$hash{{$a}}}} keys %hash){{next if $_ =~/^XXX/;print join("\t",$_,$hash{{$_}},sprintf("%.2f",$hash{{$_}}*100/10000))}}}}' > {sample}.species.xls
"""


hqdataCommand=\
r"""
mkdir -p {sample}/2_HQData/
fastp -i {sample}/1_RawData/{sample}_PE400_R1.fq.gz -o {sample}/2_HQData/{sample}_HQ_R1.fq.gz -I  {sample}/1_RawData/{sample}_PE400_R2.fq.gz -O {sample}/2_HQData/{sample}_HQ_R2.fq.gz --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --length_required=50  -e 20 --n_base_limit 5 -w 10 -j {sample}/1_RawData/{sample}.json  -h {sample}/1_RawData/{sample}.html  
"""
fastqsummaryCommand=\
r'''
cd {sample}/1_RawData/
cat {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz | seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_PE400_R1.fq.gz {sample}_PE400_R2.fq.gz > {sample}.md5
cd ../2_HQData
cat {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz | seqtk xuhqc - > {sample}.summary
sed -i 's/prefix/{sample}/g' {sample}.summary
md5sum {sample}_HQ_R1.fq.gz {sample}_HQ_R2.fq.gz > {sample}.md5
'''
surveyCommand=\
r"""
mkdir -p {sample}/3_Survey
cd {sample}/3_Survey
realpath ../2_HQData/*gz|xargs -i echo zcat {{}} > generators
jellyfish count -m 19 -C -t 12 -s 10G -o 19_kmer -g generators -G 4
jellyfish histo -v -o 19_kmer.histo 19_kmer -t 12 -h 150000
jellyfish stats 19_kmer -o 19_kmer.stat
Rscript /PERSONALBIO/work/genome/g00/software/biosoftware/genomescope/genomescope-1.0.0/genomescope.R 19_kmer.histo 19 150 ./
"""
reportCommand=\
r"""
cp -r /PERSONALBIO/work/genome/g04/bin/Survey/Report/ {sample}/
rm {sample}/Report/pictures/*

sh /PERSONALBIO/work/genome/g04/bin/Survey/cp_report.sh {sample}

python3 /PERSONALBIO/work/genome/g04/bin/Survey/kmer_summary.py {sample}


echo -e "项目编号\t{contractID}\n开题单号\t{projectID}\n项目类型\t基因组Survey分析\n样本数目\t{sampleNumber}\n测序平台\tIllumina NovaSeq\n完成日期\t$(date +%Y年%m月%d日)\n技术支持\t025-58185663-834，genome_support@personalbio.cn\n" > {sample}/Report/table/project.txt

cd {sample}/Report/
python3 ./md2html.py ./Survey.md > ./report.html

sed -i 's/委托单位：XXXXXXXX/委托单位：{address}/' ./report.html
 
sed -i 's/page_bg.jpg/{page_bg}/g' ./report.html

rm  md2html.py Survey.md
"""

resultCommand=\
r'''
mkdir -p scp_tmp/{}
'''


projectText=\
"""项目编号	{contractID}
开题单号	{projectID}
项目类型	基因组Survey分析
样本数目	{sampleNumber}
测序平台	Illumina NovaSeq
完成日期	{date}
技术支持	025-58185663-834，genome_support@personalbio.cn
"""

