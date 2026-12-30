#!/usr/bin/perl -w
use Parallel::ForkManager;
if (@ARGV !=1) {
	print "perl 210_qr2.1_3_kuangjiatu.pl name\n";
	exit;
}
my $name=shift;
my $pm_RAW= Parallel::ForkManager->new(1);
mkdir '2_HQData';
{
	$pm_RAW->start and next;
chdir '1_RawData';
my @raw=glob("*");
if (@raw>2) {
	print "too munch in 1_RawData\n";
	exit;
}
if ($raw[0]=~m/gz\Z/) {
my $pm_zip=Parallel::ForkManager->new(2);
	{
		$pm_zip->start and next;
	system "/PERSONALBIO/work/genome/g00/software/local/bin/pigz -d -p 8 $raw[0]";
	$pm_zip->finish;
	}
	{
		$pm_zip->start and next;
	system "/PERSONALBIO/work/genome/g00/software/local/bin/pigz -d -p 8 $raw[1]";
	$pm_zip->finish;
	}
	$pm_zip->wait_all_children;
		@raw=glob("*");
}
print "pigz -d done!\n";
rename $raw[0],$name.'_PE400_R1.fastq';
rename $raw[1],$name.'_PE400_R2.fastq';

#@raw=glob("*.fastq");
#mkdir 'fastQC';
#my $pm_fq=Parallel::ForkManager->new(2);
#{
#	$pm_fq->start and next;
#	system "/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/fastqc $raw[0]  -o fastQC -t 32";
#	$pm_fq->finish;
#}
#{
#	$pm_fq->start and next;
#	system "/PERSONALBIO/Work/Mg/Mg02/anaconda2/bin/fastqc $raw[1]  -o fastQC -t 32";
#	$pm_fq->finish;
#}
#print "fastQC start!\n";

system "/PERSONALBIO/work/genome/g00/software/local/bin/AdapterRemoval  --threads  24 --file1 $raw[0] --file2 $raw[1] --output1 ../2_HQData/$name.R1.fq --output2 ../2_HQData/$name.R2.fq";
print "adapter Removal done!";
system "perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/Q20_Q30_GC.pl 33 $name.summary $raw[0] $raw[1]&";
$pm_RAW->finish;
}
$pm_RAW->wait_all_children;
chdir '2_HQData';
######################### SOAP ########################
system "perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/SOAPec.pl $name.R1.fq $name.R2.fq $name.SOAP";
system "perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/Q20_Q30_GC.pl 33 $name.summary $name.SOAP_cor_R1.fq $name.SOAP_cor_R2.fq &";
print "SOAP done!\n";

######################### spades ######################
mkdir '../spades';
chdir '../spades';
my $pm_spades=Parallel::ForkManager->new(2);
{
	$pm_spades->start and next;
system "python /PERSONALBIO/work/genome/g00/software/biosoftware/SPAdes/SPAdes-3.15.4-Linux/bin/spades.py --threads=24 -1 ../2_HQData/$name.SOAP_cor_R1.fq -2 ../2_HQData/$name.SOAP_cor_R2.fq -o $name.SPAresult";
	$pm_spades->finish;
}
$pm_spades->wait_all_children;
mkdir 'rna';
chdir 'rna';
system "python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/rRNA_run_v2.py ../$name.SPAresult/scaffolds.fasta $name euk";
chdir '..';
mkdir 'blast';
system "cp $name.SPAresult/scaffolds.fasta blast/";
system "/PERSONALBIO/work/genome/g00/software/biosoftware/blast/ncbi-blast-2.13.0/bin/blastn -db /PERSONALBIO/work/genome/g01/database/NCBI/NT/nt -query $name.SPAresult/scaffolds.fasta -out blast/spades_blast -num_threads 16 -num_descriptions 1 -num_alignments 1 -dust no";
######################### A5-Miseq assembly####################
mkdir '../A5';
chdir '../A5';
#my $pm_a5=Parallel::ForkManager->new(2);
#{
#	$pm_a5->start and next;
#system "perl /PERSONALBIO/Work/Mg/Mg02/software/a5_miseq_linux_20160825/bin/a5_pipeline.pl --threads=24 ../2_HQData/$name.SOAP_cor_R1.fq ../2_HQData/$name.SOAP_cor_R2.fq $name.a5_result";
#	$pm_a5->finish;
#}
#$pm_a5->wait_all_children;
#print "A5 Assembly done!!!!!\n";
mkdir 'rna';
chdir 'rna';
#system "python /PERSONALBIO/Work/Mg/Mg01/script/rRNA_run_v2.py ../$name.SPAresult/scaffolds.fasta $name bac &";
chdir '..';
system "perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/xml_blast_parser.pl ../spades/blast/spades_blast ../spades/blast/spades_blast.xls";
######################### A5-Depth ###############################
#depth文件第一列id号，第二列比对reads数，第三列序列长度，第四列GC含量
#my $pm_depth=Parallel::ForkManager->new(2);
#{
#	$pm_depth->start and next;
#system "samtools view -h $name.a5_result.raw1.pe.sort.bam > $name.sam";
#system "python /PERSONALBIO/Work/Mg/Mg02/bin/sam_depth_new.py $name.a5_result.contigs.fasta $name.sam > depth";
#	$pm_depth->finish;
#}
#$pm_depth->wait_all_children;
######################### sequence need #############################
#挑选序列长度大于500，测序深度大于0.1
#system "less depth |awk '{if(\$4>=0.1)print \$1}' > need_sequence.id";
#system "rm $name.sam";
######################### reads management ########################
system "/PERSONALBIO/work/genome/g00/software/local/bin/pigz -p 8 ../1_RawData/*.fastq";
system "rm ../2_HQData/$name.R1.fq";
system "rm ../2_HQData/$name.R2.fq";
@raw=glob("../1_RawData/*.fastq.gz");
system "mkdir -p ../1_RawData/QC";
system "/PERSONALBIO/work/genome/g00/software/local/bin/fastp -i $raw[0] -o ../1_RawData/${name}_HQ_R1.fq.gz -I $raw[1] -O ../1_RawData/${name}_HQ_R2.fq.gz --adapter_sequence=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT --length_required=50 -e 20 -W 5 --n_base_limit 5 -w 8 -j ../1_RawData/${name}.json -h ../1_RawData/${name}.html";
system "rm -rf ../1_RawData/${name}_HQ_R1.fq.gz ../1_RawData/${name}_HQ_R2.fq.gz";
system "md5sum $raw[0] $raw[1] > ../1_RawData/md5.txt";
system "python3 /PERSONALBIO/work/genome/g04/bin/GeneCloud/fastpQC.py ../1_RawData/${name}.json  ../1_RawData/QC";
my $pm_gzip=Parallel::ForkManager->new(2);
{
	$pm_gzip->start and next;
system "/PERSONALBIO/work/genome/g00/software/local/bin/pigz -p 8 ../2_HQData/$name.SOAP_cor_R1.fq";
system "/PERSONALBIO/work/genome/g00/software/local/bin/pigz -p 8 ../2_HQData/$name.SOAP_cor_R2.fq && wait";
system "sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/GCplot.sh ../spades/${name}.SPAresult/scaffolds.fasta ../2_HQData/$name.SOAP_cor_R1.fq.gz ../2_HQData/$name.SOAP_cor_R1.fq.gz";
system "md5sum ../2_HQData/$name.SOAP_cor_R1.fq.gz ../2_HQData/$name.SOAP_cor_R2.fq.gz > ../2_HQData/md5.txt";
	$pm_gzip->finish;
}
$pm_gzip->wait_all_children;

######################### NCBI nt db blast ##########################
mkdir '../blast';
chdir '../blast';
#system "cp ../A5/$name.a5_result.contigs.fasta ./";
mkdir 'rna';
chdir 'rna';
#system "python /PERSONALBIO/Work/Mg/Mg01/script/rRNA_run_v2.py ../$name.a5_result.contigs.fasta $name bac &";
chdir '../';
#my $pm_blast=Parallel::ForkManager->new(2);
#{
#	$pm_blast->start and next;
#system "blastn -db /PERSONALBIO/Work/Mg/Mg01/database/nt/makeblastdb/nt -query $name.a5_result.contigs.fasta -out all_blast -num_threads 16 -num_descriptions 1 -num_alignments 1 -dust no";
#system "perl /PERSONALBIO/Work/Mg/Mg02/bin/xml_blast_parser.pl all_blast all_result";
#	$pm_blast->finish;
#}
#$pm_blast->wait_all_children;
#system "awk '{if(NR<=FNR){a[\$1]=1}else if(a[\$1]==1){print}else if(a[\$1]!=1&&\$1~/Query_name/){print}}' ../A5/need_sequence.id all_result > need_seq_result";
print "Good !!!!!!!\n";
######################### Warning message ############################
chdir '../';
#fastqc message
open (OUT, ">Warning")||die "Warning file not exist";
print OUT "###### fastqc message ######\n";
print OUT "The fastQC results was in 1_RawData/fastQC directory\n";
#assembly message
#my $total_seq_num = `awk -F '\t' '{if(NR==4)print \$2}' A5/$name.a5_result.contigs.summary`;chomp($total_seq_num);
#my $total_seq_length = `awk -F '\t' '{if(NR==13)print \$2}' A5/$name.a5_result.contigs.summary`;chomp($total_seq_length);
#print OUT "###### assembly message ######\n";
#print OUT "total sequence number is: $total_seq_num\n";
#print OUT "total sequence lenght is: $total_seq_length\n";
#sequence choose
#my $need_seq_id=`less A5/need_sequence.id |awk -F '_' '{print \$2}'`;
#my $not_need_seq_id=`awk '{if(NR<=FNR){a[\$1]=1}else{if(a[\$1]!=1){print \$1}}}' A5/need_sequence.id A5/depth`;
#print OUT "###### sequence choose ######\n";
#print OUT "we choose the sequence its depth over 0.1\n";
#we choose the sequence its depth over 0.1 and length over 500bp
#my @need_lines=split "\n",$need_seq_id;
#my $num1=@need_lines;
#print OUT "the need sequence id is: scaffold_ ";
#for (my $i = 0; $i < $num1; $i++) {
#	print OUT "$need_lines[$i] ";
#}
#my @not_need_lines=split "\n",$not_need_seq_id;
#my $num2=@not_need_lines;
#print OUT "\ndo not need sequence id is: scaffold_ ";
#for (my $i = 0; $i < $num1; $i++) {
#	print OUT "$not_need_lines[$i] ";
#}
#blast results
#print OUT "\n###### blast results ######\n";
#print OUT "details was in file need_seq_result\n";
#print OUT "###### 16S rRNA results ######\n";
#print OUT "details was in directory rna in every assembly results\n";
#print OUT "all the assembly sequence \n\tno pilon !!! \n\tno pilon !!! \n\tno pilon !!!";
=head
#my $n90=`less A5/need_sequence.summary |grep 'N90 Number:' |awk '{print \$2}'`;chomp($n90);
#my $results_management=`less A5/all_result |grep -v 'plasmid' |sort -k 2 -n -r|awk '{if(NR>1&&NR<=$n90+1)print \$6}'|sort |uniq -c|sort -k 1 -n -r|awk 'BEGIN{print \"Number\"\"\t\"\"Name\"}{OFS=\"\t\"}{if(NR<4)print \$1,\$2}'`;
#print OUT "these blast results as below:\n";
#print OUT "$results_management";

去除plasmid比对结果,将序列长度由高到低排列，N90之前的序列比对结果展示，其比对的参考基因组个数，前三个最多的参考基因组序列信息记录，比对结果参考基因组个数多余N90序列个数的30%，抛出warning信息

比对上的序列长度占总序列长度的百分比，比对长度占比达到50%算正常存在的参考基因组，比对长度小于50%算作该样品无参考基因组，并抛出warning信息

最终总结信息，拼接的总序列长度大于参考基因组长度的1.5倍，抛出warning信息，序列拼接条数多余50条（根据depth筛选之后的数量）抛出warning信息

之后根据测序深度划分不同层次的depth数量，最高值，最低值，步长值，计算每个步长值内的scaffold序列数量
可查看多个项目的拼接结果较好和较差的不同结果设定哪个步长值较好，最终将结果输出到一个文件当中
=cut
#print OUT "###### Warning ######\n";
#if ($total_seq_num>=50) {
#	print OUT "total sequence number are over 50\n";
#}
#if ($total_seq_length>=6000000) {
#	print OUT "total sequence length is over 6Mb\n";
#}
#close OUT;
