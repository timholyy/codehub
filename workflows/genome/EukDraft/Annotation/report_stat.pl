#!/usr/bin/perl
use strict;
use warnings;

my $name=$ARGV[0];

if(!(-e "report_stat") ){
	mkdir( "report_stat" );
}
open(IN1,"1_RawData/$name.summary");
open(IN2,"2_HQData/$name.summary");
open(OUTPUT,">report_stat/stat.txt");

my @rawstat;
my @cleanstat;
while (<IN1>) {
	chomp;
	if(/^Sample/){
		next;
	}
	@rawstat=split(/\t/,$_);
}
while (<IN2>) {
	chomp;
	if(/^Sample/){
		next;
	}
	@cleanstat=split(/\t/,$_);
}
$"="\t";

#RawStat
print OUTPUT "Sample_Name\tPE\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate\n";
print OUTPUT "$rawstat[0]\tPE\t@rawstat[1,2,3,4,5,6]\n";
print OUTPUT "\n\n\n";

#HQStat
my $readP=($cleanstat[1]*100)/$rawstat[1];
my $baseP=($cleanstat[2]*100)/$rawstat[2];
$readP=~s/(\d+\.\d\d)\d+/$1/;
$baseP=~s/(\d+\.\d\d)\d+/$1/;

print OUTPUT "Sample\tHQReads\tHQReadsP\tHQData\tHQDataP\n";
print OUTPUT "$cleanstat[0]\t$cleanstat[1]\t$readP\t$cleanstat[2]\t$baseP\n";
print OUTPUT "\n\n\n";

#FastQC
`unzip -q  1_RawData/fastQC/${name}_PE400_R1_fastqc.zip -d report_stat/`;
`mv report_stat/${name}_PE400_R1_fastqc/Images/per_base_quality.png report_stat/figure2-per_base_quality.png`;
`mv report_stat/${name}_PE400_R1_fastqc/Images/per_base_sequence_content.png report_stat/figure3-per_base_sequence_content.png`;
`mv report_stat/${name}_PE400_R1_fastqc/Images/per_sequence_gc_content.png report_stat/figure4-per_sequence_gc_content.png`;
`mv report_stat/${name}_PE400_R1_fastqc/Images/per_sequence_quality.png report_stat/figure5-per_sequence_quality.png`;
`rm -rf report_stat/${name}_PE400_R1_fastqc`;

#Survey
open(IN3,"3_Survey/result/k17_${name}_result.xls");
my @survey;
while(<IN3>){
	chomp;
	if(/^Genomeye/){
		@survey=split(/\t/,$_);
	}
}
@survey=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@survey;
print OUTPUT "Method\t$survey[0]\n";
print OUTPUT "K-mer\t$survey[1]\n";
print OUTPUT "K-mer individual number\t$survey[2]\n";
print OUTPUT "Depth\t$survey[3]\n";
print OUTPUT "Genome size\t$survey[4]\n";
print OUTPUT "Revised genome size\t$survey[5]\n";
print OUTPUT "Heterozygous rate\t$survey[6]\n";
print OUTPUT "Repeat\t$survey[7]\n";
print OUTPUT "Probability having the same kmer\t$survey[8]\n";
print OUTPUT "Accuracy rate\t$survey[9]\n";
print OUTPUT "Used bases\t$survey[10]\n";
print OUTPUT "X\t$survey[11]\n";
print OUTPUT "\n\n\n";
`cp 3_Survey/result/k17_${name}_knum_pois.png report_stat/figure6-Survey.png`;

#Assembly Stat
open(IN4,"head -n 15 4_Assembly/${name}.contigs.summary|");
open(IN5,"head -n 15 4_Assembly/${name}.scaffolds.summary|");

while(my $contig_line=<IN4>){
	my $scaffold_line=<IN5>;
	chomp $contig_line;
	chomp $scaffold_line;
	my @contig=split(/\t/,$contig_line);
	my @scaffold=split(/\t/,$scaffold_line);
	if($scaffold_line=~/N rate/){
		my $tmp=$scaffold[1]*1000;
		$tmp=~s/(\d+\.\d\d\d)\d+/$1/;
		$scaffold[1]=$tmp/1000;
	}
	print OUTPUT "$contig[0]\t$contig[1]\t$scaffold[1]\n";
}
print OUTPUT "\n\n\n";

#Busco
open(IN6,"5_FunctionalElements/1_BUSCO/run_${name}/short_summary_${name}.txt");

my ($pC,$pS,$pD,$pF,$pM,$pN);
my ($countC,$countS,$countD,$countF,$countM,$countN);
while(<IN6>){
	chomp;
	if(/^#/){
		next;
	}else{
		if(/^\tC:/){
			($pC,$pS,$pD,$pF,$pM)=$_=~/C:(\d+\.\d+%)\[S:(\d+\.\d+%),D:(\d+\.\d+%)\],F:(\d+\.\d+%),M:(\d+\.\d+%),n:\d+/;		
		}elsif(/Complete BUSCOs/){
			($countC)=$_=~/^\t(\d+)/;
		}elsif(/Complete and single-copy BUSCOs/){
			($countS)=$_=~/^\t(\d+)/;
		}elsif(/Complete and duplicated BUSCOs/){
			($countD)=$_=~/^\t(\d+)/;
		}elsif(/Fragmented BUSCOs/){
			($countF)=$_=~/^\t(\d+)/;
		}elsif(/Missing BUSCOs/){
			($countM)=$_=~/^\t(\d+)/;
		}elsif(/Total BUSCO groups searched/){
			($countN)=$_=~/^\t(\d+)/;
		}else{
		}
	}
}
$pN="100%";
print OUTPUT "Complete BUSCOs\t$countC\t$pC\n";
print OUTPUT "Complete and single-copy BUSCOs\t$countS\t$pS\n";
print OUTPUT "Complete and duplicated BUSCOs\t$countD\t$pD\n";
print OUTPUT "Fragmented BUSCOss\t$countF\t$pF\n";
print OUTPUT "Missing BUSCOs\t$countM\t$pM\n";
print OUTPUT "Total BUSCO groups searched\t$countN\t$pN\n";
print OUTPUT "\n\n\n";

#ncRNA
open(IN7,"cat 5_FunctionalElements/2_RNA/*summary |grep -v ^# |");
while(my $line=<IN7>){
	chomp $line;
	$line=~s/(\d+\.\d\d\d\d)\d+/$1/g;
	print OUTPUT "$line\n";
}
print OUTPUT "\n\n\n";

#final protein sumamry
open(IN8,"5_FunctionalElements/10_Final_result/${name}.final.gff3.summary.xls");
while(my $line=<IN8>){
	chomp $line;
	$line=~s/://;
	print OUTPUT "$line\n";
}
print OUTPUT "\n\n\n";

#cazy
`cp 5_FunctionalElements/11_Annotation/6_CAZy/CAZy.png report_stat/figure8-Cazy.png`;
`cp 5_FunctionalElements/11_Annotation/2_KOG/KOG.png  report_stat/figure9-KOG.png`;
`cp 5_FunctionalElements/11_Annotation/5_GO/GO.png report_stat/figure10-GO.png`;
`cp 5_FunctionalElements/11_Annotation/3_KEGG/KEGG.png report_stat/figure12-KEGG.png`;
`cp 5_FunctionalElements/11_Annotation/3_KEGG/map/ko00190_*.png report_stat/`;

open(IN9,"5_FunctionalElements/11_Annotation/report/11_Annotation_report.xls");
while(my $line=<IN9>){
	chomp $line;
	$line=~s/(\d+\.\d\d\d\d)\d+/$1/g;
	print OUTPUT "$line\n";
}

