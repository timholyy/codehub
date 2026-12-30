#!/usr/bin/perl
use strict;
use warnings;

#my $name=$ARGV[0];
open(LIST,$ARGV[0]);
my @arr;
while(<LIST>){
	chomp;
	my @a=split(/\t/,$_);
	push(@arr,$a[0]);
}

if(!(-e "report_stat") ){
	mkdir( "report_stat" );
}

open(OUTPUT,">report_stat/stat.txt");
print OUTPUT "#####RawStat\n";
print OUTPUT "Sample_Name\tPE\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate\n";

my %hash;
foreach my $x (@arr) {
	open(IN1,"${x}/1_RawData/${x}.summary");
	open(IN2,"${x}/2_HQData/${x}.summary");
	my @cleanstat;
	my @rawstat;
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
	print OUTPUT "$rawstat[0]\tPE\t@rawstat[1,2,3,4,5,6]\n";
	my $readP=($cleanstat[1]*100)/$rawstat[1];
	my $baseP=($cleanstat[2]*100)/$rawstat[2];
	$readP=~s/(\d+\.\d\d)\d+/$1/;
	$baseP=~s/(\d+\.\d\d)\d+/$1/;
	$hash{$x}{cleanread}=$cleanstat[1];
	$hash{$x}{cleanbase}=$cleanstat[2];
	$hash{$x}{readP}=$readP;
	$hash{$x}{baseP}=$baseP;
	close(IN1);
	close(IN2);
}

#HQStat
print OUTPUT "\n\n#####HQStat\n";
print OUTPUT "Sample\tHQReads\tHQReadsP\tHQData\tHQDataP\n";
foreach my $x (@arr) {
	print OUTPUT "$x\t$hash{$x}{cleanread}\t$hash{$x}{readP}\t$hash{$x}{cleanbase}\t$hash{$x}{baseP}\n";
}

#FastQC
`unzip -q  $arr[0]/1_RawData/fastQC/$arr[0]_PE400_R1_fastqc.zip -d report_stat/`;
`mv report_stat/$arr[0]_PE400_R1_fastqc/Images/per_base_quality.png report_stat/figure2-per_base_quality.png`;
`mv report_stat/$arr[0]_PE400_R1_fastqc/Images/per_base_sequence_content.png report_stat/figure3-per_base_sequence_content.png`;
`mv report_stat/$arr[0]_PE400_R1_fastqc/Images/per_sequence_gc_content.png report_stat/figure4-per_sequence_gc_content.png`;
`mv report_stat/$arr[0]_PE400_R1_fastqc/Images/per_sequence_quality.png report_stat/figure5-per_sequence_quality.png`;
`rm -rf report_stat/$arr[0]_PE400_R1_fastqc`;

#Survey
print OUTPUT "\n\n#####Survey\n";
foreach my $x (@arr) {
	open(IN3,"${x}/3_Survey/result/k17_${x}_result.xls");
	my @survey;
	while(<IN3>){
		chomp;
		if(/^Genomeye/){
			@survey=split(/\t/,$_);
		}
	}
	@survey=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@survey;
	print OUTPUT "Method\t$survey[0]\n";
	print OUTPUT "Sample\t${x}\n";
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
	print OUTPUT "\n\n";
	close(IN3);
}
`cp $arr[0]/3_Survey/result/k17_$arr[0]_knum_pois.png report_stat/figure6-Survey.png`;

#Assembly Stat
print OUTPUT "\n\n#####AssemblyStat\n";
foreach my $x (@arr) {
	print OUTPUT "\nSample: $x\n";
	open(IN4,"head -n 15 ${x}/4_Assembly/${x}.contigs.summary|");
	open(IN5,"head -n 15 ${x}/4_Assembly/${x}.scaffolds.summary|");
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
}

#Busco
print OUTPUT  "\n\nBuscoStat\n";
foreach my $x (@arr) {
	print OUTPUT "\nSample: ${x}\n";
	open(IN6,"${x}/5_FunctionalElements/1_BUSCO/run_${x}/short_summary_${x}.txt");
	my ($pC,$pS,$pD,$pF,$pM,$pN,$buscoDB,$DBpath);
	my ($countC,$countS,$countD,$countF,$countM,$countN);
	while(<IN6>){
		chomp;
		if(/^###################/){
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
			}elsif(/^# The lineage dataset is/){
				($buscoDB)=$_=~/^# The lineage dataset is:\s+(\S+)\s+/;
			}elsif(/^# To reproduce this run/){
				($DBpath)=$_=~/\-l\s+(\S+)\s+/;
				#print ">>>>>$DBpath\n";
			}else{
			}
		}
	}
	open(BUSCO,"${DBpath}/dataset.cfg");
	while(<BUSCO>){
		chomp;
		if(/^n/){
			print OUTPUT $_,"\n";
		}
	}
	print OUTPUT "\n";
	$pN="100%";
	print OUTPUT "Complete BUSCOs\t$countC\t$pC\n";
	print OUTPUT "Complete and single-copy BUSCOs\t$countS\t$pS\n";
	print OUTPUT "Complete and duplicated BUSCOs\t$countD\t$pD\n";
	print OUTPUT "Fragmented BUSCOss\t$countF\t$pF\n";
	print OUTPUT "Missing BUSCOs\t$countM\t$pM\n";
	print OUTPUT "Total BUSCO groups searched\t$countN\t$pN\n";
	close(IN3);
	close(BUSCO);
}

#ncRNA
print OUTPUT "\n\n#####ncRNA\n";
foreach my $x (@arr) {
	print OUTPUT "\nSample: ${x}\n";
	open(IN7,"cat ${x}/5_FunctionalElements/2_RNA/*summary |grep -v ^# |");
	while(my $line=<IN7>){
		chomp $line;
		$line=~s/(\d+\.\d\d\d\d)\d+/$1/g;
		print OUTPUT "$line\n";
	}
	close(IN7);
}

#final protein sumamry
print OUTPUT "\n\n######Final protein sumamry\n";
foreach my $x (@arr) {
	print OUTPUT "\nSample: ${x}\n";
	open(IN8,"${x}/5_FunctionalElements/10_Final_result/${x}.final.gff3.summary.xls");
	while(my $line=<IN8>){
		chomp $line;
		$line=~s/://;
		print OUTPUT "$line\n";
	}
	close(IN8);
}

#cazy
`cp $arr[0]/5_FunctionalElements/11_Annotation/6_CAZy/CAZy.png report_stat/figure8-Cazy.png`;
`cp $arr[0]/5_FunctionalElements/11_Annotation/2_KOG/KOG.png  report_stat/figure9-KOG.png`;
`cp $arr[0]/5_FunctionalElements/11_Annotation/5_GO/GO.png report_stat/figure10-GO.png`;
`cp $arr[0]/5_FunctionalElements/11_Annotation/3_KEGG/KEGG.png report_stat/figure12-KEGG.png`;
`cp $arr[0]/5_FunctionalElements/11_Annotation/3_KEGG/map/ko00190_*.png report_stat/`;
foreach my $x (@arr) {
	print OUTPUT "\nSample: ${x}\n";
	open(IN9,"${x}/5_FunctionalElements/11_Annotation/report/11_Annotation_report.xls");
	while(my $line=<IN9>){
		chomp $line;
		$line=~s/(\d+\.\d\d\d\d)\d+/$1/g;
		print OUTPUT "$line\n";
	}
}



