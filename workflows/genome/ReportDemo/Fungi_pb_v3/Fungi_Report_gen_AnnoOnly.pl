#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV ne 1){
    print "perl Fungi_Report_gen.pl Samplename project.txt\n";
    exit;
}


my $name=$ARGV[0];
my $project=$ARGV[1];

`cp -r /PERSONALBIO/Work/Mg/ReportDemo/Fungi/Report_wanchengtu_pb/Report .`;


#content.txt
open(OUT,">Report/table/project.txt");
open(IN,$project);
my $school="---";
my $time="---";
while(<IN>){
	chomp;
	if(/委托单位/){
		my @a=split(/\s+/,$_);
		$school=$a[1];
		
	}
	if(/日期/){
		my @a=split(/\s+/,$_);
		$time=$a[1];
	}
	print OUT "$_\n";
}

#Assembly Stat table7
open(IN4,"head -n 15 4_Assembly/${name}.contigs.summary|");
open(IN5,"head -n 15 4_Assembly/${name}.scaffolds.summary|");
open(OUT7,">Report/table/table7.txt");

print OUT7 "Param\tcontig\tscaffold\n";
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
	print OUT7 "$contig[0]\t$contig[1]\t$scaffold[1]\n";
}

close(IN4);
close(IN5);
close(OUT7);


#Busco table8
open(IN6,"5_FunctionalElements/1_BUSCO/run_${name}/short_summary_${name}.txt");
open(OUT8,">Report/table/table8.txt");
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
print OUT8 "Property\tnumber\tpercent(%)\n";
print OUT8 "Complete BUSCOs\t$countC\t$pC\n";
print OUT8 "Complete and single-copy BUSCOs\t$countS\t$pS\n";
print OUT8 "Complete and duplicated BUSCOs\t$countD\t$pD\n";
print OUT8 "Fragmented BUSCOss\t$countF\t$pF\n";
print OUT8 "Missing BUSCOs\t$countM\t$pM\n";
print OUT8 "Total BUSCO groups searched\t$countN\t$pN\n";

close(IN6);
close(OUT8);


#ncRNA table9
open(IN7,"cat 5_FunctionalElements/2_RNA/*summary |grep -v ^# |");
open(OUT9,">Report/table/table9.txt");

print OUT9 "Type\tCopy\tAvg. Length (bp)\tTotal Length (bp)\t% of Genome\n";
while(my $line=<IN7>){
	chomp $line;
	$line=~s/(\d+\.\d\d\d\d)\d+/$1/g;
	print OUT9 "$line\n";
}

close(IN7);
close(OUT9);

#final protein sumamry table10
open(IN8,"5_FunctionalElements/10_Final_result/${name}.final.gff3.summary.xls");
open(OUT10,">Report/table/table10.txt");
print OUT10 "Param\tValue\n";

my $genenum="";
while(my $line=<IN8>){
	chomp $line;
	if($line=~/Total Genes Number:/){
		($genenum)=$line=~/Total Genes Number:\t(\d+)/;
	}
	$line=~s/://;
	print OUT10 "$line\n";
}
close(IN8);
close(OUT10);

#Cazy table11
open(IN9,"6_SubSystem/1_CAZy/${name}.cazy.class.stat.xls");
open(OUT11,">Report/table/table11.txt");
print OUT11 "Type\tNumber of Genes\tPercentage(%)\n";
while(<IN9>){
	chomp;
	if(/^Class/){next;}
	my @a=split(/\t/,$_);
	my $p=100*$a[1]/$genenum;
	print OUT11 "$a[0]\t$a[1]\t$p\n";
}
close(IN9);
close(OUT11);

`cp 6_SubSystem/1_CAZy/CAZy.png Report/pictures/fig8_CAZy.png`;

#table12 CARD
`cp 6_SubSystem/2_CARD/${name}.stat.xls Report/table/table12.txt`;


#table13 DFVF 

#table14 SignalP
`head -n 9 7_SubcellularLocations/1_Signal/signalp.xls > Report/table/table14.txt`;


#table15 Secretory_Protein
`head -n 9 7_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls > Report/table/table15.txt`;


#table16 anno stat
open(OUT16,">Report/table/table16.txt");
my $nr_num=0;
my $eggnog_num=0;
my $kegg_num=0;
my $swissprot_num=0;
my $go_num=0;
my $p450_num=0;
my $tcdb_num=0;
my $pfam_num=0;
my $phi_num=0;

$nr_num=`head -n 1 8_Annotation/1_NR/blastnr_number`;
$eggnog_num=`head -n 1 8_Annotation/2_eggNOG/KOG_number`;  
$kegg_num=`head -n 1 8_Annotation/3_KEGG/KEGG_number`;   
$swissprot_num=`head -n 1 8_Annotation/4_SwissProt/sp_number`;
$go_num=`head -n 1 8_Annotation/5_GO/GO_number`;     
$p450_num=`head -n 1 8_Annotation/6_P450/p450_number`;   
$tcdb_num=`head -n 1 8_Annotation/7_TCDB/tcdb_number`;
$pfam_num=`head -n 1 8_Annotation/8_Pfam/pfam_number`;      
$phi_num=`head -n 1 8_Annotation/9_PHI/phi_number`;

chomp($nr_num);
chomp($eggnog_num);
chomp($kegg_num);
chomp($swissprot_num);
chomp($go_num);
chomp($p450_num);
chomp($tcdb_num);
chomp($pfam_num);
chomp($phi_num);

my $p_nr=100*$nr_num/$genenum;
my $p_eggnog=100*$eggnog_num/$genenum;
my $p_kegg=100*$kegg_num/$genenum;
my $p_swissprot=100*$swissprot_num/$genenum;
my $p_go=100*$go_num/$genenum;
my $p_p450=100*$p450_num/$genenum;
my $p_tcdb=100*$tcdb_num/$genenum;
my $p_pfam=100*$pfam_num/$genenum;
my $p_phi=100*$phi_num/$genenum;


print OUT16 "Database\tNo. Of Genes\t%\n";
print OUT16 "NR\t$nr_num\t$p_nr\n";
print OUT16 "EggNOg\t$eggnog_num\t$p_eggnog\n";
print OUT16 "KEGG\t$kegg_num\t$p_kegg\n";
print OUT16 "SwissProt\t$swissprot_num\t$p_swissprot\n";
print OUT16 "GO\t$go_num\t$p_go\n";
print OUT16 "P450\t$p450_num\t$p_p450\n";
print OUT16 "TCDB\t$tcdb_num\t$p_tcdb\n";
print OUT16 "Pfam\t$pfam_num\t$p_pfam\n";
print OUT16 "PHI\t$phi_num\t$p_phi\n";

close(OUT16);


#table17 
open(IN10,"8_Annotation/2_eggNOG/${name}.KOG_summary.xls");
open(OUT17,">Report/table/table17.txt");

print OUT17 "Category\tDescription\tGene number\t%\n";
while(<IN10>){
	chomp;
	if(/categories/){next;}
	my @a=split(/\t/,$_);
	my $p=$a[2]*100/$genenum;
	print OUT17 "$a[0]\t$a[1]\t$a[2]\t$p\n";
}

close(IN10);
close(OUT17);

`cp 8_Annotation/2_eggNOG/KOG.png Report/pictures/fig10_eggNOG.png`;

#KEGG

`cp 8_Annotation/3_KEGG/KEGG.png Report/pictures/fig11_KEGG.png`;
`cp 8_Annotation/3_KEGG/map/ko00190_Oxidative_phosphorylation.png Report/pictures/fig12_KEGGPathway.png`;

#GO
`cp 8_Annotation/5_GO/GO.png Report/pictures/fig13_GO.png`;

#TCDB
`cp 8_Annotation/7_TCDB/tcdb.png Report/pictures/fig14_TCDB.png`;

#PHI
`cp 8_Annotation/9_PHI/phi.png Report/pictures/fig15_PHI.png`;

#Report
chdir "Report";
system("python3 md2html.py report_pacbio_illumina_AnnoOnly.md > Report.html");
system("sed -i 's/XXXXXXXX/$school/' Report.html");
system("sed -i 's/YYYYYYYY/$time/'  Report.html");




##更换封面
my $pwd=`pwd`;
if ($pwd =~ /nj/){
	system("sed -i 's/page_bg.jpg/report_nj.png/g' *.html");
}else{
	system("sed -i 's/page_bg.jpg/report_sh.png/g' *.html");
}

