#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV ne 1){
    print "perl Fungi_Report_gen.pl Samplename project.txt\n";
    exit;
}


my $name=$ARGV[0];
my $project=$ARGV[1];

`cp -r /PERSONALBIO/work/genome/g00/ReportDemo/Fungi_ONT_v3/Report .`;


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

#table1
open(OUT1,">Report/table/table1.txt");

print OUT1 "Sample\tInsert Size\tSequencing platform\tSequencing Mode\n";
print OUT1 "$name\t400\tIllumina NovaSeq\tPaired-end, 2x150bp\n";
print OUT1 "$name\t--\tONT\tStandard\n";

close(OUT1);

#table2,table3
open(IN1,"1_RawData/$name.summary");
open(IN2,"2_HQData/$name.summary");
open(OUT2,">Report/table/table2.txt");
open(OUT3,">Report/table/table3.txt");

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



##HQStat table3
my $readP=($cleanstat[1]*100)/$rawstat[1];
my $baseP=($cleanstat[2]*100)/$rawstat[2];
$readP=~s/(\d+\.\d\d)\d+/$1/;
$baseP=~s/(\d+\.\d\d)\d+/$1/;

@rawstat=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}@rawstat;
@cleanstat=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}@cleanstat;

##RawStat table2
print OUT2 "Sample_Name\tPE\tRead_Num\tTotal_base\tN_rate\tGC_Content\tQ20_rate\tQ30_rate\n";
print OUT2 "${name}\tPE\t@rawstat[1,2,3,4,5,6]\n";


print OUT3 "Sample\tHQReads\tHQReadsP\tHQData\tHQDataP\n";
print OUT3 "${name}\t$cleanstat[1]\t$readP\t$cleanstat[2]\t$baseP\n";

close(IN1);
close(IN2);
close(OUT2);
close(OUT3);

##FastQC
#`unzip -q  1_RawData/fastQC/${name}_PE400_R1_fastqc.zip -d ./tmp_fastQC`;
#`mv tmp_fastQC/${name}*_PE400_R1_fastqc/Images/per_base_quality.png Report/pictures/qc1.png`;
#`mv tmp_fastQC/${name}_PE400_R1_fastqc/Images/per_base_sequence_content.png Report/pictures/qc2.png`;
#`mv tmp_fastQC/${name}_PE400_R1_fastqc/Images/per_sequence_gc_content.png Report/pictures/qc3.png`;
#`mv tmp_fastQC/${name}_PE400_R1_fastqc/Images/per_sequence_quality.png Report/pictures/qc4.png`;
#`rm -rf tmp_fastQC`;

###fastp
`cp 1_RawData/QC/${name}.qc.png Report/pictures/qc1.png`;
`cp 1_RawData/QC/${name}.error.png Report/pictures/qc2.png`;
`cp 1_RawData/QC/${name}.basecontent.png Report/pictures/qc3.png`;

#table4  nanopore summary
#`sed '1cParam\tValue' nanopore/nanopore.summary > Report/table/table4.txt `;
`cp nanopore/reads_length.png Report/pictures/fig5_reads_length.png`;
open(IN11,"head -n 15 nanopore/${name}.summary|tail -n 14 |");
open(OUT18,">Report/table/table4.txt");
print OUT18 "Param\tValue\n";
while(my $line=<IN11>) {
	chomp $line;
	my @a=split(/\t/,$line);
	$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $a[1]!~/\D/;
	$a[1]=sprintf("%.4f",$a[1]) if($a[1]=~/\./);  
	print OUT18 "$a[0]\t$a[1]\n";
}
close(IN11);
close(OUT18);
=pod
#table6 Survey
open(IN3,"3_Survey/Result_summary.xls");
open(OUT6,">Report/table/table6.txt");
my (@perl_knum,@perl_ksp,@gce1H,@gce1,@Genomeye);
while(<IN3>){
        chomp;
        if(/^perl_knum/){
                @perl_knum=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}split(/\t/,$_);
        }elsif(/^perl_ksp/){
                @perl_ksp=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}split(/\t/,$_);
        }elsif(/^gce1.0.0_H/){
                @gce1H=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}split(/\t/,$_);
        }elsif(/^gce1.0.0/){
                @gce1=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}split(/\t/,$_);
        }elsif(/^Genomeye/){
                @Genomeye=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $_!~/\D/;$_}split(/\t/,$_);
        }else{
        }
}
@perl_knum=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@perl_knum;
@perl_ksp=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@perl_ksp;
@gce1H=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@gce1H;
@gce1=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@gce1;
@Genomeye=map{$_=~s/(\d+\.\d\d\d\d)\d+/$1/g;$_;}@Genomeye;
print OUT6 "Method\t$perl_knum[0]\t$perl_ksp[0]\t$gce1H[0]\t$gce1[0]\t$Genomeye[0]\n";
print OUT6 "K-mer\t$perl_knum[1]\t$perl_ksp[1]\t$gce1H[1]\t$gce1[1]\t$Genomeye[1]\n";
print OUT6 "K-mer individual number\t$perl_knum[2]\t$perl_ksp[2]\t$gce1H[2]\t$gce1[2]\t$Genomeye[2]\n";
print OUT6 "Depth\t$perl_knum[3]\t$perl_ksp[3]\t$gce1H[3]\t$gce1[3]\t$Genomeye[3]\n";
print OUT6 "Genome size\t$perl_knum[4]\t$perl_ksp[4]\t$gce1H[4]\t$gce1[4]\t$Genomeye[4]\n";
print OUT6 "Revised genome size\t$perl_knum[5]\t$perl_ksp[5]\t$gce1H[5]\t$gce1[5]\t$Genomeye[5]\n";
print OUT6 "Heterozygous rate\t$perl_knum[6]\t$perl_ksp[6]\t$gce1H[6]\t$gce1[6]\t$Genomeye[6]\n";
print OUT6 "Repeat\t$perl_knum[7]\t$perl_ksp[7]\t$gce1H[7]\t$gce1[7]\t$Genomeye[7]\n";
print OUT6 "Probability having the same kmer\t$perl_knum[8]\t$perl_ksp[8]\t$gce1H[8]\t$gce1[8]\t$Genomeye[8]\n";
print OUT6 "Accuracy rate\t$perl_knum[9]\t$perl_ksp[9]\t$gce1H[9]\t$gce1[9]\t$Genomeye[9]\n";
print OUT6 "Used bases\t$perl_knum[10]\t$perl_ksp[10]\t$gce1H[10]\t$gce1[10]\t$Genomeye[10]\n";
print OUT6 "X\t$perl_knum[11]\t$perl_ksp[11]\t$gce1H[11]\t$gce1[11]\t$Genomeye[11]\n";
`sed -i 's/\t\t/\t/g' ./Report/table/table6.txt`;
`cp 3_Survey/result/k17_1_knum_pois.png Report/pictures/fig7_Survey.png`;
=cut

open(IN3,"3_Survey/kmer_summary.xls ");
open(OUT6,">Report/table/table6.txt");

print OUT6 "property\tValue\n";
while(<IN3>){
	chomp;
	if(/^property/){next;}
	my @a=split(/\t/,$_);
	print OUT6 "$a[0]\t$a[1]\n";
}
close(IN3);
close(OUT6);

`cp 3_Survey/plot.png Report/pictures/fig_Survey.png`;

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
        $contig[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $contig[1]!~/\D/;
        $scaffold[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $scaffold[1]!~/\D/;
        $contig[1]=sprintf("%.4f",$contig[1]) if($contig[1]=~/\./ && $contig[1]!~/fna/);
        $scaffold[1]=sprintf("%.4f",$scaffold[1]) if($scaffold[1]=~/\./ && $scaffold[1]!~/fna/);
		print OUT7 "$contig[0]\t$contig[1]\t$scaffold[1]\n";
}

close(IN4);
close(IN5);
close(OUT7);


#Busco table8
`cp 5_FunctionalElements/1_BUSCO/run_${name}/run*/short_summary.txt 5_FunctionalElements/1_BUSCO/run_${name}/`;
open(IN6,"5_FunctionalElements/1_BUSCO/run_${name}/short_summary.txt");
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
                        $countC=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countC!~/\D/;
                }elsif(/Complete and single-copy BUSCOs/){
                        ($countS)=$_=~/^\t(\d+)/;
                        $countS=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countS!~/\D/;
                }elsif(/Complete and duplicated BUSCOs/){
                        ($countD)=$_=~/^\t(\d+)/;
                        $countD=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countD!~/\D/;
                }elsif(/Fragmented BUSCOs/){
                        ($countF)=$_=~/^\t(\d+)/;
                        $countF=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countF!~/\D/;
                }elsif(/Missing BUSCOs/){
                        ($countM)=$_=~/^\t(\d+)/;
                        $countM=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countM!~/\D/;
                }elsif(/Total BUSCO groups searched/){
                        ($countN)=$_=~/^\t(\d+)/;
                        $countN=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g if $countN!~/\D/;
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
        my @lines=map{
                        if ($_=~/[^\d\.]/){

                        }elsif($_=~/\./){
                                my ($n,$m)=$_=~/(\d+)\.(\d+)$/;
                                $n=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
                                $_="$n.$m";
                        }else{
                                $_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
                        }
                        $_
                }split("\t",$line);
        print OUT9 join("\t",@lines),"\n";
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
        $line=~s/\s+$//;
        my @lines=map{
                        if ($_=~/[^\d\.]/){

                        }elsif($_=~/\./){
                                my ($n,$m)=$_=~/(\d+)\.(\d+)$/;
                                $n=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
                                $_="$n.$m";
                        }else{
                                $_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
                        }
                        $_
                }split("\t",$line);

        print OUT10 join("\t",@lines),"\n";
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
	$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
    $p=sprintf("%.4f",$p) if($p=~/\./);
	print OUT11 "$a[0]\t$a[1]\t$p\n";
}
close(IN9);
close(OUT11);

`cp 6_SubSystem/1_CAZy/CAZy.png Report/pictures/fig_CAZy.png`;

#table12 CARD
`cat  6_SubSystem/2_CARD/${name}.stat.xls| sed "s/\t\t/\t0\t/g" > Report/table/table12.txt`;


#table13 DFVF 

#table14 SignalP
`head -n 9 7_SubcellularLocations/1_Signal/signalp.xls > Report/table/table14.txt`;


#table15 Secretory_Protein
`head -n 9 7_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls > Report/table/table15.txt`;



#5_antiSMASH
`cat   7_SubcellularLocations/5_antiSMASH/antismash.xls  |cut -f 2-7|head -11 > Report/table/table_antismash.txt`;


#6_T3SS
`head -n 5 7_SubcellularLocations/6_T3SS/T3SS.txt |cut -f 1,3,4,5,6 > Report/table/table_t3ss.txt`;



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
my $merops_num=0;

$nr_num=`head -n 1 8_Annotation/1_NR/blastnr_number`;
$eggnog_num=`head -n 1 8_Annotation/2_eggNOG/KOG_number`;  
$kegg_num=`head -n 1 8_Annotation/3_KEGG/KEGG_number`;   
$swissprot_num=`head -n 1 8_Annotation/4_SwissProt/sp_number`;
$go_num=`head -n 1 8_Annotation/5_GO/GO_number`;     
$p450_num=`head -n 1 8_Annotation/6_P450/p450_number`;   
$tcdb_num=`head -n 1 8_Annotation/7_TCDB/tcdb_number`;
$pfam_num=`head -n 1 8_Annotation/8_Pfam/pfam_number`;      
$phi_num=`head -n 1 8_Annotation/9_PHI/phi_number`;
$merops_num=`head -n 1 8_Annotation/10_MEROPS/MEROPS_number`;

chomp($nr_num);
chomp($eggnog_num);
chomp($kegg_num);
chomp($swissprot_num);
chomp($go_num);
chomp($p450_num);
chomp($tcdb_num);
chomp($pfam_num);
chomp($phi_num);
chomp($merops_num);

my $p_nr=100*$nr_num/$genenum;
my $p_eggnog=100*$eggnog_num/$genenum;
my $p_kegg=100*$kegg_num/$genenum;
my $p_swissprot=100*$swissprot_num/$genenum;
my $p_go=100*$go_num/$genenum;
my $p_p450=100*$p450_num/$genenum;
my $p_tcdb=100*$tcdb_num/$genenum;
my $p_pfam=100*$pfam_num/$genenum;
my $p_phi=100*$phi_num/$genenum;
my $p_merops=100*$merops_num/$genenum;

$p_nr=sprintf("%.4f",$p_nr) if($p_nr=~/\./);
$p_eggnog=sprintf("%.4f",$p_eggnog) if($p_eggnog=~/\./);
$p_kegg=sprintf("%.4f",$p_kegg) if($p_kegg=~/\./);
$p_swissprot=sprintf("%.4f",$p_swissprot) if($p_swissprot=~/\./);
$p_go=sprintf("%.4f",$p_go) if($p_go=~/\./);
$p_p450=sprintf("%.4f",$p_p450) if($p_p450=~/\./);
$p_tcdb=sprintf("%.4f",$p_tcdb) if($p_tcdb=~/\./);
$p_pfam=sprintf("%.4f",$p_pfam) if($p_pfam=~/\./);
$p_phi=sprintf("%.4f",$p_phi) if($p_phi=~/\./);


$p_merops=sprintf("%.4f",$p_merops) if($p_merops=~/\./);


$nr_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$eggnog_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$kegg_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$swissprot_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$go_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$p450_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$tcdb_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$pfam_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$phi_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
$merops_num=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;


print OUT16 "Database\tNo. Of Genes\t%\n";
print OUT16 "NR\t$nr_num\t$p_nr\n";
print OUT16 "EggNOG\t$eggnog_num\t$p_eggnog\n";
print OUT16 "KEGG\t$kegg_num\t$p_kegg\n";
print OUT16 "SwissProt\t$swissprot_num\t$p_swissprot\n";
print OUT16 "GO\t$go_num\t$p_go\n";
print OUT16 "P450\t$p450_num\t$p_p450\n";
print OUT16 "TCDB\t$tcdb_num\t$p_tcdb\n";
print OUT16 "Pfam\t$pfam_num\t$p_pfam\n";
print OUT16 "PHI\t$phi_num\t$p_phi\n";
print OUT16 "MEROPS\t$merops_num\t$p_merops\n";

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
	$a[2]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
    $p=sprintf("%.4f",$p) if($p=~/\./);
	print OUT17 "$a[0]\t$a[1]\t$a[2]\t$p\n";
}

close(IN10);
close(OUT17);

`cp 8_Annotation/2_eggNOG/KOG.png Report/pictures/fig10_eggNOG.png`;
`cp -rf 5_FunctionalElements/10_Final_result/*final.genelength.png Report/pictures/fig_genelength.png`;

#NR
`cp 8_Annotation/1_NR/nr.species.png Report/pictures/fig_NR.png`;
`cp ./*summary.png Report/pictures/fig_genesummary.png`;

#KEGG

`cp 8_Annotation/3_KEGG/KEGG.png Report/pictures/fig11_KEGG.png`;
`cp 8_Annotation/3_KEGG/map/ko00190_Oxidative_phosphorylation.png Report/pictures/fig12_KEGGPathway.png`;

#GO
`cp 8_Annotation/5_GO/GO.png Report/pictures/fig13_GO.png`;


#TCDB
`cp -rf 8_Annotation/7_TCDB/tcdb.png Report/pictures/fig_TCDB.png`;

#TCDB
`cp -rf 8_Annotation/7_TCDB/tcdb.subclass.png Report/pictures/fig_TCDB.subclass.png`;

#PHI
`cp 8_Annotation/9_PHI/phi.png Report/pictures/fig15_PHI.png`;

#circos
`cp 9_Circos/circos.png Report/pictures/fig-circos.png`;


#Report
chdir "Report";
system("python3 md2html.py report_nanopore_illumina.md > Report.html");
system("sed -i 's/XXXXXXXX/$school/' Report.html");
system("sed -i 's/YYYYYYYY/$time/'  Report.html");

##更换封面
my $pwd=`pwd`;
if ($pwd =~ /nj/){
	system("sed -i 's/page_bg.jpg/report_nj.png/g' *.html");
}else{
	system("sed -i 's/page_bg.jpg/report_sh.png/g' *.html");
}
