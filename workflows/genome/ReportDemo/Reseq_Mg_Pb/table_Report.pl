if($#ARGV !=3){
	print "perl table_Mg.pl list shanghaijiaoda Mg  MgPL \n";
	exit;
}

#read sample list
open(IN,$ARGV[0]);
my @list;
my %hash;
while(<IN>){
	chomp;
	my @a=split(/\t/,$_);
	push(@list,$a[0]);
}
close(IN);
@list=sort @list;
#copy report dir

if ($ARGV[3] =~/^G/ ){
	system("cp -rf /PERSONALBIO/Work/Genome/G04/work/shenl/bin/Reseq/Report_G ./Report");
}elsif($ARGV[3] =~/^Mg/ ){
	system("cp -rf //PERSONALBIO/work/genome/g00/ReportDemo/Reseq_Mg_Pb/Report_Mg_Pb ./Report");

}else{
	die "unknown project type [MgPL/GPL]\n";
}


#check
my $outdir="Report/table";
mkdir $outdir unless -e $outdir;


#Generate Table

#project.txt
open(T0,">${outdir}/project.txt");

$pwd=`pwd`;
chomp($pwd);
my @dir=split(/\//,$pwd);

my $p1=$ARGV[2];  #project id
my $p2=$ARGV[3];  #order id
my $samplecount=$#list+1;

my ($sec,$min,$hour,$mday,$mon,$year,$wday,$yday,$isdst) = localtime();
my $year2=1900+$year;
my $mon2=1+$mon;

print T0 "项目编号\t$p1\n";
print T0 "开题单号\t$p2\n";
print T0 "项目类型\t重测序分析\n";
print T0 "样本数目\t$samplecount\n";
print T0 "测序平台\tIllumina NovaSeq\n";
print T0 "完成日期\t$year2年$mon2月$mday日\n";

if ($ARGV[4] eq "euk" ){
	print T0 "技术支持\t021-80118168-8615，genome_support\@personalbio.cn\n";
}else{
	print T0 "技术支持\t021-80118168-8617，microsupport\@personalbio.cn\n";
}
#Table1
open(T1,">${outdir}/table1.txt");
print T1 "Sample\tInsert Size\tSequencing Platform\tSequencing Mode\n";
foreach my $x (@list) {
	print T1 "$x\t400\tIllumina NovaSeq\tPaired-end, 2x150bp\n";
}



#0_Reference
open(T4,">${outdir}/table4.txt");
open(INPUT,"cat 1_RawData/*summary|head -15 |tail -14|");
print T4 "Type\tREF\n";
while (<INPUT>) {
	chomp;
	if(/^\s+/){
		next;
	}
	$_=~s/://;
	my @a=split(/\t/,$_);
	$a[1]=sprintf("%.2f",$a[1]) if($a[1]=~/\./);
	$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
	if ($a[0]=~/^GC/ && $a[1]!~/\%$/){
#		$a[1]*=100;
		$a[1]*=1;
		$a[1].="%";
	}
	print T4 "$a[0]\t$a[1]\n";
}
close(INPUT);
=pod
#3_Mapping mapping_info
open(T5,">${outdir}/table5.txt");
print T5 "Sample\tTotal reads\tMapped reads\tMapping rate\tDup.nums\tDup.rate\n";
foreach my $x (@list) {
	
	open(INPUT,"3_Mapping/realign/${x}.mapping_info");
	my ($mapped,$mapped_ratio,$dup,$total,$dup_ratio);
	while (<INPUT>) {
		chomp;		
		if(/total/){
			($total)=$_=~/(\d+) \+ [0-9]+ in total/; #186391898 + 0 in total
			$dup_ratio=$total;
			$total=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		}elsif(/duplicates/){
			($dup)=$_=~/(\d+) \+ \d+ duplicates/;
			$dup_ratio="($dup*100)/".$dup_ratio;
			print "calculate dup rate for $x : $dup_ratio\n";
			$dup_ratio=eval($dup_ratio);
			$dup=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		}elsif(/mapped \(/){
			($mapped,$mapped_ratio)=$_=~/(\d+) \+ \d+ mapped \((\d+\.\d+)% : /;
			$mapped=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		}else{
			next;
		}
	}
	#my $dup_ratio=($dup*100)/$total;
	$dup_ratio=~s/(\d+\.\d\d)\d+/$1/;
	print T5 "$x\t$total\t$mapped\t$mapped_ratio\t$dup\t$dup_ratio\n";
	close(INPUT);
}
=cut

#3_Mapping Depth
#system("cp 3_Mapping/Mapping.stat.xls  ${outdir}/table5.txt");

#3_Mapping Depth
open(T5,">${outdir}/table5.txt");
print T5 "Sample\tTotal reads\tMapped reads\tMapping rate\tDup.nums\tDup.rate\n";
open(INPUT,"3_Mapping/Mapping.stat.xls");
while (<INPUT>) {
	chomp;
	if(/^Sample/){
		next;
	}
	my @a=split(/\t/,$_);
	$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
	$a[2]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
	$a[4]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
	print T5 "$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\n";
}
close(INPUT);

system("cp 3_Mapping/Depth.stat.xls  ${outdir}/table6.txt");  

#open(T6,">${outdir}/table6.txt");
#print T6 "Sample\tAvg.Depth(X)\tCoverage>=1(%)\tCoverage>=4(%)\tCoverage>=10(%)\tCoverage>=20(%)\n";
#foreach my $x (@list) {
#	open(INPUT,"3_Mapping/plot/$x/${x}.depth_info") or die "3_Mapping/plot/$x/${x}.depth_info ".$!;
#	my ($ave_dep,$cov1,$cov4,$cov10,$cov20);
#	while(<INPUT>){
#		chomp;
#		my @a=split(/\t/,$_);
#		if(/Average_sequencing_depth/){
#			$ave_dep=$a[1];
#		}elsif(/Coverage:/){
#			$cov1=$a[1];
#		}elsif(/Coverage_at_least_4X:/){
#			$cov4=$a[1];
#		}elsif(/Coverage_at_least_10X:/){
#			$cov10=$a[1];
#		}elsif(/Coverage_at_least_20X:/){
#			$cov20=$a[1];
#		}else{
#		}
#	}
#	print T6 "$x\t$ave_dep\t$cov1\t$cov4\t$cov10\t$cov20\n";
#	close(INPUT);
#}

my @snpList=map{chomp $_;$_}(`cat map`);
#4_Variants  SNP
open(T7,">${outdir}/table7.txt");
print T7 "Sample\tHeter\tHomo\tTs\tTv\n";
foreach my $x (@snpList) {
	open(INPUT,"tail -n 1 4_Variants/stat/Table7_SNP_stat|");
	my $snp_stat=<INPUT>;
	chomp($snp_stat);
	my @array_snpstat=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/;$_}split(/\t/,$snp_stat);
	print T7 "${x}\t$array_snpstat[2]\t$array_snpstat[3]\t$array_snpstat[4]\t$array_snpstat[5]\n";
	close(INPUT);
}

#5_Annotation SNP
open(T8,">${outdir}/table8-1.txt");
my $file_list1; 
my $header1="Type";
foreach my $x (@snpList) {
	$file_list1.=" 5_Annotation/Total.snp.stat.xls";
	$header1=$header1."\t".$x;
}
my $cut_snp_f="1,".join(",",map{3*$_-1}1..@list);

print T8 "$header1\n";
open(IN,"paste $file_list1 | tail -n +1 | cut -f $cut_snp_f |");
while(<IN>){
	chomp;
	my @list=split "\t",$_;
	my @list2=map{$_=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/;$_}@list[1..$#list];
	print T8 join("\t",$list[0],@list2),"\n";
}
close(IN);

open(T8_2,">${outdir}/table8-2.txt");
open(IN,"cat 5_Annotation/All.snp.exonic_variant |cut -f 1-8 |head -20|");
print T8_2 "mutation_type\tgene\tchrom\tpos\tref\talt\tformat\n";
while(<IN>){
	chomp;
	my @array_list=split "\t",$_;
	if(/GeneID/ || /mutation_type/){
		next;
	}else{
		print T8_2 "$array_list[0]\t$array_list[1]\t$array_list[2]\t$array_list[3]\t$array_list[4]\t$array_list[5]\t$array_list[6]\n";
	}
}
close(IN);


#7_SV
system("cat 6_SV/SV.stat.txt  |sed '1iType\tNUM' > ${outdir}/table13.txt");



#picture collect
my $outdir_p="Report/pictures";
if( !(-e $outdir_p) ){
	mkdir $outdir_p;
}

#system("cd 1_RawData/fastQC/ && unzip   $list[0]_PE400_R1_fastqc.zip ");
#system("cp 1_RawData/fastQC/$list[0]_PE400_R1_fastqc/Images/per_base_quality.png $outdir_p/qc1.png");
#system("cp 1_RawData/fastQC/$list[0]_PE400_R1_fastqc/Images/per_base_sequence_content.png $outdir_p/qc2.png");
#system("cp 1_RawData/fastQC/$list[0]_PE400_R1_fastqc/Images/per_sequence_gc_content.png $outdir_p/qc3.png");
#system("cp 1_RawData/fastQC/$list[0]_PE400_R1_fastqc/Images/per_sequence_quality.png $outdir_p/qc4.png");

#system("rm -r 1_RawData/fastQC/$list[0]_PE400_R1_fastqc");


system("cp 3_Mapping/$list[0]/DepthPlot.png $outdir_p/fig5_dep_cov.png");
system("cp 3_Mapping/$list[0]_Depth.png $outdir_p/fig6_depth.png");
system("cp 4_Variants/stat/Marker_Density.Trait1_Trait0.jpg $outdir_p/fig7_distribution.png");
system("cp 4_Variants/stat/$snpList[0].position_pref_SNP.png $outdir_p/fig9_position_pref_SNP.png");
system("cp 4_Variants/stat/SNP_frequency_$snpList[0].png $outdir_p/fig10_freq_SNP.png");

print("cp 3_Mapping/plot/$list[0]/DepthPlot.png $outdir_p/fig5_dep_cov.png\n");
print("cp 3_Mapping/plot/$list[0]/$list[0]_Depth.png $outdir_p/fig6_depth.png\n");
print("cp 4_SNP/$snpList[0]/stat/Marker_Density.Trait1_Trait0.jpg $outdir_p/fig7_distribution.png\n");
print("cp 4_SNP/$snpList[0]/$snpList[0].p3.html $outdir_p/fig8_snp_annovar.html\n");
print("cp 4_SNP/$snpList[0]/stat/$snpList[0].position_pref_SNP.png $outdir_p/fig9_position_pref_SNP.png\n");
print("cp 4_SNP/$snpList[0]/stat/SNP_frequency_$snpList[0].png $outdir_p/fig10_freq_SNP.png\n");
#print("cp 4_SNP/$snpList[0]/$snpList[0].p2.html $outdir_p/snp_summary.html\n");
print("cp 4_SNP/$snpList[0]/GO.png $outdir_p/fig11_GO_SNP.png\n");
print("cp 4_SNP/$snpList[0]/KEGG.png $outdir_p/fig12_KEGG_SNP.png\n");

print("cp 5_INDEL/$snpList[0]/stat//Indel_Length_$snpList[0].png $outdir_p/fig13_Length_InDels.png\n");
#print("cp 5_INDEL/$snpList[0]/$snpList[0].p4.html $outdir_p/indel_summary.html\n");
print("cp 5_INDEL/$snpList[0]/$snpList[0].p3.html $outdir_p/fig14_indel_annovar.html\n");
print("cp 5_INDEL/$snpList[0]/GO.png $outdir_p/fig15_GO_INDEL.png\n");
print("cp 5_INDEL/$snpList[0]/KEGG.png $outdir_p/fig16_KEGG_INDEL.png\n");

print("cp 7_SV/$list[0].sv.length_distribution.png $outdir_p/fig17_SV_Length.png\n");
print("cp 8_Circos/$list[0]/circos.png $outdir_p/fig18_circos.png\n");


#generate & modify html
my $orgnization=$ARGV[1];
chdir "Report";
system("python3 md2html.py report.md $orgnization > report.html");
#system("sed -i 's/XXXXXXXX/$orgnization/' report.html");
#system("sed -i 's/YYYYYYYY/$year2年$mon2月$mday日/' report.html");

#替换报告封面
if ($p1 =~ /nj/){
	system("sed -i 's/page_bg.jpg/report_nj.png/g' *.html");
}else{
	system("sed -i 's/page_bg.jpg/report_sh.png/g' *.html");
}



