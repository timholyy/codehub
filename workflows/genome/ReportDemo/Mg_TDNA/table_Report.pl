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
	system("cp -rf /PERSONALBIO/work/genome/g00/ReportDemo/Mg_TDNA/TDNA_report ./Report");
}elsif($ARGV[3] =~/^Mg/ ){
	system("cp -rf /PERSONALBIO/work/genome/g00/ReportDemo/Mg_TDNA/TDNA_report ./Report");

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
print T0 "项目类型\tTDNA插入分析\n";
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

#1_RawData
open(T2,">${outdir}/table2.txt");
print T2 "Sample\tReads Num\tTotal Bases(bp)\tN(%)\tGC(%)\tQ20(%)\tQ30(%)\n";
foreach my $x (@list) {
	open(INPUT,"1_RawData/${x}.summary");
	while (<INPUT>) {
		chomp;
		if(/^Sample/){
			next;
		}
		my @a=split(/\t/,$_);
		$hash{$x}{raw_read}=$a[1];
		$hash{$x}{raw_base}=$a[2];
		$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[2]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		print T2 "$x\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\t$a[6]\n";
	}
	close(INPUT);
}

#2_HQData
open(T3,">${outdir}/table3.txt");
print T3 "Sample\tHQ Reads\tHQ Reads(%)\tHQ Data(bp)\tHQ Data(%)\n";
foreach my $x (@list) {
	open(INPUT,"2_HQData/${x}.summary");
	while(<INPUT>){
		chomp;
		if(/^Sample/){
			next;
		}
		my @a=split(/\t/,$_);
		$hash{$x}{hq_read}=$a[1];
		$hash{$x}{hq_base}=$a[3];
		my $read_ratio=($hash{$x}{hq_read}*100)/$hash{$x}{raw_read};
		my $base_ratio=($hash{$x}{hq_base}*100)/$hash{$x}{raw_base};
		$read_ratio=~s/(\d+\.\d\d)\d+/$1/;
		$base_ratio=~s/(\d+\.\d\d)\d+/$1/;
		$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[3]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		print T3 "$x\t$a[1]\t$read_ratio\t$a[3]\t$base_ratio\n";
	}
	close(INPUT);
}

#0_Reference
open(T4,">${outdir}/table4.txt");
open(INPUT,"grep -v \"^[mSNF\t][ei ]\" 0_Reference/*.summary|");
print T4 "Type\tNum\n";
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


#TDNA
open(T5,">${outdir}/table5.txt");
print T5 "Sample\tSeq\tBreakpoint\tSuppRead\tTDNA_info\tOrientation\tFreq\n";
foreach my $x (@list) {
	open(INPUT,"TDNA/$x/5.${x}_insertion.bed");
	while(<INPUT>){
	chomp;
	my @a=split(/\t/,$_);
	if(/Breakpoint/){
		next;
		}
	print T5 "$x\t$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\n";	
	}
	close(INPUT);
}

`cp ${outdir}/table5.txt  TDNA/TDNA.result.xls`;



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

system("cp 1_RawData/QC/$list[0].qc.png  $outdir_p/qc1.png");
system("cp 1_RawData/QC/$list[0].error.png  $outdir_p/qc2.png");
system("cp 1_RawData/QC/$list[0].basecontent.png $outdir_p/qc3.png");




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



