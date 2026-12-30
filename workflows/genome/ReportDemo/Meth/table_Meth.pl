

system("cp -rf /PERSONALBIO/work/genome/g00/Script_project/Methylation/src/Report_v2 Report ");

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
#check
my $outdir="Report/table";
mkdir $outdir unless -e $outdir;

#table1
open(T1,">${outdir}/tab1.txt");
print T1 "Type\tNumber\tPercent\n";

open(INPUT,"table/table1");
	while (<INPUT>) {
		chomp;
		if(/^Type/){
			next;
		}
		my @a=split(/\t/,$_);
		$a[1]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		print T1 "$a[0]\t$a[1]\t$a[2]\n";
	}
close(INPUT);

#table2
open(T2,">${outdir}/tab2.txt");
print T2 "motifString\tcenterPos\tmodificationType\tfraction\tnGenome\tmeanCoverage\tobjectiveScore\n";

open(INPUT,"table/table2");
	while (<INPUT>) {
		chomp;
		if(/^motifString/){
			next;
		}
		my @a=split(/\t/,$_);
		$a[4]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[5]=~s/(\d+\.\d\d)\d+/$1/;
		$a[6]=~s/(\d+\.\d\d)\d+/$1/;
		$a[5]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[6]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		print T2 "$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\t$a[6]\n";
	}
close(INPUT);

#table3
open(T3,">${outdir}/tab3.txt");
print T3 "m4C in genome\tm4C in GR\tm6A in genome\tm6A in GR\tmodified base in genome\tmodified base in GR\n";
open(INPUT,"table/table3");
	while(<INPUT>){
		chomp;
		if(/^m4C/){
			next;
		}
		my @a=split(/\t/,$_);

	#	$read_ratio=~s/(\d+\.\d\d)\d+/$1/;
	#	$base_ratio=~s/(\d+\.\d\d)\d+/$1/;
		$a[0]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[2]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		$a[4]=~s/(?<=\d)(?=(\d{3})+(\.|$))/,/g;
		print T3 "$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\n";
	}
close(INPUT);

#table4
open(T4,">${outdir}/tab4.txt");
open(INPUT,"head -100 table/t6.txt |");
print T4 "Pos\tMod\tInfo\tGene\tNR_HIT\tNR_DES\tENOG_number\tCOG_categories\tCOG_function\tGO\t     KEGG\tSWISSID\tSWISS_Description\tPfam\tPHI_HIT\tPHI_DES\tTCDB\tTCDB_description\n";
while (<INPUT>) {
	chomp;
	if(/Pos/){
		next;
	}
	my @a=split(/\t/,$_);
	print T4 "$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\t$a[6]\t$a[7]\t$a[8]\t$a[9]\t$a[10]\t$a[11]\t$a[12]\t$a[13]\t$a[14]\t$a[15]\t$a[16]\t$a[17]\n";
}
close(INPUT);


#picture collect
my $outdir_p="Report/pictures";
if( !(-e $outdir_p) ){
	mkdir $outdir_p;
}

#circle
system("cp cgview/*/*circle*  cgview/");
system("cp cgview/*/*xml  cgview/");
system("cp cgview/*circle.png  $outdir_p/circos.png");
foreach my $x (@list) {
	system("cp cgview/${x}_circle.png  $outdir_p/circos_${x}.png");
	#system("cp cgview/${x}_circle.png  $outdir_p/circos_$x.png");
}



system("cp */2_eggNOG/COG.png  $outdir_p/cog.png");
system("cp */2_eggNOG/COG.pdf  $outdir_p/cog.pdf");
system("cp -r content.txt project.txt ${outdir}/");

my $orgnization=$ARGV[1];
chdir "Report";
system("python3 md2html.py jiajihua.md $orgnization  > report.html");
#system("sed -i 's/XXXXXXXX/$orgnization/' report.html");
#system("sed -i 's/YYYYYYYY/$year2年$mon2月$mday日/' report.html");





