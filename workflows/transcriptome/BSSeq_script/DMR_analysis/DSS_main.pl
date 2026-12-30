#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
#use LSF RaiseError => 0, PrintError => 1, PrintOutput => 0;
#use LSF::JobManager;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($group,$dOut,$fIn,$contract,$dss);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"group:s"=>\$group,
				"contrast:s"=>\$contract,
				"o:s"=>\$dOut,
				"dss"=>\$dss,
				) or &USAGE;
&USAGE unless ($fIn and -f $fIn and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
#
my %infiles;
my %groups;
my %contracts;
mkdir $dOut unless(-d $dOut);
#

open IN,$fIn;
while (<IN>) {
	chomp $_;
	next if($_!~/\S/);
	my @lines=split "\t",$_;
	print "warning:$lines[0] has multiple line\n" if(exists $infiles{$lines[0]});
	$infiles{$lines[0]}=$lines[1];
}
close IN;

my %DSS_input;

foreach my $sample (keys %infiles) {
	$DSS_input{$sample}=$dOut."/$sample.DSS_input.CG.txt";
	next if($dss);
	if (!-f $infiles{$sample}) {
		print "the file list in -i for sample:$sample,is not exist,please check!\n";
		exit();
	}
	next if(-f $dOut."/$sample.DSS_input.CG.txt");
	open DSS,">".$dOut."/$sample.DSS_input.CG.txt" ;
	print DSS join("\t","chr","pos","N","X"),"\n";
	open BIS,$infiles{$sample} or die $!;
	while (<BIS>) {
		chomp $_;
		next if ($_!~/\S/);
		my @lines=split "\t",$_;
		next if($lines[5] ne "CG"||$lines[3]+$lines[4]<6);
		print DSS join("\t",@lines[0,1],$lines[3]+$lines[4],$lines[3]),"\n";
	};
	close DSS;close BIS;
}


if ($group && -f $group) {
	open GROUP,$group;
	while (<GROUP>) {
		chomp $_;
		next if($_=~/^group\s+sample$/||$_!~/\S/);
		my @lines=split "\t",$_;
		$groups{$lines[0]}{$lines[1]}=1;
	}
	close GROUP;
}else{
	foreach my $sample (keys %infiles) {
		$groups{$sample}{$sample}=1;
	}
}

if (scalar(keys %groups) < 2 ) {
	print "For DSS Analysis ,group less than 2 is not support\n";
	exit;
}


if ($contract&&-f $contract) {
	open CONTRACT,$contract;
	while (<CONTRACT>) {
		chomp $_;
		next if($_=~/^group\s+sample$/||$_!~/\S/);
		my @lines=split "\t",$_;
		$contracts{"contract$."}=\@lines;
	}
	close CONTRACT;
}else{
	my @arrays=sort keys %groups;
	for (my $i=0 ;$i<@arrays-1;$i++) {
		for (my $j=$i+1 ;$j<@arrays;$j++) {
			$contracts{"contract$i-$j"}=[$arrays[$i],$arrays[$j]];
		}
	}
}

#my $m = LSF::JobManager->new(-q=>'psnpublic',-n=>6);

foreach my $key (keys %contracts) {
	my ($group1,$group2)=@{$contracts{$key}};
	open RS,">$dOut/$group1\_vs_$group2.rscript";
	print RS "library(DSS)\nlibrary(data.table)\nrequire(bsseq)\n";
	my @samples=(keys %{$groups{$group1}},keys %{$groups{$group2}});
	foreach my $sample (@samples) {
		print RS "data_$sample=fread(\"",$DSS_input{$sample},"\",header=TRUE)\n";
	}
	print RS "BSobj <- makeBSseqData( list(",
		join(",",map{"data_".$_}@samples),
		"), c(",
		join(",",map{'"'.$_.'"'}@samples),") )\n";
	print RS "dmlTest <- DMLtest(BSobj, group1=c(",join(",",map{'"'.$_.'"'}keys %{$groups{$group1}}),"), group2=c(",join(",",map{'"'.$_.'"'}keys %{$groups{$group2}}),"),smoothing=TRUE, smoothing.span = 200,ncores=8)\n";
	print RS "dmrs <- callDMR(dmlTest, delta=0.1,p.threshold = 0.001)\ndmrs[,8]=dmrs[,7]-dmrs[,6]\n";
	print RS 'colnames(dmrs)=c("chr","start","end","length","nCG","meanMethy_',$group1,"\",\"meanMethy_",$group2,'","diff.Methy","areaStat")',"\n";
	print RS 'write.table(dmrs,"',$dOut,"/","$group1\_vs_$group2",'.DSS.result.txt",sep="\t",quote=F,row.names=F)',"\n";
	print RS "save.image(file=\"$dOut/$group1\_vs_$group2.DSS.RData\")\n";
	
	close RS;



	#$m->submit(-o=>$dOut."/$group1\_vs_$group2.\%J.log",-e=>$dOut."/$group1\_vs_$group2.\%J.err","Rscript $dOut/$group1\_vs_$group2.rscript");
}
`if test -e $dOut/DMR.sh;then rm -f $dOut/DMR.sh && touch $dOut/DMR.sh ;else touch $dOut/DMR.sh;fi`;
foreach my $key (keys %contracts) {
	my ($group1,$group2)=@{$contracts{$key}};
	open R_all,">>$dOut/DMR.sh";
	print R_all "Rscript $dOut/$group1\_vs_$group2.rscript\n";
	close R_all;
}
`Quick_Sbatch.pl -i $dOut/DMR.sh -p Batch3 -n 6 -J DMR_analysis -o $dOut -m 180G `;

#$m->wait_all_children();

foreach my $key (keys %contracts) {
	my ($group1,$group2)=@{$contracts{$key}};
	`Rscript $Bin/DMRs_stat.r $dOut/$group1\_vs_$group2.DSS.result.txt $dOut $group1\_vs_$group2`;
}


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#........................ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,list CpG file for each sample,forced
	 				ps:
	 					sample1	/path/to/sample1_.CX_report.txt
	 					sample2	/path/to/sample2_.CX_report.txt
	 					sample3	/path/to/sample3_.CX_report.txt
	 					sample4	/path/to/sample4_.CX_report.txt

		-group <file>	group file,list sample group,optional
					ps:
						group1	sample1	
						group1	sample2	
						group2	sample3	
						group2	sample4	

		-contrast <file>	contract file,list contract info,optional
					ps:
						group1	group2

		-o	<dir>	output directory

		-h		help

USAGE
	print $usage;
	exit;
}
