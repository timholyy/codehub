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
my ($dIn,$dOut,$group);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"group:s"=>\$group,
				"i:s"=>\$dIn,
				) or &USAGE;
&USAGE unless ($dIn  and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);

my @samples;
my @files=`find $dIn -name "*CX_report.txt"`;
foreach my $file (@files) {
	chomp $file;
	my ($sample)=$file=~/([^\/]+)_clean/;
	push @samples,$sample;
	next if(-f "$dOut/$sample.bismark.CG.txt");
	open IN,$file or die $!;
	open TMP,">$dOut/$sample.bismark.CG.txt";
	print TMP join("\t","chrBase","chr","base","strand","coverage","freqC","freqT"),"\n";
	while (<IN>) {
		chomp $_;
		next if(!/\S/);
		my @lines=split "\t",$_;
		my $coverage=$lines[3]+$lines[4];
		next if($lines[5] ne "CG"||$coverage <1);
		my $strand= $lines[2] eq "+"? "F":"R";
		print TMP join("\t",$lines[0].".".$lines[1],@lines[0,1],$strand,$coverage,sprintf("%.2f",$lines[3]*100/$coverage),sprintf("%.2f",$lines[4]*100/$coverage)),"\n";
	}
	close TMP;
	close IN;

}
my %groups;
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
	foreach my $sample (keys @samples) {
		$groups{$sample}{$sample}=1;
	}
}

open RS,">$dOut/file";
foreach my $g (sort keys %groups) {
	foreach my $sample (sort keys %{$groups{$g}}) {
		print RS join("\t",$sample,$g,"$dOut/$sample.bismark.CG.txt"),"\n";
	}
}
close RS;

#my $m = LSF::JobManager->new(-q=>'psn',-n=>1);
#$m->submit(-o=>$dOut."/rscript.\%J.log",-e=>$dOut."/rscript.\%J.err","Rscript $Bin/correlation.r $dOut/file $dOut");
`Rscript $Bin/correlation.r $dOut/file $dOut`;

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
		-i <file>	input file,forced

		-o <file>	output file,optional

		-group <file>	group file,list sample group,optional
					ps:
						group1	sample1	
						group1	sample2	
						group2	sample3	
						group2	sample4	
		-h		help

USAGE
	print $usage;
	exit;
}
