#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$fIn,
				"o:s"=>\$fOut,
				) or &USAGE;
&USAGE unless ($fIn );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my @files=glob($fIn."/*_report.txt");
my %hash;
foreach my $file (@files) {
	my ($sample)=$file=~/([^\/]+)_clean_R1_bismark_bt2_PE_report.txt/;
	open IN,$file or die $!;
	while (<IN>) {
		chomp $_;
		my @lines=split "\t",$_;
		$hash{$sample}{$lines[0]}=$lines[1] if(defined $lines[1]);
	}
	close IN;
}
my @tags=("Sequence pairs analysed in total:","Number of paired-end alignments with a unique best hit:","Mapping efficiency:","Sequence pairs with no alignments under any condition:","Sequence pairs did not map uniquely:","Sequence pairs which were discarded because genomic sequence could not be extracted:");
open OUT2,">$fOut/meth_stat";
open OUT,">$fOut/map_stat";
foreach my $key (sort keys %hash) {
	my @tags=("Sequence pairs analysed in total:","Number of paired-end alignments with a unique best hit:","Mapping efficiency:","Sequence pairs with no alignments under any condition:","Sequence pairs did not map uniquely:","Sequence pairs which were discarded because genomic sequence could not be extracted:");
#	print OUT join("\t",@tags),"\n";
	print OUT join("\t",$key,map{$hash{$key}{$_}}@tags),"\n";
	@tags=("Total number of C's analysed:","Total methylated C's in CpG context:","Total methylated C's in CHG context:","Total methylated C's in CHH context:","Total methylated C's in Unknown context:");
#	print OUT2 join("\t",@tags),"\n";
	print OUT2 join("\t",$key,map{$hash{$key}{$_}}@tags),"\n";
	@tags=("Total number of C's analysed:","Total unmethylated C's in CpG context:","Total unmethylated C's in CHG context:","Total unmethylated C's in CHH context:","Total unmethylated C's in Unknown context:");
#	print OUT2 join("\t",@tags),"\n";
	print OUT2 join("\t",$key,map{$hash{$key}{$_}}@tags),"\n";
	@tags=("Total number of C's analysed:","C methylated in CpG context:","C methylated in CHG context:","C methylated in CHH context:","C methylated in unknown context (CN or CHN):");
#	print OUT2 join("\t",@tags),"\n";
	print OUT2 join("\t",$key,map{$hash{$key}{$_}}@tags),"\n";
}
close OUT;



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
	#ï¿½ï¿½È¡ï¿½Ö·ï¿½ï¿½ï¿½ï¿½ï¿½ï¿½ÐµÄ·ï¿½ï¿½íª®íµ²ï¿½ï¿½ï¿½ï¿½Ð£ï¿½ï¿½ï¿½ï¿½Ö·ï¿½ï¿½ï¿½ï¿½ï¿½Ê½ï¿½ï¿½ï¿½Ø¡ï¿½ATTCCC->GGGAAT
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
		-i1 <file>	read 1 file,fastq format,forced

		-i2 <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
