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
my ($fIn,$fOut,$fa);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"i:s"=>\$fIn,
				"f:s"=>\$fa,
				) or &USAGE;
&USAGE unless ($fIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
open (IN,$fIn) or die $!;

#$/=">";
my %read_count;
my @total_count;
my $head=<IN>;
chomp $head;
my @heads=split "\t",$head;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\s+/,$_;
	for (my $i=1;$i<@lines ;$i++) {
#		$lines[0]=~s/\.\d+//g;
		$read_count{$lines[0]}{$i}=$lines[$i];
		$total_count[$i]+=$lines[$i];
	}
}

#$/=">";
open FA,$fa or die $!;
open OUT,">$fOut/Expression.xls";
open OUT2,">$fOut/RPKM.xls";
print OUT "Gene_ID\tLength\t",join("\t",map{my $x=$_.":read count";my $y=$_.":fpkm";($x,$y)}@heads[1..$#heads]),"\n";
print OUT2 $head."\n";


#print OUT "Ungene_ID\tLength\t",join("\t",@heads[1..$#heads]),"\n";
while (<FA>) {
	chomp $_;
	next if(/^$/);
	my @lines=split /\t/,$_;
	my $name=$lines[0];
	my $length=$lines[5];
	#my $length=$lines[3]-$lines[2]+1;
	print OUT $name,"\t",$length if(exists $read_count{$name}{1});
	print OUT2 $name if(exists $read_count{$name}{1});
	foreach my $i (1..$#total_count) {
		next unless(exists $read_count{$name}{$i});
		print OUT "\t",$read_count{$name}{$i},"\t",$read_count{$name}{$i}*(10**9)/$total_count[$i]/$length;
		print OUT2 "\t",$read_count{$name}{$i}*(10**9)/$total_count[$i]/$length;
	}
	print OUT "\n"  if(exists $read_count{$name}{1});
	print OUT2 "\n"  if(exists $read_count{$name}{1});
}
close IN;
close OUT;
close OUT2;

my $out_dir=dirname($fOut)."/Picture";
#mkdir $out_dir unless(-d $out_dir);
`Rscript --vanilla $Bin/plot_TPM.R $fOut/Expression.xls $fOut`;
=cut
for (my $i=4;$i < @heads * 2;$i+=2) {
	for (my $j=$i+2;$j <= @heads * 2;$j+=2 ) {
		`Rscript --vanilla $Bin/correlation.r $fOut $i $j $out_dir `;
		print "Rscript --vanilla $Bin/correlation.r $fOut $i $j $out_dir \n";
	}
}
=cut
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
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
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
		-i <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
