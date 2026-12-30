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
my ($sam,$fa,$fOut,$group,$count,$gff);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"s:s"=>\$sam,
				"f:s"=>\$fa,
				"g:s"=>\$group,
				"c:s"=>\$count,
				"gff:s"=>\$gff,
				) or &USAGE;
&USAGE unless ($fa and $sam and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my %fusion_seqs;
open FA,$fa or die $!;


while (<FA>) {
	chomp $_;
	next if $_=~/^$/;
	next if ($_!~/^>/);
	my @lines=split "\n",$_;
	my ($PBfusion,$hqseq)=$lines[0]=~/(PBfusion.\d+).+?(transcript\/\d+)/;
#	print ($PBfusion,"\t",$hqseq),"\n";
	$fusion_seqs{$hqseq}=$PBfusion;
}
close FA;

open IN,$sam or die $!;

my %fusion_check;
while (<IN>) {
	chomp $_;
	next if $_=~/^$/;
	my @lines=split "\t",$_;
	next unless exists $fusion_seqs{$lines[0]};
	my ($left_mask)=$lines[5]=~/(\d+)[SH]$/;
	my ($right_mask)=$lines[5]=~/^(\d+)[SH]/;
	$left_mask||=0;
	$right_mask||=0;
	print $lines[0],"\t",$left_mask,"\t",$right_mask,"\n";
	$fusion_check{$lines[0]}{"left_check"}="OK" if($left_mask > 100);
	$fusion_check{$lines[0]}{"right_check"}="OK" if($right_mask > 100);
}
close IN;

open OUT,">".$fOut."_list";
my %pass_filter;
foreach my $hq (keys %fusion_seqs) {
	next unless (defined $fusion_check{$hq}{"left_check"} and defined $fusion_check{$hq}{"right_check"} ) ;
	$pass_filter{$fusion_seqs{$hq}}=1;
	print OUT $fusion_seqs{$hq},"\t",$hq,"\n";
}
close OUT;


&filter_txt($group,"$fOut.fusion.group.txt");
&filter_txt($count,"$fOut.fusion.abundance.txt");
&filter_gff($gff,"$fOut.fusion.gff");
&filter_fa($fa,"$fOut.fusion.rep.fa");



sub filter_txt{
	my ($in,$out)=@_;
	open OUT,">".$out;
	open IN,$in or die $!;
	while (<IN>) {
		if ($_=~/^#/||$_=~/^pbid/) {
			print OUT $_;
		}
		my @lines=split "\t",$_;
		print OUT $_ if exists $pass_filter{$lines[0]} ;

	}
	close IN;
	

}

sub filter_gff{
		
	my ($in,$out)=@_;
	open OUT,">".$out;
	open IN,$in or die $!;
	while (<IN>) {
		my ($id)=$_=~/(PBfusion\.\d+)/;
		print OUT $_ if exists $pass_filter{$id} ;

	}
	close IN;

}

sub filter_fa{
	my ($in,$out)=@_;
	open OUT,">".$out;
	open IN,$in or die $!;
	my $id="xx";
	while (<IN>) {
		if ($_=~/^>/) {
			($id)=$_=~/>(PBfusion\.\d+)/;
			print $id,"\n";
		}
		print OUT $_ if exists $pass_filter{$id} ;

	}
	close IN;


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

sub max{#&max(lists or arry);
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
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
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-s <file>	hq mapped sam ,forced

		-f <file>	hq isoform fasta,forced

		-g <file>	fusion isoform group,forced

		-c <file>	fusion isoform count,forced

		-gff <file>	fusion gff ,forced

		-o <file>	output file prefix

		-h		help

USAGE
	print $usage;
	exit;
}
