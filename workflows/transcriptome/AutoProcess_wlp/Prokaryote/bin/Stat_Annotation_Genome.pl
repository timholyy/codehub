#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";

my ($fIn,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"i:s"=>\$fIn,
				) or &USAGE;
&USAGE unless ($fIn and $dOut);

open (IN,$fIn) or die $!;
my %hash;
my $total;
my @head;
while (<IN>) {
	chomp;
	next if (/^$/);
	my @lines=split /\t/,$_;
	if(/^Gene/){
		@head=@lines;
		next;
	}
	next if($lines[8] eq "KEGG");
	foreach my $index (7..(scalar(@head)-1)){
		$hash{$head[$index]}++ if($lines[$index] ne '-');
	}
	$hash{"All"}++ if($lines[0] ne '-');
	$total++;
}
close IN;


open (OUT,">$dOut") or die $!;
print OUT "Database\tNumber\tPercentage\n";
foreach my $key (keys %hash) {
	next if($key eq "All");
	print OUT "$key\t",sprintf("%d\t%.2f\n",$hash{$key},$hash{$key}*100/$total);
}
print OUT "All\t",sprintf("%d\t%.2f\n",$hash{All},$hash{All}*100/$total);
close OUT;

`Rscript --vanilla $Bin/ann.r $dOut .`;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";


sub ABSOLUTE_DIR{ 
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



sub revcom(){
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}


sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <file>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
