#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";


# GetOptions

my ($infile,$type,$anno,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"t:s"=>\$type,
				"a:s"=>\$anno,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################
my %sum;
my @info;
my %length;

if ($type eq "count") {
	open (IN,"$anno") or die $!;
	<IN>;
	while (<IN>) {
		chomp;
		my ($gene,$len)=(split/\t/)[0,5];
		$length{$gene}=$len;
	}
}

open (IN,"$infile") or die $!;
chomp(my $head=<IN>);
my @head=split/\t/,$head;
while (<IN>) {
	chomp;
	my @list=split/\t/;
	if ($type eq "fpkm") {
		for (my $i=1;$i<@list ;$i++) {
			$sum{$head[$i]}+=$list[$i];
		}
		push @info,[@list];
	}elsif ($type eq "count" && $length{$list[0]}) {
		for (my $i=1;$i<@list ;$i++) {
			$sum{$head[$i]}+=$list[$i]/$length{$list[0]};
		}
		push @info,[@list];
	}
}

if ($type eq "fpkm") {
	open (OUT,">$outfile") or die $!;
	print OUT $head."\n";
	for (my $i=0;$i<@info ;$i++) {
		my @list=@{$info[$i]};
		print OUT "$list[0]";
		for (my $j=1;$j<@list ;$j++) {
			my $tpm=$list[$j]*1e6/$sum{$head[$j]};
			print OUT "\t$tpm";
		}
		print OUT "\n";
	}
}

if ($type eq "count") {
	open (OUT,">$outfile") or die $!;
	print OUT $head."\n";
	for (my $i=0;$i<@info ;$i++) {
		my @list=@{$info[$i]};
		print OUT "$list[0]";
		for (my $j=1;$j<@list ;$j++) {
			my $tpm=$list[$j]*1e6/$length{$list[0]}/$sum{$head[$j]};
			print OUT "\t$tpm";
		}
		print OUT "\n";
	}
}




#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input file,
		-t <type>	fpkm or count,
		-a <anno>	if count, forced,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
