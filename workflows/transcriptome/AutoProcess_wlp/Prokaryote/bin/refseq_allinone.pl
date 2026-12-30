#!/usr/bin/perl
#use strict;
use warnings;
use Getopt::Long;
my $BEGIN_TIME=time();
#-------------------------------------------------------------------------

#-------------------------------------------------------------------------
my ($fa,$chr,$clean,$out);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$out,
				"fa:s"=>\$fa,
				"chr:s"=>\$chr,
				) or &USAGE;
&USAGE unless ($fa );
#-------------------------------main-------------------------------------------
#
#
#--------------------------------------------------------------------------------
open(IN,$fa) or die $!;
open(OUT1,">${out}_nonewline.fa");
open(OUT2,">${out}_oneseq.fa");
my %hash;
my @name;
my ($seqname);
while (my $seq=<IN>) {
	chomp($seq);
	if ($seq=~/^>/) {
		($seqname)=$seq=~/>(\S+)( )?/;
		push (@name,$seqname);
		$hash{$seqname}=$seqname;
	}else{
		$hash{$seqname}{"sequence"}.=$seq;
	}
}
my $N="N"x1000;
my $seq2="";
foreach my $key (@name) {
	my $length=length($hash{$key}{"sequence"});
	print OUT1 ">$key\tlength:$length\n";
	print OUT1 $hash{$key}{"sequence"},"\n";
	$seq2=$seq2.$N.$hash{$key}{"sequence"};
}
$seq2=~s/^N{1000}//;
my $length2=length($seq2);
print OUT2 ">$chr\tlength:${length2}\n";
print OUT2 $seq2,"\n";






#######################################################################################
print STDOUT "Done. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
sub USAGE {
	my $usage=<<"USAGE";
Program Date:	2016.08.25
 Description:	
       Usage:
		Options:
		-fa <file>	input file,ncbi refseq
 
		-chr <string>	merged Chr name

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
