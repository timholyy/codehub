#!/bin/perl -w
use strict;
use Getopt::Long;

my($in,$help,$ref,$out);

=head1 Description

	Filter the first and last 5 bases

=head1 Usage

	perl $0 -in SNP_ID_tmp -ref ref -out outpuut

=head1 Params

	-i [str] snp location
	-r [str] genome
	-o [str] output
	-h  print help

=cut


GetOptions(
	"i=s" => \$in,
	"r=s" => \$ref,
	"o=s" => \$out,
	"help|?" => \$help
	);

die `pod2text $0` unless(defined $in || defined $ref);
die `pod2text $0` if ($help);

$out |=$in.".filter";
open REF,"<$ref" or die "$!";
my%scaff;
$/=">";<REF>;
while(<REF>){
	next if(/^\s*$/);
	my($info,$seq)=split/\n/,$_,2;
	my$name=(split/\s/,$info)[0];
	$seq =~ s/>//g;
	$seq =~ s/\n//g;
	my$len=length($seq);
#	print "$name\t1\t$len\n";
	$scaff{$name}=$len;
}
close(REF);

$/="\n";
open IN,"<$in" or die "$!";
open OUT,">$out" or die "$!";
while(<IN>){
	next if(/^\s*$/);
	chomp;
	my@line=split/\t/,$_;
	next if($line[1]<=5);
	if(exists $scaff{$line[0]}){
		next if($scaff{$line[0]}-$line[1]<=5);
	}
	print OUT "$line[0]\t$line[1]\n";
}
