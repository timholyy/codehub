#!/usr/bin/perl 

#===============================================================================

=head1 Name
    est4repeat.pl

=head1 Description
    This program is used to estimate repeat.
    
=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  05/24/2012 03:02:17 PM

=head1 Usage
    perl est4repeat.pl <input> <peak> <sum>
    input file is two columns including kmer depth and kmer individuals numbers

=head1 Exmple
    perl est4repeat.pl R.input 30 1234567890
=cut
#===============================================================================

use strict;
use warnings;
use Getopt::Long;
use Math::CDF qw(ppois);
my ($help);

GetOptions(
		"h|?|help"  =>\$help, 
		);
die `pod2text $0` if $help;
if(@ARGV < 3){
     die  "perl $0 <input> <peak> <sum>\n";
}
print STDERR "Program begin at:\t".`date`."\n";

my $input = shift;
my $peak = shift;
my $sum = shift;
my $cul_pois = 0;
my $eq = $peak;
open IN, "$input" or die $!;
open OUT, ">./repeat.table" or die $!;
print OUT "depth\tindividual number\tpois\tdif\tstd1\n";
while (<IN>){
	chomp;
	my @arr=split(/\s+/,$_);
	my $std0 = &ppois($arr[0]-1,$peak);
	my $std1 = &ppois($arr[0],$peak);
	my $dif = $std1 - $std0;
	my $pois = $arr[1]/$sum;
	print OUT "$arr[0]\t$arr[1]\t$pois\t$dif\t$std1\n";
	next if ($arr[0]<$peak);
	if ($pois < $dif){
		$eq = $arr[0];
	}
	else {$cul_pois += $pois;
	}
}
my $cul_std = 1- &ppois ($eq,$peak);
my $repeat = $cul_pois - $cul_std;
print OUT "eq=$eq\trepeat=$repeat\t$cul_pois-$cul_std\n";
close IN;
close OUT;
print STDERR "Program finaly at:\t".`date`."\n";
