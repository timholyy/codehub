#!/usr/bin/perl 

#===============================================================================

=head1 Name

=head1 Description

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  06/04/2012 10:49:47 AM

=head1 Usage

=head1 Exmple

=cut
#===============================================================================

use strict;
use warnings;
use Getopt::Long;

my ($help);

GetOptions(
		"h|?|help"  =>\$help, 
		);
die `pod2text $0` if $help;


print STDERR "Program begin at:\t".`date`."\n";
my $gce;
my $input = shift;
chomp (my $kmer_Hr=`awk -v RS="###" '{Hr =\$(NF-4);print Hr }' $input`);
if ($kmer_Hr =~ /\d+/) {
     if ($kmer_Hr eq "0") {$gce="0";}
     else{   
         chomp (my $a=`awk -v RS="###" '{a=\$(NF-11);print a}' $input`);#a1/2
         $a =~ s/a1\/2=//;
         $gce=$a/17/(2-$a);
    }
}   
else {  
     if ($kmer_Hr eq "max") {$gce="max freq is unique";}
     else {$gce="no clear peak";}
}
print "$gce\n";
print STDERR "Program finaly at:\t".`date`."\n";


