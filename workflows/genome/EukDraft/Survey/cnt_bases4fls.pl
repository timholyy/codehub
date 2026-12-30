#!/usr/bin/perl 

#===============================================================================

=head1 Name
       cnt_bases4fls.pl

=head1 Description
       This program is used to caculate bases of a fasta file.

=head1 Version
       Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
       Company:  NOVOGENE                                  
       Version:  1.0                                  
       Created:  06/01/2012 06:12:39 PM

=head1 Usage
       perl cnt_bases4fls.pl <file> <outdir> [-n outputprefix]
	   allowing .fa/.fq/.gz

=head1 Exmple

=cut
#===============================================================================

use strict;
use warnings;
use Getopt::Long;
use PerlIO::gzip;

my ($help,$name);
GetOptions(
		"h|?|help"  =>\$help,
		"n|name:s"  =>\$name,
		);
die `pod2text $0` if $help;

print STDERR "Program begin at:\t".`date`."\n";
my $input =shift;
my $outdir = shift;
die `pod2text $0` unless $input or $outdir;
my $out_name = (defined $name) ? "$outdir/$name.base.cnt" : "$outdir/base.cnt";

open BASE, ">>$out_name" or die $!;
open IN, "<:gzip(autopop)", $input or die $!;
my $bases = 0;  #number of bases
my $reads = 0;   #number of reads
my $row = 0;   #number of row
if ($input =~ /\.fa|\.fasta/gi){
	while (<IN>){
		chomp;
		if (!($_ =~ /^>/)){
			$row ++;
			if ($row==1){$reads = length($_);}
		}
	}
}elsif ($input =~ /\.fq|\.fastq/gi){
	while (<IN>){
		if ($_ =~ /^@/) {
			$row ++;
			if ($row==1){
				my $seq = <IN>;
				chomp $seq;
				$reads = length ($seq);
			}
		<IN>;
		<IN>;
		}
	}
}
my $base = $row*$reads;
print BASE "$input :\nbase= $base = $reads*$row\n";

close IN;
close BASE;
print STDERR "Program finaly at:\t".`date`."\n";
