#!/usr/bin/perl 

#===============================================================================

=head1 Name
    cutfa.pl
=head1 Description
    This program is used to cut fasta file into several small fasta files.

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  05/02/2012 05:58:21 PM

=head1 Usage
Parameters Options:
    -h|help                      description for this program
    -cutf      <int> [required]  set a cut number
    perl cutfa.pl -cutf <cut number> [input.fa] [outdir]

=head1 Exmple
    perl cutfa.pl -cutf 4 test.fa outdir

=cut
#===============================================================================

#use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use Cwd 'abs_path';

my ($help,$cutf);

GetOptions(
		"h|?|help"  =>\$help, 
		"cutf=i"    =>\$cutf,
		);
die `pod2text $0` if $help;
die `pod2text $0` unless $cutf;

print STDERR "Program begin at:\t".`date`."\n";

my $input = shift;
my $outdir = shift;

my $in_name = `basename $input`; 
chomp $in_name;
$outdir = abs_path ($outdir);

foreach my $i(1..$cutf){
	my $file_name = "$outdir/$in_name.$i";
	my $OUT = "OUT".$i;
	open $OUT,">".$file_name || die "fail";
}

my $flag=1;
open IN, "<:gzip(autopop)",$input or die $!;
$/=">";<IN>;$/="\n";
while (<IN>){
	chomp;
	my $id = $_;
	$/=">";
	my $seq = <IN>;
	chomp $seq;
	$/="\n";
	my $OUT = "OUT".$flag;
	print $OUT ">$id\n$seq"; 
	$flag++;
	if ($flag > $cutf) {$flag = 1;}
}

print STDERR "Program finaly at:\t".`date`."\n";
