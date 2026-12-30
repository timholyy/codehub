#!/usr/bin/perl 
#===============================================================================

=head1 Name
    fq2cutfa.pl
=head1 Description
    This program is used to transform fastq to cut fasta.

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  07/05/2012 03:21:21 PM

=head1 Usage
Parameters Options:
    -h|help                      description for this program
    -cutf      <int> [required]  set a cut number
    -n|name    <str> [optional]  set name for output stat file
    perl fq2cutfa.pl -cutf <cut number> <input.fq/fq.gz/fa/fa.gz> <outdir>

=head1 Exmple
    perl fq2cutfa.pl -cutf 1 test.fq.gz outdir 	     ## only transfer fq2fa 
    perl fq2cutfa.pl -cutf 4 test.fq.gz outdir	     ## transfer fq2fa and cut fa
    perl fq2cutfa.pl -cutf 1 test.fa.gz outdir	     ## only decompress *.gz 
    perl fq2cutfa.pl -cutf 4 test.fa.gz outdir	     ## decompress and cut fa

=cut
#===============================================================================

#use strict;
use warnings;
use Getopt::Long;
use PerlIO::gzip;
use File::Basename;
use Cwd 'abs_path';

my ($help,$cutf,$name);

GetOptions(
		"h|?|help"  =>\$help, 
		"cutf=i"    =>\$cutf,
		"n|name:s"  =>\$name,
		);
die `pod2text $0` if $help;
die `pod2text $0` unless $cutf;
die "Error:cutf should >=1\n" if ($cutf <= 0);
print STDERR "Program begin at:\t".`date`."\n";

my $input = shift;
my $outdir = shift;
$outdir = abs_path ($outdir);
my $flag=1;
my $row=0;
my $reads=0;
my $out_prefix = basename $input;
$out_prefix =~ s/\.fq.gz|\.fastq.gz|\.fq|\.fastq|\.fa.gz|\.fasta.gz/\.fa/g;
my $out_name = (defined $name) ? "$outdir/$name.base.cnt" : "$outdir/base.cnt";

if ($cutf ==1){
	if (($input =~ /\.fasta|\.fa/g) && ($input !~ /\.gz/g )){
		print "$input\n";
		die"Error:No need to run this program!\nCheck the parameters, cutf should >1 if fasta file\n";
	}else{
		my $file_name = "$outdir/$out_prefix";
		my $OUT = "OUT";
		open $OUT,">".$file_name or die $!;
	}
}else{
	foreach my $i(1..$cutf){
		my $file_name = "$outdir/$out_prefix.$i";
		my $OUT = "OUT".$i;
		open $OUT,">".$file_name or die $!;
	}
}

open BASE, ">>$out_name" or die $!;
open IN, "<:gzip(autopop)",$input or die $!;
if ($input =~ /\.fastq|\.fq/g){
	while(<IN>){
		if ($_ =~ /^\@/ ){
			chomp;
			my $id = $_;
			$id =~ s/^\@/\>/g;
			my $seq = <IN>;
			chomp $seq;
			my $thrd = <IN>;
			if ($thrd =~ /^[\+|\-]/ ){
                ## count bases number
                $row++; #lines number
				if ($row==1) {$reads=length($seq);} #reads length
				my $out = $id."\n".$seq."\n";
				&output ($out);
				<IN>;
			}
		}
	}
}elsif ($input =~ /\.fasta|\.fa/g){
	$/=">";<IN>;$/="\n";
	while (<IN>){
		chomp;
		my $id = $_;
		$/=">";
		my $seq = <IN>;
		chomp $seq;
		$/="\n";
		$row++; #lines number
		if ($row==1) {$reads=length($seq);} #reads length
		my $out = ">$id\n$seq";
		&output ($out);
	}
}

## print out cut fasta file
sub output{
	my $line = shift @_;
	my $OUT = "OUT";
	if ($cutf >1 ){
		$OUT .= $flag;
		$flag++;
		if ($flag > $cutf) {$flag = 1;}
	}
	print $OUT $line;
}

my $base=$reads*$row;
print BASE "$input :\nbase= $base = $reads*$row\n";

close IN;
close BASE;
print STDERR "Program finaly at:\t".`date`."\n";
