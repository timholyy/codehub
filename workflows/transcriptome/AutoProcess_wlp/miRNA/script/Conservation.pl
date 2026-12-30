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
# ------------------------------------------------------------------
#my ($f1,$f2,$out);
#
#GetOptions(
#				"help|?" =>\&USAGE,
#				"o:s"=>\$out,
#				"f1:s"=>\$f1,
#				"f2:s"=>\$f2,
#				) or &USAGE;
#&USAGE unless ($f1 and $f2);


####input blast_outn
if(@ARGV == 0)  {
    print "perl Conservation.pl pmd_hmc.txt \n";
	exit;
}

my $outdir=$ARGV[1] || ".";
open BLAST,"$ARGV[0]" or die $!;
open BTOUT,">$outdir/pmblast.txt" or die $!;
while (<BLAST>) {
	chomp;
	my @blast=split /\t/,$_;
	my $blast_query_length;
	if ($blast[0]=~/^([0-9]+)\_/) {
		$blast_query_length=$1;
	}
	my $blast_length;
	if ($blast[1]=~/^([0-9]+)\_([a-zA-Z]+)\-/) {
		$blast_length=$1;
	}
	if ((($blast_query_length-$blast[3]+$blast[4])< 6 ) and (($blast_length-$blast[3]+$blast[4])< 6 ) and ($blast[9]-$blast[8] > 0) and ($blast[6] < 6)) {
		print BTOUT join ("\t",@blast),"\n";
	}	

}
close BLAST;
close BTOUT;


open (OUT1,">$outdir/b1.txt") or die $!;
open TXT,"<$outdir/pmblast.txt" or die $!;
my %hash_id;
while (<TXT>) {
	chomp;
	my @txt=split /\t/,$_;
	$hash_id{$txt[0]}=1;
	my $query_length;
	if ($txt[0]=~/^([0-9]+)\_/) {
		$query_length=$1;
	}
	my $length;
	my $species;
	if ($txt[1]=~/^([0-9]+)\_([a-zA-Z]+)\-/) {
		$length=$1;
		$species=$2;
	}
	my $match=$query_length+$length-($txt[3]-$txt[4])*2;
	if (($txt[10]<=0.01) and ($match < 6)) {
		print OUT1 "$txt[1]\t$txt[0]\t$species\t$match\n";
	}	
}
close OUT1;
close TXT;
`perl $Bin/bestmc.pl $outdir/b1.txt $outdir/mid_file`;
`rm $outdir/b1.txt`;

open FILE,"<$outdir/mid_file" or die $!;
my %hash_match;
while (<FILE>) {
	chomp;
	my @array=split /\t/,$_;
	$hash_match{$array[2]}{$array[1]}=$array[0]."(".$array[3].")";
}

`rm $outdir/mid_file`;

open (OUT,">$outdir/conservation.result_temp") or die $!;
my %hash_result;
print OUT "rep seqs\t";
foreach  (sort {$a cmp $b} keys %hash_match) {
	print OUT "$_\t";
	foreach my $id (sort {$a cmp $b} keys %hash_id) {
		if (exists $hash_match{$_}{$id}) {
			push @{$hash_result{$id}},$hash_match{$_}{$id};
			
		}else{
			push @{$hash_result{$id}},"-";
			
		}
	}
}
print OUT "\n";

foreach  (sort {$a cmp $b} keys %hash_result) {
	print OUT "$_\t",join ("\t",@{$hash_result{$_}}),"\n";
}

close FILE;
system("less $outdir/conservation.result_temp|sed 's/^[0-9][0-9]\_//'| sed 's/\t[0-9][0-9]\_/\t/g'  > $outdir/conservation.result");
system("rm $outdir/conservation.result_temp");
