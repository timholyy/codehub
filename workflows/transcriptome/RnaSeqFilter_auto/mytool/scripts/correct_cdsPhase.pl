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

my ($infile,$outfile);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$infile,
				"o:s"=>\$outfile,
				) or &USAGE;
&USAGE unless ($infile);
#######################################################################################
#Main
#######################################################################################

my @feature_type=qw(three_prime_UTR exon CDS five_prime_UTR);

my $gene_id;
my $mrna_id;

my %gene_info;
my %mrna_info;
my %type_info;

open (IN,"$infile") or die $!;
while (<IN>) {
	chomp;
	my @list=split/\t/;
	if ($list[2] && $list[2] eq "gene") {

		($gene_id)=$list[8]=~/ID=(.*?);/;
		$gene_info{$list[0]}{$list[3]}{$gene_id}=[@list];

	}elsif ($list[2] && $list[2] eq "mRNA") {

		($mrna_id)=$list[8]=~/ID=(.*?);/;
		my ($parent_id)=$list[8]=~/Parent=(.*)/;
		$mrna_info{$parent_id}{$mrna_id}=$_;

	}elsif ($list[2] && grep {$list[2] eq $_} @feature_type) {

		my ($parent_id)=$list[8]=~/Parent=(.*)/;
		$parent_id=~s/;//;
		push @{$type_info{$parent_id}{$list[2]}},[@list];
	}
}

open (OUT,">$outfile") or die $!;

print OUT "##gff-version 3\n#!gff-spec-version 1.21\n";

for my $chr (sort {$a cmp $b} keys %gene_info) {
	for my $start (sort {$a<=>$b} keys %{$gene_info{$chr}}) {
		for my $gene (sort {$a cmp $b} keys %{$gene_info{$chr}{$start}}) {

			print OUT join("\t",@{$gene_info{$chr}{$start}{$gene}})."\n";

			for my $mrna (sort {$a cmp $b} keys %{$mrna_info{$gene}}) {

				print OUT "$mrna_info{$gene}{$mrna}\n";

				for my $type (@feature_type) {
					if ($type eq "CDS") {
						if (!$type_info{$mrna}{'CDS'}) {
							print "$gene,$mrna,$type\n";die;
						}
						my @cds_info=@{$type_info{$mrna}{'CDS'}};

						if ($gene_info{$chr}{$start}{$gene}[6] eq "-") {
							&check_phase(\@cds_info,"-");
						}else{
							&check_phase(\@cds_info,"+");
						}
					}else{
						if (!$type_info{$mrna}{$type}) {
							next;
						}
						for my $each_type (@{$type_info{$mrna}{$type}}) {
							print OUT join("\t",@$each_type)."\n";
						}
					}
				}
			}
		}
	}
}


sub check_phase {
	my ($cds_info,$strand)=@_;
	my $cds_phase;
	my $cds_start;
	my $cds_end;

	my @cds_info=$strand eq "-" ? sort {$$b[3]<=>$$a[3]} @$cds_info : sort {$$a[3]<=>$$b[3]} @$cds_info;

	for my $cds (@cds_info) {
		if ($cds->[7]=~/0|1|2/) {
			$cds_phase=$cds->[7];
			$cds_start=$cds->[3];
			$cds_end=$cds->[4];

			print OUT join("\t",@$cds)."\n";
		}else{
			if (not defined $cds_phase) {
				$cds_phase=0;
				$cds_start=$cds->[3];
				$cds_end=$cds->[4];

				$cds->[7]=$cds_phase;
				print OUT join("\t",@$cds)."\n";
			}else{
				$cds_phase=&calculate_phase($cds_phase,$cds_start,$cds_end);
				$cds_start=$cds->[3];
				$cds_end=$cds->[4];

				$cds->[7]=$cds_phase;
				print OUT join("\t",@$cds)."\n";
			}
		}
	}
}



sub calculate_phase {
	my ($phase,$start,$end)=@_;
	$phase=($end-$start+1-$phase)%3 ? 3-($end-$start+1-$phase)%3 : 0;
	return $phase;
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
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
