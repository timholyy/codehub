#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();

my ($cnci, $cpc, $plek, $pfam, $phyl, $gtf, $out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "cnci:s"=>\$cnci,
	"plek:s"=>\$plek,
	"cpc:s"=>\$cpc,
	"pfam:s"=>\$pfam,
	"gtf:s"=>\$gtf,
	"phyl:s"=>\$phyl,
);
&USAGE unless ($gtf);
die "ERROR:None of CNCI,cpc,pfam and phyloCSF result is provided!" if (!$cnci and !$cpc and !$plek and !$pfam and !$$phyl);
$out_dir ||=".";

my %info;
my $head="ID";
if($cnci){
	open CNCI,"$cnci" or die $!;
	while (<CNCI>) {
		chomp;
		my($trans,$cod)=(split /\t/)[0,1];
		$info{$trans}{"CNCI"}="N" if $cod eq "noncoding";
		$info{$trans}{"CNCI"}="C" if $cod eq "coding";
	}
	close CNCI;
	$head.="\tCNCI";
}

if($cpc){
	open CPC,"$cpc" or die $!;
	while (<CPC>) {
		chomp;
		my($trans,$cod)=(split /\t/)[0,2];
		$info{$trans}{"cpc"}="N" if $cod eq "noncoding";
        	$info{$trans}{"cpc"}="C" if $cod eq "coding";
	}
	close CPC;
	$head.="\tcpc";
}

if($plek){
        open PLEK,"$plek" or die $!;
        while (<PLEK>) {
                chomp;
		next if /^State/;
                my ($cod, $trans) = (split /\t/)[0, 2];
                $info{$trans}{"plek"}="N" if $cod eq "Non-coding";
                $info{$trans}{"plek"}="C" if $cod eq "Coding";
        }
        close PLEK;
        $head.="\tPLEK";
}

if($pfam){
	open PFAM,"$pfam" or die $!;
	while (<PFAM>) {
		chomp;
		next if(/^\#/);
		next if /^$/;
		my $trans = (split /\s+/)[0];
		$info{$trans}{"pfam"}="C";
	}
	close PFAM;
	$head.="\tpfam";
}

if($phyl){
	open PHYL,"$phyl" or die $!;
	while (<PHYL>) {
		chomp;
		my($trans,$cod)=(split /\t/)[0,2];
		#$trans=~s/\.fa//;
		$info{$trans}{"phyloCSF"}="C" if $cod > 0;
		$info{$trans}{"phyloCSF"}="N" if $cod < 0;
	}
	close PHYL;
	$head.="\tphyloCSF";
}

my @novel_id;
open SUM,">$out_dir/coding_potential.summary.txt";
print SUM $head."\n";
foreach my $id (sort(keys %info)) {
	my $line=$id;
	my $N=0;
	my $n=0;
	if($cnci){
		$info{$id}{"CNCI"}||="N";
		$line.="\t".$info{$id}{"CNCI"};
		$N++ if $info{$id}{"CNCI"} eq "N";
		$n++;
	}
	if($cpc){
		$info{$id}{"cpc"}||="N";
		$line.="\t".$info{$id}{"cpc"};
		$N++ if $info{$id}{"cpc"} eq "N";
		$n++;
	}
        if($plek){
                $info{$id}{"plek"}||="N";
                $line.="\t".$info{$id}{"plek"};
                $N++ if $info{$id}{"plek"} eq "N";
                $n++;
        }
	if($pfam){
		$info{$id}{"pfam"}||="N";
		$line.="\t".$info{$id}{"pfam"};
		$N++ if $info{$id}{"pfam"} eq "N";
		$n++;
	}
	if($phyl){
		$info{$id}{"phyloCSF"}||="N";
		$line.="\t".$info{$id}{"phyloCSF"};
		$N++ if $info{$id}{"phyloCSF"} eq "N";
		$n++;
	}
	print SUM $line."\n";
	push @novel_id,$id if $N==$n;
}
close SUM;

`Rscript $Bin/codingPotentialVenn.r -i $out_dir/coding_potential.summary.txt -o $out_dir`;

open GTF,"$gtf" or die $!;
open OUT,">$out_dir/novel_lncRNA.gtf";
my %gtf;
while(<GTF>){
        chomp;
        next if /#/;
        my ($trans_id) = $_ =~ /transcript_id \"(\S+)\"/;
        $gtf{$trans_id} .= $_."\n";
}
foreach my $id (@novel_id){
        print OUT $gtf{$id};
}
close GTF;
close OUT;

##########################################
## sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Summarize coding potential transcripts
Usage:perl $0 -cnci CNCI.txt -cpc cpc.txt -plek PLEK.txt -pfam pfam.txt -phyl phyloCSF.txt -gtf potential_lncRNA.gtf -o .
Options:
        -cnci <file>	CNCI.txt, optional
	-cpc <file>	cpc.txt, optional
	-plek <file>	PLEK.txt, optional
	-pfam <file>	pfam.txt, optional
	-phyl <file>	phyloCSF.txt,optional
	-gtf <file>	a gtf contain all transcripts in CNCI,cpc,pfam,phylocCSF result,forced
        -o <dir>	outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
