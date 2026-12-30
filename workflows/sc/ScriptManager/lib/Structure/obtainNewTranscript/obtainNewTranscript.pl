#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($gtf, $dna, $track, $lnc, $out_dir);
GetOptions(
	"help|?" =>\&USAGE,
	"gtf:s"=>\$gtf,
	"track:s" =>\$track,
	"dna:s" =>\$dna,
	"lnc:s" =>\$lnc,
	"o:s"=>\$out_dir,
);
&USAGE unless ($dna && $gtf && $track);
$out_dir ||=".";
mkdir $out_dir unless (-d $out_dir);

my %lnc;
if($lnc){
	open LNC, $lnc or die $!;
	while(<LNC>){
		my @c = split /\t/;
		next unless $c[2] eq "transcript";
	        my ($trans_id) = $_ =~ /transcript_id \"(\S+)\";/;
		$lnc{$trans_id}=1;
        }
	close LNC;
}

open TRACK,$track or die $!;
my %summary;
my %novel;
while(<TRACK>){
	chomp;
	my (undef, undef, $ref_id, $class_code, $trans_id)= split /\t/;

	# transcripts with "j", "i", "u", "x" class_code are considered as new transcirpt
	next unless grep { $class_code eq $_ } ("j", "i", "u", "x");

	# if the transcript is predicted as lncRNA, then skip it in new transcript annotation
	$trans_id = (split /\|/, $trans_id)[1]; 
	next if $lnc{$trans_id};

	# stastics the transcript number of each class_code 
	$summary{$class_code}++;

	# get reference transcript id
	my $ref_trans_id = $ref_id eq "-" ? "-" : (split /\|/, $ref_id)[1];

	$novel{$trans_id}{"ref_id"} = $ref_trans_id;
	$novel{$trans_id}{"class_code"} = $class_code;

}
close TRACK;

open SUMMARY,">$out_dir/newTranscript.stat.txt";
print SUMMARY join("\t","Class_code","Number"),"\n";
print SUMMARY join("\n", map { join("\t", $_, $summary{$_} || 0)} keys %summary)."\n";
close SUMMARY;
`Rscript $Bin/obtainNewTranscript.r $out_dir/newTranscript.stat.txt $out_dir`;

open GTF, $gtf or die $!;
open OUT,">$out_dir/newTranscript.tmp" or die $!;
open OUTGTF,">$out_dir/newTranscript.gtf" or die $!;
while(<GTF>){
	chomp;
	my @c=split /\t/;
	my ($trans_id) = $c[8] =~ /transcript_id \"(\S+)\";/;
	
	if($novel{$trans_id}){
		if($c[2] eq "transcript"){
			print OUT join("\t",$trans_id, $c[0]."[".$c[6]."]".$c[3]."-".$c[4], $novel{$trans_id}{"ref_id"}, $novel{$trans_id}{"class_code"}),"\n";
		}
		print OUTGTF $_."\n";
	}
}
close OUT;
close OUTGTF;

# abstract new transcript fasta for annotation
`$PATH_IN_ENV->{'gffread'} $out_dir/newTranscript.gtf -g $dna -w $out_dir/newTranscript.fasta`;

sub sum {
	my $sum=0;
	map {$sum+=$_} @_;
	return $sum;
}
################################################
##USAGE
################################################
sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -dna reference.fa -gtf ref_merged.annotated.gtf -track ref_merged.tracking [-lnc lncRNA.gtf -o outputdir]
Options:
        -dna <file>	reference.fa, forced
	-gtf <file>	ref_merged.annotated.gtf, forced
	-track <file>	ref_merged.tracking, forced
	-lnc <file>	lncRNA.gtf, optional, if -lnc is offered, lncRNA transcript will not be recorded as new transcript
        -o <dir>        output directory, optional, default "./"
        -h|help         help
USAGE
        print $usage;
        exit;
}
