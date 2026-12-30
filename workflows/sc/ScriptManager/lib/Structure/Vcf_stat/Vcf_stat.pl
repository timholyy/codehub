#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
my $BEGIN_TIME=time();
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$gtf,$dOut);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$dOut,
	"gtf:s"=>\$gtf,
	"i:s"=>\$fIn,
) or &USAGE;
&USAGE unless ($fIn);
$dOut ||= ".";
mkdir $dOut unless(-d $dOut);

my %gtf;
if($gtf){
	open GTF,$gtf or die $!;
	while(<GTF>){
		chomp;
		next if /#/;
		my @c=(split /\t/)[2,0,3,4,8];
		next unless $c[0] eq "gene";
		my ($gene_id)=$c[4] =~/gene_id \"(\S+)\"/;
		my ($gene_name)=$c[4] =~/gene_name \"(\S+)\"/;
		$gtf{$gene_id}{"genename"}=$gene_name || "-";
		$gtf{$gene_id}{"chr"}=$c[1];
		$gtf{$gene_id}{"start"}=$c[2];
		$gtf{$gene_id}{"end"}=$c[3];
	}
	close GTF;
}

open VCF,$fIn or die $!;
open SNP,">$dOut/snp.xls";
open INDEL,">$dOut/indel.xls";
my @samples;
my %ts_tv;
my %indel_stat;
my %snp_stat;
while (<VCF>) {
	chomp $_;
        next if(/^$/);
        next if /^\#\#/;	
        if(/^\#CHROM/){
		(undef,undef,undef,undef,undef,undef,undef,undef,undef,@samples)=split /\t/;
		if($gtf){
			print SNP join("\t","CHROM","POS","REF/ALT",@samples,"GENE_ID","GENE_NAME"),"\n";
			print INDEL join("\t","CHROM","POS","REF/ALT",@samples,"GENE_ID","GENE_NAME"),"\n";
			next;
		}else{
			print SNP join("\t","CHROM","POS","REF/ALT",@samples),"\n";
	                print INDEL join("\t","CHROM","POS","REF/ALT",@samples),"\n";
		}
		next;
        }
        my ($chr,$pos,undef,$ref,$alt,undef,undef,undef,undef,@samplesinfo)=split /\t/;

	#variant on which gene
	my $gene_id;
	my $gene_name;
	if($gtf){
		foreach my $gene (grep{ $gtf{$_}{"chr"} eq $chr } keys %gtf){
			#print $gene."\t".$gtf{$gene}{"start"}."\t".$gtf{$gene}{"end"}."\n";
			if($gtf{$gene}{"start"} <= $pos and $gtf{$gene}{"end"} >= $pos){
				$gene_id .=$gene.",";
				$gene_name .=$gtf{$gene}{"genename"}.",";
			}
		}
		$gene_id=~s/,$// if $gene_id;
		$gene_name=~s/,$// if $gene_name;
	}

	my @depth;
	my @type;
        foreach my $info (@samplesinfo){
		my ($GT,$RD,$AD)=(split /:/,$info)[0,4,5];
		$RD||=0;
		$AD||=0;
		my @GT=split /\//,$GT;
		
		#homo or heter
		if((grep {$_ eq "0" } @GT) < @GT and (grep {$_ eq "." } @GT) < @GT){
			if(grep {$_ ne $GT[0]} @GT){
				push @type,"Hete";
			}else { push @type,"Homo"; }
		}else{  push @type,"NA"; }
		push @depth,$RD."/".$AD;
        }

	#indel or snp
        my @varbases=split /,/,$ref.",".$alt;
	if(grep {length($_)>1} @varbases){
		if($gtf){
			print INDEL join("\t",$chr,$pos,$ref."/".$alt,@depth,$gene_id||"-",$gene_name||"-"),"\n";
		}else{
			print INDEL join("\t",$chr,$pos,$ref."/".$alt,@depth),"\n";
		}
		map { $indel_stat{ $samples[$_] }{ $type[$_] }++ } (0..$#samples);
	}else{
		if($gtf){
			print SNP join("\t",$chr,$pos,$ref."/".$alt,@depth,$gene_id||"-",$gene_name||"-"),"\n";
		}else{
			print SNP join("\t",$chr,$pos,$ref."/".$alt,@depth),"\n";
		}
		map { $snp_stat{ $samples[$_] }{ $type[$_] }++ } (0..$#samples);
		my @alt=split /,/,$alt;
		map { $ts_tv{ join("/",sort($ref,$_)) }++ } @alt;
	}
}
close VCF;
close SNP;
close INDEL;

open STAT,">$dOut/result.stat.txt";
print STAT "Snp:\nSample\tHomo\tHete\tTotal\n";
foreach my $s (sort {$a cmp $b} keys %snp_stat) {
	$snp_stat{$s}{"Homo"}||=0;
	$snp_stat{$s}{"Hete"}||=0;
	print STAT join("\t",$s,$snp_stat{$s}{"Homo"},$snp_stat{$s}{"Hete"},$snp_stat{$s}{"Homo"}+$snp_stat{$s}{"Hete"}),"\n";
}

print STAT "\nIndel:\nSample\tHomo\tHete\tTotal\n";
foreach my $s (sort {$a cmp $b} keys %indel_stat) {
	$indel_stat{$s}{"Homo"}||=0;
	$indel_stat{$s}{"Hete"}||=0;
	print STAT join("\t",$s,$indel_stat{$s}{"Homo"},$indel_stat{$s}{"Hete"},$indel_stat{$s}{"Homo"}+$indel_stat{$s}{"Hete"}),"\n";
}

print STAT "\nTs/Tv:\nGenetype\tNumber\n";
foreach my $type (sort keys %ts_tv) {
	print STAT $type,"\t",$ts_tv{$type},"\n";
}
my $ts=($ts_tv{"C/T"}+$ts_tv{"A/G"})||0;
my $tv=($ts_tv{"A/T"}+$ts_tv{"C/G"}+$ts_tv{"A/C"}+$ts_tv{"G/T"})||0;
print STAT "Transition (Ts)\t",$ts,"\n";
print STAT "Transversion (Tv)\t",$tv,"\n";
print STAT "Ts/Tv ratio\t",$ts/$tv,"\n";

`Rscript $Bin/variant_stat.r $dOut/result.stat.txt $dOut`;
#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
 Description:	
       Usage:
		Options:
		-i <file>	input file,vcf format,forced

		-gtf <file>	reference gtf file, optional

		-o <file>	output file,optional,default "."

		-h		help

USAGE
	print $usage;
	exit;
}
