#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use PerlPackage::gtf_parser::gtf_parser;
use Getopt::Long;
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my ($merged_gtf, $anno_gtf, $dna,$species, $out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "s:s"=>\$species,
	"dna:s"=>\$dna,
        "merged_gtf:s"=>\$merged_gtf,
	"anno_gtf:s" =>\$anno_gtf,
);
&USAGE unless (@ARGV && $merged_gtf && $dna && $anno_gtf && $species);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);
mkdir $out_dir."/tmp" unless (-d $out_dir."/tmp");

my %samples;
my @samples;
foreach my $argv (@ARGV){
        my ($sample,$gtf)=split /:/,$argv;
        $samples{$sample}=$gtf;
        push @samples,$sample;
}

#gtf contain all known and novel transcripts
my $gtf_line=join(" ",map {$samples{$_}} @samples);
#`$PATH_IN_ENV->{'stringtie'} --merge -G $gtf -o $out_dir/merged.gtf $gtf_line`;

#compare known trascripts and  all transcripts
#`$PATH_IN_ENV->{'gffcompare'} -r $gtf -s $dna -o $out_dir/tmp/ref_merged $out_dir/merged.gtf`;

#compare all samples transcripts and all transcripts
system("$PATH_IN_ENV->{'gffcompare'} -r $merged_gtf -s $dna -o $out_dir/tmp/merged_sample $gtf_line");
print "$PATH_IN_ENV->{'gffcompare'} -r $merged_gtf -s $dna -o $out_dir/tmp/merged_sample $gtf_line","\n";
#my $parser=gtf_parser->new(file=>"$out_dir/tmp/ref_merged.annotated.gtf");
my $parser = PerlPackage::gtf_parser::gtf_parser->new(file=>$anno_gtf);
my %pass;
my %stat;
while( my $transcript=$parser->next_transcript() ){
	#step1: select transcripts with length more than 200bp, exon number more than 2 
	if ($species eq "plant"){
		next if $transcript->{"end"}-$transcript->{"start"}+1 <= 200 or $transcript->{"strand"} eq ".";
	}else{
	next if $transcript->{"end"}-$transcript->{"start"}+1 <= 200 or $transcript->filter_children(lt => 2, type => "exon") or $transcript->{"strand"} eq ".";
	}
	$stat{"step1"}++;
	#step2: class_code belong to intergenic(u) or intronic(i) or  anti-sense(x)
	next if !$transcript->filter_feature(attrs=>{class_code=>"x"}) 
		and !$transcript->filter_feature(attrs=>{class_code=>"u"})
		and !$transcript->filter_feature(attrs=>{class_code=>"j"})
		and !$transcript->filter_feature(attrs=>{class_code=>"o"})
		and !$transcript->filter_feature(attrs=>{class_code=>"i"});
	$stat{"step2"}++;
	$pass{$transcript->{"transcript_id"}}=1;
}

#select transcripts with min coverage > 3 and obtain potential lncRNA gtf
my %potential;
foreach my $sample (@samples){
	my %origin_id;
	my $gtf_dir=dirname($samples{$sample});
	open TMAP,"$gtf_dir/merged_sample.$sample.gtf.tmap" or die $!;
	while(<TMAP>){
		chomp;
		next if /ref_gene_id/;
		my ($ref_id,$cov)= (split /\t/)[1,8]; ##cov是第九列，列名是错的，多了一个制表符
		#$origin_id{$trans}=1 if $cov >= 3;
		$potential{$ref_id}=1 if $cov >= 3 and $pass{$ref_id};
	}
	close TMAP;
	
#	open REFMAP,"$gtf_dir/merged_sample.$sample.gtf.refmap" or die $!;
#	while(<REFMAP>){
#		chomp;
#		next if /ref_gene_id/;
#		my ($ref_id,$query_id)=(split /\t/)[1,3];
#		my @query_id=map {(split /\|/,$_)[1]} split /,/,$query_id;
#		my @cov_over3=grep { $origin_id{$_} } @query_id; #if coverage of only one trans in query_id is over 3, ref_id pass
#		$potential{$ref_id}=1 if @cov_over3 and $pass{$ref_id};
#	}
#	close REFMAP;
}

$stat{"step3"}=keys %potential;
open GTF, $merged_gtf or die $!;
open OUT, ">$out_dir/potential_lncRNA.gtf";
my %gtf;
while(<GTF>){
	chomp;
	next if /#/;
	my @c=split /\t/;
	my ($trans_id)=$c[8]=~/transcript_id \"(\S+)\";/;
	print OUT $_."\n" if $potential{$trans_id};
}
close GTF;
close OUT;

open STAT,">$out_dir/potential_lncRNA.filter_stat.txt";
foreach my $step (sort keys %stat){
	print STAT "$step\t$stat{$step}\n";
}
close STAT;

`$PATH_IN_ENV->{'gffread'} $out_dir/potential_lncRNA.gtf -g $dna -w $out_dir/potential_lncRNA.fasta`;
#`mv $out_dir/ref_merged.merged.gtf.refmap $out_dir/tmp` if (-f "$out_dir/ref_merged.merged.gtf.refmap");
#`mv $out_dir/ref_merged.merged.gtf.tmap $out_dir/tmp` if (-f "$out_dir/ref_merged.merged.gtf.tmap");

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
##########################################
### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Choose potential lncRNA satisfying a series prerequisite and generate gtf and fasta file for potential lncRNA
Usage:perl $0 -merged_gtf merged.gtf -anno_gtf ref_merged.annotated.gtf sample1:sample1.gtf sample2:sample2.gtf ... -dna reference.fa [-o outdir]
Options:
        -merged_gtf <file>	merged.gtf, forced
	-anno_gtf <file>	ref_merged.annotated.gtf
	-dna <file>		reference.fa,forced
        -o <dir>		outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
