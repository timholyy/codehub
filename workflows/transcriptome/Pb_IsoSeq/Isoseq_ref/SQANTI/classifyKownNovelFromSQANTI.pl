#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Digest::MD5 qw(md5_hex);

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--classification', '-c', required => 1, type => "Scalar", help => "sqanti classification file ");
$arguments -> add_arg('--sequence', '-s', required => 1, type => "Scalar", help => "isoseq transcript sequence");
$arguments -> add_arg('--refgtf', '-r', required => 1, type => "Scalar", help => "reference gtf, kown gene treat as protein_coding if no gene_biotype tag ");
$arguments -> add_arg('--annotation', '-a', required => 1, type => "Scalar", help => "Annotation file for kown gene");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "output directory ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################

my @remain_regoin=("isoform",
"chrom",
"strand",
"length",
"exons",
"structural_category",
"associated_gene",
"associated_transcript",
"ref_length",
"ref_exons",
"diff_to_TSS",
"diff_to_TTS",
"diff_to_gene_TSS",
"diff_to_gene_TTS",
"subcategory",
"RTS_stage",
"all_canonical",
"min_sample_cov",
"min_cov",
"min_cov_pos",
"sd_cov",
"bite",
"perc_A_downstream_TTS",
"seq_A_downstream_TTS",
"polyA_motif",
"polyA_dist",
);


my $outdir=$opt->out;
mkdir $outdir unless(-d $outdir);

my %gene_biotype=&get_gene_biotype($opt->refgtf);
my %annotation=&get_gene_annotation($opt->annotation);
my %classification=&get_sqanti_classification($opt->classification);


$/=">";
open FA,$opt->sequence or die $!;
open NEWCLASS,">$outdir/classification.xls";
open NOVELSEQ,">$outdir/NovelGene_transcript.fasta";
open KOWNSEQ,">$outdir/KownGene_trancript.fasta";
open KOWNANN,">$outdir/KownGene_trancript.annotation.txt";

print NEWCLASS join("\t",@remain_regoin[0..6],"gene_biotype",@remain_regoin[7..$#remain_regoin ]),"\n";

print KOWNANN join("\t","isoform","associated_gene","associated_transcript",@{$annotation{"heads"}}),"\n";

print Dumper(\@remain_regoin),"\n";
while (<FA>) {
	chomp $_;
	next if $_!~/\S/;
	my @lines=split "\n",$_;
	my ($name)=$lines[0]=~/^(\S+)/;
	if ($classification{$name}{"associated_gene"}=~/^novel/||$classification{$name}{"structural_category"} eq "fusion" || $classification{$name}{"structural_category"} eq "genic_intron") {
		print NOVELSEQ ">",$_ ;
	}else{
		print KOWNSEQ ">",$_ ;
		print KOWNANN join("\t",$name,$classification{$name}{"associated_gene"},$classification{$name}{"associated_transcript"},map{$annotation{$classification{$name}{"associated_gene"}}{$_}||"-"}@{$annotation{"heads"}}),"\n";
	}
	print NEWCLASS join("\t",$name,(map{$classification{$name}{$_}}@remain_regoin[1..6]),$gene_biotype{$classification{$name}{"associated_gene"}}||"-" ,(map{$classification{$name}{$_}}@remain_regoin[7..25]) ),"\n";
}





sub get_gene_biotype{
	my ($gtf)=@_;
	my %gene_biotype;
	open GTF,$gtf;
	while (<GTF>) {
		chomp $_;
		next if $_!~/\S/|| $_=~/^#/;
		my @lines=split "\t",$_;
		next unless($lines[2] eq "gene");
		my ($gene)=$_=~/gene_id \"(\S+)\"/;
		my ($biotype)=$_=~/gene_biotype \"(\S+)\"/;
		$gene_biotype{$gene}=$biotype;
	}
	close GTF;
	return %gene_biotype;

}

sub get_gene_annotation{
	my ($annotation)=@_;
	my %annotation;
	open ANN,$annotation;
	my $head=<ANN>;
	chomp $head;
	my @heads=split "\t",$head;
	$annotation{"heads"}=[@heads[6..$#heads] ];
	while (<ANN>) {
		chomp $_;
		next if $_!~/\S/ || $_=~/^#/;
		my @lines=split "\t",$_;
		for (my $i=1;$i<@lines ;$i++) {
			$annotation{$lines[0]}{$heads[$i]}=$lines[$i]
		}
	}
	close ANN;
	return %annotation;

}
sub get_sqanti_classification{
	my ($classification)=@_;
	my %classify;
	open CLASSI,$classification;
	my $head=<CLASSI>;
	chomp $head;$head=~s/\r//;
	my @heads=split "\t",$head;
	map{$classify{"heads"}{$_}=1}@heads;
	while (<CLASSI>) {
		chomp $_;
		$_=~s/\r//g;
		next if $_!~/\S/ || $_=~/^#/;
		my @lines=split "\t",$_;
		for (my $i=1;$i<@lines ;$i++) {
			$classify{$lines[0]}{$heads[$i]}=$lines[$i];
		}
#		print Dumper(\$classify{$lines[0]}),"\n";die;
	}
	close CLASSI;
	return %classify;

}

#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
