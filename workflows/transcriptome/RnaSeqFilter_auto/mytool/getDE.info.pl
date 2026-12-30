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
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($indir,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"o:s"=>\$outdir,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
my %groups;
my %fpkm;
mkdir $outdir unless (-d $outdir);

open (my $group,"$indir/04_DEG/DESeq/group.txt") or die $!;
while (<$group>) {
	chomp;
	my ($g,$s)=split/\t/;
	push @{$groups{$g}},$s;
}

open (my $fpkm,"$indir/03_Expression/unigene.fpkm.xls") or die $!;

chomp(my $head=<$fpkm>);
my @head=split/\t/,$head;
while (<$fpkm>) {
	chomp;
	my @list=split/\t/;
	map {$fpkm{$list[0]}{$head[$_]}=$list[$_]} (1..$#list);
}

my @de_result=glob "$indir/04_DEG/DESeq/Result/*_results";
for my $result (@de_result) {
	my $filename=basename $result;
	my ($g1,$g2)=$filename=~/\.(.*?)_vs_(.*?)\./;

	my %go_enrichment;
	my %kegg_enrichment;

	@{$groups{$g1}}=sort {$a cmp $b} @{$groups{$g1}};
	@{$groups{$g2}}=sort {$a cmp $b} @{$groups{$g2}};

	open (my $go_rich,"$indir/05_Enrichment/$g1\_vs_$g2/GO_enrichment.xls") or die $!;
	chomp(my $go_rich_head=<$go_rich>);
	my @go_rich_head=split/\t/,$go_rich_head;
	while (<$go_rich>) {
		chomp;
		my @list=split/\t/;
		for my $gene ((split/,/,$list[9]),(split/,/,$list[10])) {
			map {push @{$go_enrichment{$gene}{$go_rich_head[$_]}},$list[$_]} (0..2);
		}
	}

	open (my $kegg_rich,"$indir/05_Enrichment/$g1\_vs_$g2/KEGG_enrichment.xls") or die $!;
	chomp(my $kegg_rich_head=<$kegg_rich>);
	my @kegg_rich_head=split/\t/,$kegg_rich_head;
	while (<$kegg_rich>) {
		chomp;
		my @list=split/\t/;
		for my $gene ((split/,/,$list[11]),(split/,/,$list[12])) {
			map {push @{$kegg_enrichment{$gene}{$kegg_rich_head[$_]}},$list[$_]} (0..3,12);
		}
	}

	open (my $fin,$result) or die $!;
	open (my $fout,">$outdir/$g1\_vs_$g2.all.info.txt") or die $!;
	chomp(my $head=<$fin>);

	my $g1_samples=join("\t",@{$groups{$g1}});
	my $g2_samples=join("\t",@{$groups{$g2}});

	my @go_out_head=qw(Category GO.ID Term);
	my @kegg_out_head=qw(PathwayID Pathway Level1 Level2);
	print $fout "$head\t$g1_samples\t$g2_samples\t".join("\t",@go_out_head)."\t".join("\t",@kegg_out_head)."\n";

	while (<$fin>) {
		chomp;
		my @list=split/\t/;
		my $g1_fpkm=join("\t",map {$fpkm{$list[0]}{$_}} @{$groups{$g1}});
		my $g2_fpkm=join("\t",map {$fpkm{$list[0]}{$_}} @{$groups{$g2}});

		print $fout "$_\t";
		print $fout "$g1_fpkm\t$g2_fpkm";

		if (!$kegg_enrichment{$list[0]} && !$go_enrichment{$list[0]}) {
			print $fout "\n";
		}elsif (!$kegg_enrichment{$list[0]} && $go_enrichment{$list[0]}) {

			my $go_enrichment_str=join("\t",map {join ";",@{$go_enrichment{$list[0]}{$_}}} @go_out_head);
			print $fout "\t$go_enrichment_str\n";

		}elsif ($kegg_enrichment{$list[0]} && !$go_enrichment{$list[0]}) {

			my $kegg_enrichment_str=join("\t",map {join ";",@{$kegg_enrichment{$list[0]}{$_}}} @kegg_out_head);
			print $fout "\t\t\t\t$kegg_enrichment_str\n";

		}else{

			my $go_enrichment_str=join("\t",map {join ";",@{$go_enrichment{$list[0]}{$_}}} @go_out_head);
			my $kegg_enrichment_str=join("\t",map {join ";",@{$kegg_enrichment{$list[0]}{$_}}} @kegg_out_head);
			print $fout "\t$go_enrichment_str\t$kegg_enrichment_str\n";

		}
	}
	`bsub.sh tr_$g1\_$g2 \"perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib/Tools/write_excel/write_excel.pl -i $outdir/$g1\_vs_$g2.all.info.txt -o $outdir/$g1\_vs_$g2.all.info.xlsx\"`;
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
