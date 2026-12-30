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
# GetOptions
# ------------------------------------------------------------------
my ($bg,$list,$org,$path_db,$dOut,$title);

GetOptions(
				"help|?" =>\&USAGE,
				"bg:s"=>\$bg,
				"l:s"=>\$list,
				"org:s"=>\$org,
				"k_db:s"=>\$path_db,
				"o:s"=>\$dOut,
				"title:s"=>\$title,
				) or &USAGE;
&USAGE unless ($list and $bg and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut;

my $total_gene=0;my $list_gene=0;
$path_db||=$Bin."/PathwayDB/ko";
$org||="ko";

my $org_path=$path_db."/Pathway/$org";
my $coord_db=$path_db."/coord_info";
my $picture_path=$path_db;
my $pathwayTOKO=$path_db."/pathwayToKO";
my $pathway_level=$path_db."/pathway_level";

my %kegg;
my %gene;
my %level;

open BG,$bg or die $!;
#print "1\n";
while (<BG>) {
	chomp $_;
	my @lines=split "\t",$_;
	next if($lines[1] eq "-");
	$kegg{$lines[1]}{$lines[0]}=1;
	$gene{$lines[0]}{$lines[1]}=1;
	$total_gene++;
}
close BG;
my %list;
open LIST,$list or die $!;
#print "2\n";
while (<LIST>) {
	chomp $_;
	next unless(exists $gene{$_});
	$list{$_}=1;
	$list_gene++;
}
close LIST;

open PATH,"$org_path" or die $!;
#print "3\n";
my %pathway;
while (<PATH>) {
	chomp $_;
	my @lines=split "\t",$_;
#	$lines[0]=~s/path:map/$org/;
	if(length($org) < 5){
		$lines[0]=~s/path:map/$org/;
	}else{
		$lines[0]=~s/path:map/ko/;
	}
	$pathway{$lines[0]}=$lines[1];
}
#print Dumper(\%pathway);
close PATH;
open PTK,"$pathwayTOKO" or die $!;
#print "4\n";
my %path2k;
while (<PTK>) {
	chomp $_;
	my @lines=split "\t",$_;
	if(length($org) < 5){
		$lines[0]=~s/ko/$org/;
	}

	next unless(exists $pathway{$lines[0]});
	%{$path2k{$lines[0]}{$lines[1]}}=%{$kegg{$lines[1]}} if(exists $kegg{$lines[1]});
}
close PTK;
#print Dumper(%path2k);die;

my %total_pathway_gene;
my %DE_pathway_gene;

foreach my $ko (keys %path2k) {
		foreach my $kegg_id (keys %{$path2k{$ko}}){
			foreach my $gene_id (keys %{$path2k{$ko}{$kegg_id}}){
				next if (exists $total_pathway_gene{$gene_id});
				$total_pathway_gene{$gene_id}=1;

				$DE_pathway_gene{$gene_id}=1 if exists  $list{$gene_id};
			}
		}
}
my $total_pathway_gene_num=scalar(keys %total_pathway_gene);
my $DE_pathway_gene_num=scalar(keys %DE_pathway_gene);

open LEVEL,$pathway_level or die $!;

while (<LEVEL>) {
	chomp $_;
	next if($_=~/^$/);
	my @lines=split "\t",$_;
	if(length($org) < 5){
		$lines[0]=$org.$lines[0];
	}else{
		$lines[0]="ko".$lines[0];
	}
	$level{$lines[0]}{"level1"}=$lines[1];
	$level{$lines[0]}{"level2"}=$lines[2];
}
close LEVEL;

open OUT,">$dOut/kegg_step1" ;
print OUT join("\t","pathwayID","pathway","Level1","Level2","k","M","list","total","gene"),"\n";
foreach my $ko (keys %path2k) {
	
	my %geneINpath;
	my %listINpath;
	map {%geneINpath=(%geneINpath,%{$path2k{$ko}{$_}})}keys %{$path2k{$ko}};
	my $total_inpath_num=scalar(keys %geneINpath);
	map{$listINpath{$_}=1 if(exists $list{$_})}keys %geneINpath;
	my $list_inpath_num=scalar(keys %listINpath);
	next unless($list_inpath_num > 0);
	print OUT join("\t",$ko,$pathway{$ko},$level{$ko}{"level1"},$level{$ko}{"level2"},$list_inpath_num,$total_inpath_num,$DE_pathway_gene_num,$total_pathway_gene_num,join(";",keys %listINpath)||'-'),"\n";
}

close OUT;


#`Rscript $Bin/enrich.r $dOut/kegg_step1 $dOut/ $title`;




# use Statistics::useR;
#
#my $newdata = readTable $fOut, "\t";
#my $rvar =Statistics::RData->new("data"=>$newdata,'name'=>'df');
#my $cmd='df$pavlue<-phyper(df$k-1,df$M, df$total-df$M,df$gene , lower.tail=FALSE);df$FDR <- p.adjust(df$pvalue,method="fdr");df';
#my $res=eval_R($cmd);
#print Dumper($res->getValue()), "\n";
#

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
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-i1 <file>	read 1 file,fastq format,forced

		-i2 <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
