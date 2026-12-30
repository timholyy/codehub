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
my ($unigene,$nr,$go,$kegg,$nog,$swiss,$pfam,$dOut);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"u:s"=>\$unigene,
				"n:s"=>\$nr,
				"g:s"=>\$go,
				"k:s"=>\$kegg,
				"e:s"=>\$nog,
				"s:s"=>\$swiss,
				"p:s"=>\$pfam,
				) or &USAGE;
&USAGE unless ($unigene and $nr and $go and $kegg and $nog and $swiss and $dOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
my %annotation;
open NR,$nr or die $!;
while (<NR>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	$lines[0]=~s/^(\S+).*/$1/;
	$annotation{$lines[0]}{"nr"}||=$lines[6];
}

open (GO,$go)or die $!;
while (<GO>) {
	chomp $_;
	next if(/^$/);
	my $name=(split "\t",$_)[0];
	my @gos=$_=~/(GO:\d+)/g;
	map{$annotation{$name}{"go"}{$_}=1}@gos;
}
close GO;
open (KEGG,$kegg)or die $!;
while (<KEGG>) {
	chomp $_;
	next if(/^$/);
	next if(/^#/);
	my @lines=split /\s+/,$_;
	
	$annotation{$lines[0]}{"ko"}=$1 if(defined $lines[1] && $lines[1]=~/(K\d{5})/);

}
close KEGG;
open (NOG,$nog)or die $!;
while (<NOG>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	$annotation{$lines[0]}{"mem"}=$lines[1]||'-';
	$annotation{$lines[0]}{"fun"}=$lines[2]||'-';
}
open SWISS,"$swiss" or die $!;
while (<SWISS>) {
	chomp $_;
	my @lines=split "\t",$_;
	$lines[0]=~s/\s.*//;
	$annotation{$lines[0]}{"swiss"}||=$lines[6] ;
}
close SWISS;

if (defined $pfam and -f $pfam) {
	open PFAM,$pfam;
	while (<PFAM>) {
		chomp $_;
		next if(/^#/||/^\s*$/);
		my @lines=split /\s+/,$_;
		$lines[0]=~s/\.p\d+$//;
		$lines[5]=~s/\.\d+//;
		$annotation{$lines[0]}{"pfam"}{$lines[5]}=1;
	}
}



open OUT,">$dOut/Annotation.result.xls";
$/=">";
open IN,$unigene or die $!;
if (defined $pfam and -f $pfam) {
	print OUT join("\t","ID","Length","GO","KEGG","PFAM","eggNOG","eggNOG_Category","Swissprot","NR"),"\n";
}else{
	print OUT join("\t","ID","Length","GO","KEGG","eggNOG","eggNOG_Category","Swissprot","NR"),"\n";
}

my ($name,$len,$go_ann,$kegg_ann,$ec,$nog_mem,$nog_fun,$nr_ann,$swiss_ann,$pfam_ann);
while (<IN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\n",$_;
	$name=shift @lines;
	$name=~s/ .*//;
	$len=length(join "",@lines);
	$go_ann=join(";",keys %{$annotation{$name}{"go"}});
	$kegg_ann=$annotation{$name}{"ko"}||'-';
	$nog_mem=$annotation{$name}{"mem"}||'-';
	$nog_fun=$annotation{$name}{"fun"}||'-';
	$nr_ann=$annotation{$name}{"nr"}||"-";
	$swiss_ann=$annotation{$name}{"swiss"}||"-";
	$pfam_ann=join(";",keys %{$annotation{$name}{"pfam"}})||'-';	

	if (defined $pfam and -f $pfam) {
		print OUT $name,"\t",$len,"\t",$go_ann||'-',"\t",$kegg_ann,"\t",$pfam_ann,"\t",$nog_mem||'-',"\t",$nog_fun||'-',"\t",$swiss_ann,"\t",$nr_ann,"\n";
	}else{
		print OUT $name,"\t",$len,"\t",$go_ann||'-',"\t",$kegg_ann,"\t",$nog_mem||'-',"\t",$nog_fun||'-',"\t",$swiss_ann,"\t",$nr_ann,"\n";
	}

}

`perl $Bin/Stat_Annotation.pl -i $dOut/Annotation.result.xls  -o $dOut `;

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
		-o <dir>	output file,optional
		-u <unigene.fa>
		-n <nr/table>
		-g <b2g_result>
		-k <ko.txt>
		-e <eggNOG.result>
		-s <swissprot/table>

		-h		help

USAGE
	print $usage;
	exit;
}
