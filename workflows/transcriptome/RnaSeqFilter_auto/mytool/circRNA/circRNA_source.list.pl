#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($dir_circRNA_mRNA,$file_list,$file_circRNA_info,$anno,$gtf);
GetOptions(
                "OD=s"=>\$dir_circRNA_mRNA,
                "FL=s"=>\$file_list,
                "CI=s"=>\$file_circRNA_info,
				"a:s"=>\$anno,
				"g:s"=>\$gtf,
            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_circRNA_mRNA> -FL <file_list> -CI <file_circRNA_info>
		<-OD> out directory for circRNA_mRNA
		<-FL> list file or enrichment,contain: name and file of list
		<-CI> circRNA.info
		<-a> Annotation.xls

USAGE

die $usage unless($dir_circRNA_mRNA and $file_list and $file_circRNA_info);

&OutDir($dir_circRNA_mRNA);
&OutDir("$dir_circRNA_mRNA/Enrichment");

my $source=&SOURCE($file_circRNA_info);
my ($anno_result,$anno_head)=&ANNOTATION($anno);
my %anno_result=%{$anno_result};
my $source_list=&DE_list($file_list,$source);
my %source_list=%{$source_list};

my %gene_info;

open (IN,"$gtf");
while (<IN>) {
	chomp;
	next if (/^#/);
	my @list=split/\t/;
	if ($list[2] eq "gene") {
		my ($gene_id)=$list[8]=~/gene_id \"(.*?)\"/;
		$gene_info{$gene_id}=join("\t",@list[0,3,4,6]);
	}
}

foreach my $name (keys %source_list) {
	&OutDir("$dir_circRNA_mRNA/Enrichment/$name");
	open R,">$dir_circRNA_mRNA/Enrichment/$name/gene.xls";
	print R "circBase_ID\tID\tSourceGene\t$anno_head\n";
	foreach my $circrna (sort(keys %{$source_list{$name}})) {
		for my $gene (keys %{$source_list{$name}{$circrna}}) {
			$gene=~s/\s.*//g;
			my @anno_head=split/\t/,$anno_head;
			if (!$anno_result{$gene}) {
				$anno_result{$gene}||=join("\t", $gene_info{$gene}, map {"-"} @anno_head[4..$#anno_head]);
			}
			$anno_result{$gene}||=join("\t", map {"-"} @anno_head[0..$#anno_head]);
			print R "$source_list{$name}{$circrna}{$gene}\t$circrna\t$gene\t$anno_result{$gene}\n";
		}
	}
	close R;
	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T06/zhangxq/mytool/write_excel.pl -i $dir_circRNA_mRNA/Enrichment/$name/gene.xls -o $dir_circRNA_mRNA/Enrichment/$name/gene.xlsx`;
}

sub ANNOTATION {
	my $file=shift;
	open (IN,"$file");
	chomp(my $head=<IN>);
	my @head=split/\t/,$head;
	$head=join("\t",@head[1..$#head]);
	my %anno_reult;
	while (<IN>) {
		chomp;
		my @list=split/\t/;
		$anno_result{$list[0]}=join("\t",@list[1..$#list]);
	}
	return(\%anno_result,$head);
}

sub DE_list{
	my ($file_list,$source)=@_;
	my %source=%{$source};
	my %DEcircRNA_list;
	open F,"$file_list";
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($name,$list)=split("\t",$_);
		open FL,$list;
		while (<FL>) {
			next unless(/\S/);
			next if(/^\#/);
			chomp;
			$DEcircRNA_list{$name}{$_}=1;
		}
		close FL;
	}
	close F;

	my %source_list;
	foreach my $name (sort(keys %DEcircRNA_list)) {
		foreach my $circRNA (sort(keys %{$DEcircRNA_list{$name}})) {
			foreach my $gene (keys %{$source{$circRNA}}) {
				$source_list{$name}{$circRNA}{$gene}=$source{$circRNA}{$gene};
			}
		}
	}
	return(\%source_list);
}



sub SOURCE{
	my $file_circRNA_info=$_[0];
	my %source;

	if($file_circRNA_info=~/gz/){
		open F,"gunzip -dc $file_circRNA_info|";
	}else{
		open F,"$file_circRNA_info";
	}
	while (<F>) {
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		next if(/^name\s/);
		next if(/^miRNA\s/);

		my ($circRNA,$gene,$circbase_id)=(split("\t",$_))[0,1,10];
		$circbase_id||="-";
		map {if($_ ne "NA"){$source{$circRNA}{$_}=$circbase_id}} (split(";",$gene));

	}
	close F;
	return(\%source);
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system($sys)};
}
