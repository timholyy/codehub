#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($dir_circRNA_mRNA,$file_list,$file_circRNA_info);
GetOptions(
                "OD=s"=>\$dir_circRNA_mRNA,
                "FL=s"=>\$file_list,
                "CI=s"=>\$file_circRNA_info,
            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_circRNA_mRNA> -FL <file_list> -CI <file_circRNA_info>
		<-OD> out directory for circRNA_mRNA
		<-FL> list file or enrichment,contain: name and file of list
		<-CI> circRNA.info

USAGE

die $usage unless($dir_circRNA_mRNA and $file_list and $file_circRNA_info);

&OutDir($dir_circRNA_mRNA);
&OutDir("$dir_circRNA_mRNA/gene");

my $source=&SOURCE($file_circRNA_info);

my $source_list=&DE_list($file_list,$source);
my %source_list=%{$source_list};

foreach my $name (keys %source_list) {
	open R,">$dir_circRNA_mRNA/gene/$name";
	foreach my $gene (sort(keys %{$source_list{$name}})) {
		$gene=~s/\s.*//g;
		print R "$gene\n";
	}
	close R;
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
				$source_list{$name}{$gene}=1;
			}
		}
	}
	return(\%source_list);
}



sub SOURCE{
	my $file_circRNA_info=$_[0];
	my %source;

	print "[][][] $file_circRNA_info\n";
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
		my ($circRNA,$gene)=(split("\t",$_))[0,1];
		map {if($_ ne "NA"){$source{$circRNA}{$_}=1}} (split(";",$gene));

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
