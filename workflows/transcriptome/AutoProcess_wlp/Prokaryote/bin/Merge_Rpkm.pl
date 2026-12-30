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


if(@ARGV == 0)  {
    print "perl $0 RPKM_file outfile\n";
	exit;
}
my ($list,$file,$out)=@ARGV;
my ($all_RPKM,$samples)=&File($file);

my %list;
open L,$list;
while(<L>){
	next unless(/\S/);
	chomp;
	$list{$_}=1;
}
close L;


my %all_RPKM=%{$all_RPKM};
my %all_RPKM_r;
foreach my $sample (@{$samples}) {
	foreach my $name (sort(keys %{$all_RPKM{$sample}})) {
		$all_RPKM_r{$name}{$sample}=$all_RPKM{$sample}{$name};
	}
}
open R,">$out";
print R "mRNA\t".(join("\t",@{$samples}))."\n";
foreach my $name (sort(keys %all_RPKM_r)) {
	next unless(exists $list{$name});
	my $term=$name;
	foreach my $sample (@{$samples}) {
		my $exp=$all_RPKM_r{$name}{$sample}||"0";
		$term.="\t".$exp;
	}
	print R "$term\n";
}
close R;

sub File{
	my $file=$_[0];
	my %AllRPKM;
	open F,$file;
	my @sample;
	while (<F>) {
		chomp;
		next unless(/\S/);
		my ($sample,$RPKMFile)=split(/\t/,$_);
		push @sample,$sample;
		my $RPKM_exp=&RPKM($sample,$RPKMFile);
		%AllRPKM=(%AllRPKM,%{$RPKM_exp});
	}
	close F;
	return(\%AllRPKM,\@sample);
}

sub RPKM{
	my $sample=$_[0];
	my $RPKMFile=$_[1];
	my %RPKM;
	open F2,"$RPKMFile";
	while (<F2>) {
		chomp;
		next if(/^_/);
		next unless(/\S/);
		my @d=split(/\t/,$_);
		if(@d==1){$d[1]=1};
		my ($name,$exp)=@d;
		$RPKM{$sample}{$name}=$exp;
		#print "$sample	$name	$exp\n"
	}
	close F2;
	return(\%RPKM);
}
