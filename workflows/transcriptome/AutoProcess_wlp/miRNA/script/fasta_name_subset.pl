#!/usr/bin/perl -w
use strict;
my $usage=<<"USAGE";
	Usage:
	perl $0 <list> <sum.fa> <out.fa>

USAGE
die $usage if(@ARGV==0);


my ($list,$sum_fa,$out)=@ARGV;

my $flag=0;

my %gene_list=%{&LIST_FILE($list)};

open R,">$out";
open F,"$sum_fa";
while(<F>){
	next unless(/\S/);
	chomp;
	if(/>(\S+)/){
		if(exists $gene_list{$1}){
			$flag=1;
		}else{
			$flag=0;
		}
	}
	if($flag==1){
		print R "$_\n";
	}else{
		next;
	}
}
close F;
close R;

sub LIST_FILE{
	my $file=$list;
	my %list;
	open F,$file;
	while(<F>){
		next unless(/\S/);
		chomp;
		$list{$_}=1;
	}
	close F;
	return(\%list);
}

