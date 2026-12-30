#!perl -w
use strict;
my $usage=<<"USAGE";
	Usage:
		perl $0 <NCBI_gff> <GTF.bed> <gi>
USAGE
die $usage if(@ARGV==0);

my $gi_file;
my %gi;
if(@ARGV==3){
	$gi_file=$ARGV[2];
	%gi=%{&GI($gi_file)};
}



my ($gff,$out)=@ARGV;
my %region;
open R,">$out";
if($gff=~/gz$/){
	open F,"gunzip -dc $gff|";
}else{
	open F,$gff;
}
while (<F>) {
	next unless(/\S/);
	next if(/^\#/);
	chomp;
	my @d=split(/\t/,$_);
	if(exists $gi{$d[0]}){
		$d[0]=$gi{$d[0]};
	}
	next unless($d[2]=~/gene/);
	if($d[2] eq "region"){
		$region{$d[0]}=$d[4];
	}
	if((exists $region{$d[0]})and($region{$d[0]}<$d[4])){
		$d[3]=$d[3]-$region{$d[0]};
		$d[4]=$d[4]-$region{$d[0]};
	}
	$d[8]=~s/^ID=//g;
	$d[8]=~s/;.+//g;
	my $start=$d[3]-1;
	my $len=$d[4]-$start;
	print R "$d[0]	$start	$d[4]	$d[8]	.	$d[6]	$start	$d[4]	0	1	$len,	0,\n";
}
close F;
close R;


sub GI{
	my $gi_file=$_[0];
	my %gi;
	my $i=0;
	open G,$gi_file;
	while (<G>) {
	        chomp;
	        next unless(/\S/);
	        my ($gi,$ref)=split(/\t/,$_);
	        my $head="gi|$gi|ref|$ref|";
	        if($gi eq "unknown"){
	                $i++;
	                my $gi_tmp=900000000+$i;
	                my $ref_tmp=90000+$i;
	                $head="gi|$gi_tmp|ref|NC_$ref_tmp.1| $ref"
	        }
	
	        #print "$head\n\n";
	        $gi{$ref}=$head;
	}
	close G;
	return(\%gi);
}
