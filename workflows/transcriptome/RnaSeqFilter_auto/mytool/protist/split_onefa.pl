#!/usr/bin/perl -w
use strict;

my $usage=<<"USAGE";
	usage:
		perl $0 <genome> <RP> <y>
		if need to add description, type y
USAGE

die $usage if(@ARGV<1);

chomp(my $in=$ARGV[0]);
my $dir=$ARGV[1];
mkdir $dir unless (-d $dir);
my $des;

if ($ARGV[2] && $ARGV[2] eq 'y') {
	$des="description";
}

local $/=">";
if($in=~/gz$/){
	open F1,"gunzip -dc $in|";
}else{
	open F1,$in;
}

my ($i,$j)=(0,1);
my $term;
while(!eof(F1)) {
	chomp($term=<F1>);
	$term=~s/>//g;
	next unless($term=~/\S/);
	my @data=split(/\n/,$term);	
	my $name=(shift @data);
	
	my $file=$name;
	$file=~s/\s.*//g;
	$file=~s/.*ref.//g;
	print "--$file--\n";
	$file=~s/\|$//g;
	my $seq=join("",@data);

	my $i=0;
	unless(-d "$dir/$file"){
		`mkdir "$dir/$file"`;
	}
	open R, ">"."$dir/$file/$file".".fna";
	if ($des) {
		$name=$name." $des";
	}
	print R ">".$name."\n";
	while($i<length($seq)){
		my $seq=substr($seq,$i,50);
		$i=$i+50;
		print R "$seq\n";
	}
	close R;
}
#print "\nDone: total $i Iterations splited in $j files\n";
close R;
close F1;
