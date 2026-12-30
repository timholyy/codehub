#!/usr/bin/perl
use Encode;
use JSON;
use Data::Dumper;
my $prefix=$ARGV[1];
open(IN,$ARGV[0]);
open(OUT1,">${prefix}.go");
open(OUT2,">${prefix}_GO_annotations.xls");
my %uniq;
my $json = new JSON;
my $json_obj;
while(<IN>){
	chomp;
	my @a=split(/\t/,$_);
	if(!/GO:/){
		next;
	}
	#print "\n\n";
	my $go="";
	$json_obj = $json->decode("$a[5]");
	if(exists $json_obj->{'Biological Process'} ){
		foreach my $x (@{$json_obj->{'Biological Process'}}) {
				if(! exists $uniq{$$x[0]}){
					$uniq{$$x[0]}=1;
					print OUT1 "$$x[0]\tBiological Process\n";
				}
				
				$go=$go."\#".$$x[0]."|".$$x[1];
		}
	}
	if(exists $json_obj->{'Molecular Function'} ){
		foreach my $x (@{$json_obj->{'Molecular Function'}}) {
				if(! exists $uniq{$$x[0]}){
					$uniq{$$x[0]}=1;
					print OUT1 "$$x[0]\tMolecular Function\n";
				}			
				$go=$go."\#".$$x[0]."|".$$x[1];
		}
	}
	if(exists $json_obj->{'Cellular Component'} ){
		foreach my $x (@{$json_obj->{'Cellular Component'}}) {
				if(! exists $uniq{$$x[0]}){
					$uniq{$$x[0]}=1;
					print OUT1 "$$x[0]\tCellular Component\n";
				}			
				$go=$go."\#".$$x[0]."|".$$x[1];
		}
	}
	$go=~s/^#//;
	print OUT2 "$a[8]\t$go\n";
}