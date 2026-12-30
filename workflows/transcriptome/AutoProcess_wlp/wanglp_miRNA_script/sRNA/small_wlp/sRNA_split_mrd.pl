#!/usr/bin/perl
use strict;
use warnings;
my ($config, $mrd,$out_dir) = @ARGV;
my %h_fl;
open IN, "$config"||die $!;
while(<IN>){
	chomp;
	my @t = split(/\t/);
	$t[0] = $t[0] . "_miRBase.mrd";
	open $h_fl{$t[3]}, ">$out_dir/$t[0]"||die $!;
}
close IN;
open IN, "$mrd"||die $!;
while(1){
	my $head = <IN>;
	if(!(defined $head)){
		last
	}
	if($head =~ />/){
		while(<IN>){
			$head = $head . $_;
			if($_ =~ /pri_struct/){
				last;
			}
		}
		for (keys %h_fl){
			print {$h_fl{$_}} "$head";
		}
		while(<IN>){
			if($_ eq "\n"){
				last;
			}
			my @tt = split(/_/);
			print {$h_fl{$tt[0]}} "$_";
		}
		for (keys %h_fl){
			print {$h_fl{$_}} "\n\n\n";
		}
	}
}
close IN;
for (keys %h_fl){
	close $h_fl{$_};
}
