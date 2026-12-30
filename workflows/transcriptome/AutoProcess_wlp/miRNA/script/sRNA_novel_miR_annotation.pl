#!/usr/bin/perl
use strict;
use warnings;
sub get_begin_end{
	my($str) = @_;
	my $seq;
	if($str =~ /([ATGCU]+)/){
		$seq = $1;
	}
	my $begin = index($str, $seq);
	my $end = $begin + length($seq) - 1;
	return($begin, $end);
}
sub get_middle_element{
	my($str) = @_;
	my @t = split(/ /, $str);
	return($t[1]);
}

sub core{
	my($str, $mb, $me) = @_;
	my($begin, $end) = get_begin_end($str);
	if(($mb <= $end) and ($begin <= $me)){
		return(1);
	}else{
		return(0);
	}
}
open ID, "$ARGV[0]"||die $!;
my %con_pre;
while(<ID>){
	chomp;
	$con_pre{$_} = 1;
}
close ID;
open R,">$ARGV[2]";
open ALN, "$ARGV[1]"||die $!;
while(1){
	my $start = <ALN>;
	last if !defined $start;
	if($start eq "mireap\n"){
		my $line1 = <ALN>;
		my @t = split(/ /, $line1);
		my $pre = $t[0];
		if(exists $con_pre{$pre}){
			$line1 = <ALN>;
			$line1 = <ALN>;
			$line1 = <ALN>;
			my($m1b, $m1e) = get_begin_end($line1);
			my $mature1 = get_middle_element($line1);
			my $temp = <ALN>;
			
			if($temp =~ /^[A-Z\-]+ .+ .*$/){
				if($temp =~ /^-*[A-Z]/){
					my $unique_read = get_middle_element($temp);
					print R "$unique_read\t$mature1\n" if(core($temp, $m1b, $m1e));
				}
	#		my $unique_read = get_middle_element($temp) if ($temp =~ /^-*[A-Z]/);
				
	#			print "$unique_read\t$mature1\n" if(core($temp, $m1b, $m1e)and ($temp =~ /^-*[A-Z]/));
				while(<ALN>){
					chomp;
					last if($_ eq '//');
					next if($_ =~s/^-+ //g);
					my $unique_read = get_middle_element($_);
					print R "$unique_read\t$mature1\n" if core($_, $m1b, $m1e);
				}
			}elsif($temp =~ /^[A-Z\*]+ .+ .*$/){
				my($m2b, $m2e) = get_begin_end($temp);
				my $mature2 = get_middle_element($temp);
				while(<ALN>){
					chomp;
					last if($_ eq '//');
					 next if($_ =~s/^-+ //g);
					my $unique_read = get_middle_element($_);
					print R "$unique_read\t$mature1\n" if(core($_, $m1b, $m1e));
					print R "$unique_read\t$mature2\n" if(core($_, $m2b, $m2e));
				}
			}else{
				die("[ERROR] $temp\n\n");
			}
		}
	}
}
close ALN;
close R;

