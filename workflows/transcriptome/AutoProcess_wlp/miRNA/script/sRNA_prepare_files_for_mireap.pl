#!/usr/bin/perl
use strict;
use warnings;
my ($know_id, $arf,$out_dir) = @ARGV;
$out_dir=$out_dir || ".";
my %hh;



my $h=&ID_LIST($know_id,"novo");
my %h=%{$h};

=cut
my %h;
unless($know_id eq "none"){
	open IN, "$know_id"||die $!;
	while(<IN>){
		chomp;
		$h{$_} = 1;
	}	
	close IN;
}	
=cut

open IN, "$arf"||die $!;
open OUT1, ">$out_dir/mireap.map" ||die $!;
open OUT2, ">$out_dir/mireap.fa" ||die $!;
while(<IN>){
	my @t = split(/\t/);
	unless(exists $h{$t[0]}){
		print OUT1 "$t[0]\t$t[5]\t$t[7]\t$t[8]\t$t[10]\n";
		$t[4] = uc($t[4]);
		if(!exists $hh{$t[0]}){
			my @c = split(/x/, $t[0]);
			print OUT2 ">$t[0] $c[1]\n$t[4]\n";
			$hh{$t[0]} = 1;
		}
	}
}
close IN;
close OUT1;
close OUT2;

sub ID_LIST{
	my ($id_file,$type)=@_;
	
	my %list;
	open F,$id_file;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my ($ex_type,$file)=split("\t",$_);
		next unless(-e $file);
		print "[READ] $file\n";
		if($type eq "novo"){
			next if($ex_type eq "novo");
		}
		if($type eq "gene"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon")or ($ex_type eq "intron"));
		}
		if($type eq "repeat"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon") or ($ex_type eq "intron") or ($ex_type eq "repeat"));
		}
		if($type eq "ncRNA"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon") or ($ex_type eq "intron")or ($ex_type eq "repeat") or ($ex_type eq "rRNA") or ($ex_type eq "snoRNA") or ($ex_type eq "snRNA") or ($ex_type eq "tRNA"));
		}
		open FF,$file;
		while (<FF>) {
			next unless(/\S/);
			chomp;
			$list{$_}=1;
		}
		close FF;

	}
	close F;
	return(\%list);
}
