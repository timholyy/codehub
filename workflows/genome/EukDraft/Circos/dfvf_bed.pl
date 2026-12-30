#!/usr/bin/perl -w 
use strict;

if (@ARGV <2){
    die "usage : perl \${0} dfvf.gene \${name}.final.gff3\n"
}

my %hash;
open(LIST,"$ARGV[0]");
while(<LIST>){
    chomp;
    my @arr=split(/\t/,$_);
    $hash{$arr[0]}++;
}
close(LIST);

open(GFF,"$ARGV[1]");
open(OUT,">dfvf.bed");
while(<GFF>){
    chomp;
    if($_=~/^$/){
        next;
    }
    my @arr2=split(/\t/,$_);
    if ($arr2[2] eq "mRNA"){
        (my $gene=$arr2[8])=~s/ID=(\w+\.\w+);\w+=\w+\.\w+/$1/;
        if (exists $hash{$gene}){
            print OUT "$arr2[0]\t$arr2[3]\t$arr2[4]\n";
        }
    }else{
    }
}
close(GFF);
close(OUT);
