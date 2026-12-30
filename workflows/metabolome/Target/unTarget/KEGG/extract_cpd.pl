#!/usr/bin/perl -w
use strict;
#参数1：输入输出路径(包含query.cpd文件)
my $filePath = $ARGV[0];
my %hash = ();

open (CPD, "E:\\Commoncodes\\03.Non-targeted\\KEGG\\metabo.txt") or die "Cannot open metabo.txt\n";
while(<CPD>) {
	  chomp;
	  my @array = split (/\t/, $_);
	  $hash{$array[0]} = $array[1];
}
close CPD;

open (LIST, $filePath."diff.txt") or die "Cannot open diff.txt\n";
open (OUT, ">$filePath"."query.cpd")or die "output file not accessable!\n";

while (<LIST>) {
	  chomp;
	  my $line = $_;
	  $line =~ s/(^\s+|\s+$)//g;            # 差异代谢物列表中字符串首尾空格去除
	  
	  my $tmp;
	  map{
		if ($_ =~ /^\Q$line\E$/i){
#			print OUT "$line\t$hash{$_}\n";
			$tmp = $_;
		}
	  }keys %hash;
	  
	  if ($tmp){
		if ($hash{$tmp}){
			print OUT "$line\t$hash{$tmp}\n";
		}else{
			print OUT "$line\n";
		}
	  }else{
		print OUT "$line\n";
	  }
	  
	  # if ($hash{$line}) {
		  # print	OUT "$line\t$hash{$line}\n";
      # }else {
		  # print OUT "$line\n";
	  # }
}
close LIST;
close OUT;