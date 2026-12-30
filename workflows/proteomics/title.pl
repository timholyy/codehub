
#!/usr/bin/perl
# 
# to print the title of files

use strict;

die"\nperl $0 <files>\n\n" unless @ARGV>0;


for my $i(@ARGV){
	print "##############################################################\ncolnum\t\ttitle\t\tline2\n";
	my $title = `head -1 $i`;
	my $title2 = `head -2 $i | tail -1`;
	chomp $title;
	chomp $title2;
	$title=~s/\r//g;
	$title2=~s/\r//g;
	my @mtitle = split /\t/,$title;
	my @mtitle2 = split /\t/,$title2;
    my $max = scalar(@mtitle2) > scalar(@mtitle)?  scalar(@mtitle2):scalar(@mtitle);
	foreach my $k (1..$max){
		print "$k\t\t$mtitle[$k-1]\t\t$mtitle2[$k-1]\n";
	}
	print "##############################################################\n";
}



