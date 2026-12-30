#!/usr/bin/perl
use ScriptManager;
use strict;
use warnings;
use File::Basename qw(basename dirname);


for my $xml (@ARGV) {
	print "$xml\n";
	my $filename=basename $xml;
	print "$filename\n";
	my $dirname=dirname $xml;

	open INPUT, $xml or die $!;
	open OUTPUT, ">$dirname/correct.$filename" or die $!;

	my ($flag, $sp, $def);
	$flag = 0;
	while(<INPUT>){

	chomp;
	if ($flag == 1){
		($sp, $def) = $_ =~ />(\S+|\S+|\S+|\S+|) (.+)</;
		print OUTPUT "          <Hit_id>" . $sp . "</Hit_id>\n";
		print OUTPUT "          <Hit_def>" . $def . "</Hit_def>\n";
		$flag = 0;
		next;}
	if ($_ =~ /gnl\|BL_ORD_ID/){$flag = 1; next;}  

	if ($_ =~ /BlastOutput_version\>diamond/){$flag = 2;print OUTPUT "  <BlastOutput_version>BLASTX 2.2.31+</BlastOutput_version>\n"; next;}  


	print OUTPUT $_ . "\n";
	}

	close INPUT;
	close OUTPUT;
}
