#!/usr/bin/perl
use ScriptManager;
use strict;
use warnings;
open INPUT, $ARGV[0] or die $!;
my ($flag, $sp, $def);
$flag = 0;
while(<>){

chomp;
if ($flag == 1){
	($sp, $def) = $_ =~ />(\S+|\S+|\S+|\S+|) (.+)</;
	print "          <Hit_id>" . $sp . "</Hit_id>\n";
	print "          <Hit_def>" . $def . "</Hit_def>\n";
	$flag = 0;
	next;}
if ($_ =~ /gnl\|BL_ORD_ID/){$flag = 1; next;}  

if ($_ =~ /BlastOutput_version\>diamond/){$flag = 2;print "  <BlastOutput_version>BLASTX 2.2.31+</BlastOutput_version>\n"; next;}  


print $_ . "\n";
}

close INPUT;
