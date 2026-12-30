#! /usr/bin/perl -w
#Extract Taxonomy of first species in tophit.txt 
#perl	TopSpeSta.pl	<TOPHIT.txt File>

use strict;
use warnings;

my(@lines, $species, $uncount, $spe, %SpeHash);
my %error;
open TOPHIT,"<$ARGV[0]" or die $!;
print "Species\tHit number\n#-------------------------------------------\n";
#my (%ch,$i);
while (<>) {
	chomp;
	@lines = split /\t/, $_;
	
	($species) = $_ =~ / \[([\w\.\(\)\\\-\[\]]+ +[^\]|\[]+)\]/;
	
	if($species){
		if(defined){$SpeHash{$species}++}else{$SpeHash{$species}=1}
		}
	else{$uncount ++;
	$error{$_}=1;
}
}

foreach $spe (sort{ $SpeHash{$b} <=> $SpeHash{$a}} keys %SpeHash){
	print "$spe\t$SpeHash{$spe}\n";
}
print "#-------------------------------------------\n";
print "NA\t$uncount\n";
open (ER,">error") ;
foreach my $i (keys %error){print ER "$i\n";}
close TOPHIT;
