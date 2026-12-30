#!/usr/bin/perl -w
  use strict;
  my ($filepath)= @ARGV;
  my %hash;  
  my $in=$filepath."1.txt";
  my $out = $filepath."p2p_list.txt";
  open(FL,$in) or die "Cannot open $in";
  open (OUT, ">$out")or die "output file not accessable!\n";

  print OUT "Protein\tSTRING protein\tProtein_Info\tidentity\tbitscore\n";

  local $/ = "<i>";

  while(<FL>){
	   s/\n/NNNNN/g; 
	   if (/\'(\S+)\':<\/i><\/div>.*?<input.*?checked=\'checked\'>.*?<label.*?>(\S+?)<\/label><\/div><div class=\'proceed_form_item_column\'>(.*?)<\/div><div class.*?style=\'text-align:center\'>(\d+ %)<\/div><div class.*?style=\'text-align:center\'>(\S+)<\/div><\/div>/) {
#		if (/\'(\S+)\':<\/i><\/div>.*?<input.*?checked=\"checked\"><label.*?>(\S+?)<\/label><\/div><div class=\"proceed_form_item_column\">(.*?)<\/div><div class.*?style=\"text-align:center\">(\d+ %)<\/div><div class.*?style=\"text-align:center\">(\S+)<\/div><\/div>/) { 
		   my $protein= $1;
		   my $StringPro = $2;
		   my $Description =$3;
		   my $Identity =$4;
		   my $score=$5;		   
		   $Description =~ s/NNNNN//g;
           print OUT "$protein\t$StringPro\t$Description\t$Identity\t$score\n";
	   }elsif (/\'(\S+)\':<\/i><\/div>.*?STRING found no matching protein in its database/) {
           my $protein= $1;
		   print OUT "$protein\tSTRING found no matching protein in its database\n";
	   }

  }

close FL;

