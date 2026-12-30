#!/usr/bin/perl 
  use strict;
  use LWP;

  my $path= $ARGV[0];         
  my %protein2Loc=();
  my %Loc2protein=();
  open(FILE,$path."protein2Loc.txt") or die "Cannot open protein2Loc.txt";
  while (<FILE>) {
	    chomp;
		if (!(/^Protein ID/)) {
			my @data =split(/\t/,$_);
		    $protein2Loc{$data[0]} =$data[1];
		}	    
  }
  close FILE;
  open (OUT,">".$path."Loc2proteins.txt") or die $!;
  print OUT "SubLocation\tSeqs_Num\tSequences\n";

  foreach my $pro (keys %protein2Loc) {
	      my @data = split(/\;/,$protein2Loc{$pro});
		  for my $tmp(@data) {
			  if ($Loc2protein{$tmp}) {
				  $Loc2protein{$tmp} .="\;".$pro;
			  }else{
				   $Loc2protein{$tmp} =$pro;
			  }
		  }
  } 
  foreach my $tmp (keys %Loc2protein) {
	      my @data =split(/\;/,$Loc2protein{$tmp});
		  print OUT "$tmp\t".scalar @data."\t$Loc2protein{$tmp}\n";
  }
  close OUT;
  

