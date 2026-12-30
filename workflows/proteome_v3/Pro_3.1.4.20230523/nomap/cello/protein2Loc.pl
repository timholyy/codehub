#!/usr/bin/perl 
  use strict;
  use LWP;

  my $path = $ARGV[0];          
  open(FILE,$path."cello_result.txt") or die "Cannot open cello_result.txt";
  open (OUT,">".$path."protein2Loc.txt") or die $!;
  print OUT "Protein ID\tSubLocations\n";
  local $/ = "\#";             
  my $content = <FILE>;
  my @items =split (/\n\*+?\n/,$content);
  for (@items) {
	  my @lines =split (/\n/,$_);
	  my ($ID,$Loc)=();
	  for my $line(@lines) {
		  if ($line=~/^SeqID: (\S+)/){
			  $ID =$1 ;
          }
		  if($line=~/(\S+)\s+(\d+\.\d+)\s+\*/) {
			  if ($Loc) {
				  $Loc .="\;".$1;
			  }else{
				  $Loc = $1;
			  }
		  }
	  }
	   print OUT "$ID\t$Loc\n";

  }

  close FILE;
  close OUT;
  
  

