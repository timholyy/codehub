$orthNum=$ARGV[0];
$N=$ARGV[1];
$M=$ARGV[2];
$output=$orthNum.".new";

open IN,"<$orthNum" or die "can't open $orthNum!\n";
open OUT,">$output";
while (<IN>){
  chomp;
  $line=$_;
  @array=split/\t/,$line;
  $i=0;$j=0;
  foreach (2..$#array){
     if ($array[$_]>=$N){
         $i++;
     }elsif ($array[$_]<=$M) {
         $j++;
     }
  }
  if ($i>=1 and $j>=0.9*($#array-1-$i)){
  	  print "$line\n";
  }else {
      print OUT "$line\n";
  }
}
close IN;
close OUT;
