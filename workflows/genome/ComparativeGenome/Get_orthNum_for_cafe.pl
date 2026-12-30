$orthogroup=$ARGV[0];
$output=$ARGV[1];

open IN,"<$orthogroup" or die "can't open $orthogroup!\n";
open OUT,">$output";
while (<IN>){
  chomp;
  $i++;
  $line=$_;
  if ($i==1){
      @array=split/\t/,$line;
      $N=$#array;
      print OUT "Description\tID\t";
      foreach (1..$#array){
        if ($array[$_]=~/(\S+)/){
        	  $species=$1;
        	  if ($_ != $#array){
        	      print OUT "$species\t";
        	  }else {
        	      print OUT "$species\n";
        	  }
        }
      }
  }else {
      @array=split/\t/,$line;
      $n=$#array;
      if ($array[0]=~/(\S+)/){
          print OUT $i-1,"\t$1\t";
      }
      foreach (1..$#array){
         if ($array[$_]=~/\S+/){
      	     @allgene=split/,/,$array[$_];
      	     $geneN=$#allgene+1;
         }else {
             $geneN=0;
         }
         if ($_ != $#array){
             print OUT "$geneN\t";
         }else {
             if ($n==$N){
                 print OUT "$geneN\n";
             }else {
                 $l=$N-$n;
                 $str="\t0" x $l;
                 print OUT "$geneN","$str\n";
             }
         }
      }
  }
}
close IN;
close OUT;
