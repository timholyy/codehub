perl -alne 'next if $F[3]+$F[4] <1 ;print join("\t",$F[0],$F[1]-1,@F[1..$#F])' $1
