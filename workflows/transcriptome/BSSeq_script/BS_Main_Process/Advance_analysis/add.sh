perl -alne 'print join("\t",$F[0],$F[1]-1,@F[1..$#F])' $1
