#perl -alne 'next if $F[0]=~/^[123456]\s/;$hash{$F[0]}=$F[1];$sum+=$F[1];END{print "SSR Type\tSSR No.\tSSR (%)";map{print $_,"\t",$hash{$_}||0,"\t",sprintf("%.2f",($hash{$_}||0)*100/$sum)}(1..6)}' $1
grep -P "^[1-6]\s" $1  |awk 'BEGIN{FS=OFS="\t"}{s+=$2;a[$1]=$2}END{for(i in a){printf("%s\t%d\t%.2f%\n",i,a[i],a[i]/s*100)}}' |sort -k1 | sed '1iSSR Type\tSSR No.\tSSR (%)'
