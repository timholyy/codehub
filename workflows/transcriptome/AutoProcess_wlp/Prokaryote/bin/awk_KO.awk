{FS=OFS="\t"}FNR==NR{a[$1]=$2}FNR!=NR{if(a[$1]){GO=a[$1]}else{GO="-"};print $0,GO}
