emapper_Annotation=$1
less -S ${emapper_Annotation} |cut -f1,5,7|grep -v "^#"|grep -vP "\t-"|awk 'BEGIN{FS=OFS="\t"}{l=split($2,aa,",");print $1"\t"aa[l]"\t"$3}'|sed 's/@.*\t/\t/'| sed 's/_[0-9]\+\t/\t/'|awk 'BEGIN{FS=OFS="\t"}{if(!a[$1]){print;a[$1]=1}}'
