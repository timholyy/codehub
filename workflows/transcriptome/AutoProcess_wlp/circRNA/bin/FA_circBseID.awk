{OFS=FS="\t"}FNR==NR{
	name[">"$1]=$11;
}FNR!=NR{
	if($1~">"){print name[$1]}else{print}
}

