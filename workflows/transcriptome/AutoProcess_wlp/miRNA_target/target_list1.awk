{FS=FS="\t"}FNR==NR{
	a[$1]=1;
}FNR!=NR{
	if(FNR==1){print}
	if(a[$1]==1){print}
}


