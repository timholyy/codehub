{OFS=FS="\t"}FNR==NR{
	name[$1]=$11;
}FNR!=NR{
	if(FNR==1){print $0,"circBase_ID"}else{
	print $0,name[$1]
	}
	
}

