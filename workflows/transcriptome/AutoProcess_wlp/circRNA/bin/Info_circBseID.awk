{OFS=FS="\t"}FNR==NR{
	$2=$2+1;
	name[$1"_"$2"_"$3"_"$6]=$4;
	sub("chr","",$1);
	name[$1"_"$2"_"$3"_"$6]=$4;
}FNR!=NR{
	if(name[$3"_"$5"_"$6"_"$4]){Name=name[$3"_"$5"_"$6"_"$4]}else{Name="-"}
	if(FNR==1){print $0,"circBase_ID"}else{
		print $0,Name
	}
}
