{OFS=FS="\t"}FNR==NR{
	name[$1]=$7;
	description[$1]=$13;
}FNR!=NR{
	split($2,gene,";")
	Name="";
	Description="";
	for(i in gene){
		i=gene[i];
		if(name[i]){Name=Name";"name[i]}else{Name=Name";-"}
		if(description[i]){Description=Description";;;"description[i]}else{Description=Description";;;-"}
	};sub("^;","",Name);sub("^;;;","",Description);
	if(FNR==1){print $0,"SourceGeneName	SourceGeneDescription"}else{
		print $0,Name,Description
	}
}
