#../2_KOG/FfDan3.annotation.xls
eggnog=$1
name=$2
perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/GO_annotation.pl $eggnog $name /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Eggnog2GO/Fungi.go /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Eggnog2GO/Fungi_GO_annotations.xls
Rscript /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/DrawGO.R GO_draw.txt
cut -f 1 ${name}.GO_annotation.xls |awk 'NR>1{print $1}'|sort |uniq |wc -l > GO_number
