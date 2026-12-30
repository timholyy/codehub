awk -f /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/awk.awk GO.txt ../GTF/anno_pre > anno_pre_GO 
awk -f /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/awk.awk query.ko anno_pre_GO > anno_pre_KEGG 
awk -f /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/awk.awk EC.txt anno_pre_KEGG > anno_pre_EC
awk '{FS=OFS="\t"}FNR==NR{a[$1]=$2;b[$1]=$3}FNR!=NR{if(a[$1]){A=a[$1]}else{A="-"};if(b[$1]){B=b[$1]}else{B="-"};print $0,A,B,"-"}'  eggNOG.result anno_pre_EC > anno_pre_eggNOG.result
awk -f /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/awk.awk nr.tophit anno_pre_eggNOG.result > anno_pre_nr
awk -f /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin//awk.awk swissprot.tophit anno_pre_nr |cat /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin//anno_head - > annotation_1
awk '{FS=OFS="\t"}FNR==NR{a[$2]=$1}FNR!=NR{if(a[$1]){GO=a[$1];print GO,$0}}' ../GTF/gene_info annotation_1|cut -f 1,3-30|cat /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/anno_head - > annotation

