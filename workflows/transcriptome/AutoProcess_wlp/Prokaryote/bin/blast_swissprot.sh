perl /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/blastXmlParser.pl blast.swissprot.xml swissprot.table
awk '{if(!a[$1]){print;a[$1]=1}}' swissprot.table |cut -f 1,7|sed 's/ .*//g'> swissprot.tophit

