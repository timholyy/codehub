#query=/home/R05/R201705010/Database3/Protein/cds.fna
#db=/home/transcriptome/Database/NR/Bacteria/Bac
#blastx -query $query -db $db -out blast.nr.xml -outfmt 5 -evalue 1e-5 -num_threads 8 -max_target_seqs 5
perl /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/Correct_2.26_bug.pl blast.nr.xml > correct.nr.xml
perl /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/blastXmlParser.pl blast.nr.xml nr.table
awk '{if(!a[$1]){print;a[$1]=1}}' nr.table |cut -f 1,7|sed 's/ \&gt.*//g' | sed 's/\t.*[|]/\t/g' > nr.tophit

#java -cp /home/transcriptome/Work/Shenl/bin/Trans_noref_new/Annotation/b2g4pipe/*:/home/transcriptome/Work/Shenl/bin/Trans_noref_new/Annotation/b2g4pipe/ext/*: es.blast2go.prog.B2GAnnotPipe -in correct.nr.xml -out b2g_result -prop /home/transcriptome/Work/Shenl/bin/Trans_noref_new/Annotation/b2g4pipe/blast2go.properties -v -annot
java -cp /YZGROUP/personalbio/transcriptome/work/shenl/bin/Trans_noref_new/New_pipeline/Annotation/b2g4pipe//*:/YZGROUP/personalbio/transcriptome/work/shenl/bin/Trans_noref_new/New_pipeline/Annotation/b2g4pipe/ext/*: es.blast2go.prog.B2GAnnotPipe -in correct.nr.xml -out b2g_result  -prop /YZGROUP/personalbio/transcriptome/work/shenl/bin/Trans_noref_new/New_pipeline/Annotation/b2g4pipe/blast2go.properties -v -annot

perl /YZGROUP/personalbio/transcriptome/work/wanglp/bin/Protist/bin/GO_merge.pl b2g_result.annot

