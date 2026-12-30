#无参
bsubpsn python3 /Business/psn_company/Work/Transcriptome/T10/bin/test/GSEA_test/GSEA_main3.py -A Annotation.result.xls -o ./GSEA -org plant --item_type NoRef --fpkm unigene.fpkm.xls --group group.txt --contrast compare
#有参
bsubpsn python3 /Business/psn_company/Work/Transcriptome/T10/bin/test/GSEA_test/GSEA_main3.py -A /Business/psn_company/Work/Transcriptome/Datum/Public/Database/genome/Human_38.104/Annotation/Annotation.xls -o ./GSEA3 -org hsa --use_genename --item_type Ref --fpkm 05_Expression/fpkm --group config/mRNA_group.txt --contrast config/mRNA_contrast.txt
