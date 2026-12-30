#!/bin/bash
## Link all report server needed file to `scp` dir.
## Also do md5sum
## Chendl 2022.9.2

if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

mkdir scp
for SAMPLE_NAME in $(cat $1);do
    mkdir -p scp/${SAMPLE_NAME}/{1_Data,2_Mapping,3_methylation,5_table,4_Annotation,${SAMPLE_NAME},Report}
    ln -s $(realpath ${SAMPLE_NAME})/data/{${SAMPLE_NAME}.bam,${SAMPLE_NAME}.summary,reads_length.png,${SAMPLE_NAME}.fastq.gz,reads_length.pdf,md5.txt} scp/${SAMPLE_NAME}/1_Data

    ln -s $(realpath ${SAMPLE_NAME})/2_Mapping/* scp/${SAMPLE_NAME}/2_Mapping

    ln -s $(realpath ${SAMPLE_NAME})/3_methylation/* scp/${SAMPLE_NAME}/3_methylation
    ln -s $(realpath ${SAMPLE_NAME})/Report/{pictures,report.html,static,table} scp/${SAMPLE_NAME}/Report
    ln -s $(realpath ${SAMPLE_NAME})/cgview/{*circle*,*cog.xml} scp/${SAMPLE_NAME}/4_Annotation/
    ln -s $(realpath ${SAMPLE_NAME})/cgview/*/{*circle*,*cog.xml} scp/${SAMPLE_NAME}/4_Annotation/
    ln -s $(realpath ${SAMPLE_NAME})/$SAMPLE_NAME/2_eggNOG/{COG.pdf,COG.png} scp/${SAMPLE_NAME}/4_Annotation/
    ln -s $(realpath ${SAMPLE_NAME})/table/t4.txt scp/${SAMPLE_NAME}/4_Annotation/methyAnno.txt
    ln -s $(realpath ${SAMPLE_NAME})/$SAMPLE_NAME/2_eggNOG/${SAMPLE_NAME}.COG_annotations.xls scp/${SAMPLE_NAME}/4_Annotation/myth_COG_annotations.xls

    ln -s $(realpath ${SAMPLE_NAME})/table/{table*,${SAMPLE_NAME}.protein.faa} scp/${SAMPLE_NAME}/5_table/
    WD=$PWD/$SAMPLE_NAME/$SAMPLE_NAME

    cd scp/$SAMPLE_NAME/$SAMPLE_NAME

    mkdir -p 1_NR 2_eggNOG 3_KEGG 4_SwissProt 5_GO 6_TCDB 7_Pfam 8_PHI
    ln -s $WD/1_NR/{blastnr.xls,nr.species.png,nr.species.pdf} 1_NR
    ln -s $WD/2_eggNOG/$SAMPLE_NAME.COG_annotations.xls  2_eggNOG/$SAMPLE_NAME.eggNOG_annotations.xls
    ln -s $WD/2_eggNOG/$SAMPLE_NAME.COG_summary.xls  2_eggNOG/$SAMPLE_NAME.eggNOG_summary.xls
    ln -s $WD/2_eggNOG/COG.pdf  2_eggNOG/eggNOG.pdf
    ln -s $WD/2_eggNOG/COG.png  2_eggNOG/eggNOG.png
    ln -s $WD/3_KEGG/{*pdf,*xls,*png,map} 3_KEGG
    ln -s $WD/4_SwissProt/$SAMPLE_NAME.SwissProt.xls 4_SwissProt
    ln -s $WD/5_GO/{*png,*pdf,*xls} 5_GO
    ln -s $WD/6_TCDB/tcdb{*png,*pdf,*xls,*summary} 6_TCDB
    ln -s $WD/7_Pfam/pfam.xls 7_Pfam
    ln -s $WD/8_PHI/{*png,*pdf,*xls} 8_PHI
    ln -s $WD/$SAMPLE_NAME.txt* .
    cd ../../..
done


