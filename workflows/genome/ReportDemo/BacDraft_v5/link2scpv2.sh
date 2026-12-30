#!/bin/bash
## Link all report server needed file to `scp` dir.
## Also do md5sum
## Chendl 2022.9.2

if [ $# -ne 1 ];then
    echo "Usage: sh $0 <sample_list>" && exit 1
fi

mkdir scp
for SAMPLE_NAME in $(cat $1);do
    mkdir -p scp/${SAMPLE_NAME}/{1_RawData,2_HQData/Hqdata,2_HQData/Survey,3_Assembly}
    cd scp/${SAMPLE_NAME}/1_RawData
    ln -s ../../../${SAMPLE_NAME}/1_RawData/{QC,${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,md5*} .
    cd ../../../
    #md5sum ${SAMPLE_NAME}/1_RawData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/1_RawData/md5.txt

    ln -s $(realpath ${SAMPLE_NAME}/2_HQData/{${SAMPLE_NAME}*gz,${SAMPLE_NAME}*summary,*md5*}) scp/${SAMPLE_NAME}/2_HQData/Hqdata/

    ln -s $(realpath ${SAMPLE_NAME}/survey/{summary.txt,19_kmer.histo,kmer_summary.xls,linear_plot.png}) scp/${SAMPLE_NAME}/2_HQData/Survey

    #md5sum ${SAMPLE_NAME}/2_HQData/${SAMPLE_NAME}*gz > scp/${SAMPLE_NAME}/2_HQData/md5.txt
    WD=$PWD/$SAMPLE_NAME

    cd scp/$SAMPLE_NAME
    ln -s $WD/3_Assembly/$SAMPLE_NAME*{agp,fna,summary,.depth_GC.png,.nt.xls} 3_Assembly

    mkdir -p 4_FunctionElements/{1_gene,2_ncRNA,3_CRISPRs,4_Repeats/RepeatMasker,4_Repeats/TRF}
    ln -s $WD/4_FunctionElements/1_gene/$SAMPLE_NAME.{CDS.summary.xls,gene.fas,gff3,genelength.png,genelength.pdf,protein.faa} 4_FunctionElements/1_gene
    ln -s $WD/4_FunctionElements/2_ncRNA/$SAMPLE_NAME* 4_FunctionElements/2_ncRNA
    ln -s $WD/4_FunctionElements/3_CRISPRs/$SAMPLE_NAME*{gff3,xls} 4_FunctionElements/3_CRISPRs
    ln -s $WD/4_FunctionElements/4_Repeats/RepeatMasker/$SAMPLE_NAME*{.masked,.out,.out.gff,.tbl} 4_FunctionElements/4_Repeats/RepeatMasker
    ln -s $WD/4_FunctionElements/4_Repeats/TRF/$SAMPLE_NAME*{html,dat,mask} 4_FunctionElements/4_Repeats/TRF
    ln -s $WD/4_FunctionElements/4_Repeats/TRF/*xls 4_FunctionElements/4_Repeats/TRF
    
    mkdir -p 5_SubSystem/{1_VFs,2_CARD,3_prophage,4_Islandview,5_CAZy,6_Mvirdb}

    ln -s $WD/5_SubSystem/1_VFDB/$SAMPLE_NAME.STD 5_SubSystem/1_VFs
    cat $WD/5_SubSystem/1_VFDB/$SAMPLE_NAME.summary  |sed "s/VFDB/VFs/g" > 5_SubSystem/1_VFs/$SAMPLE_NAME.summary
    ln -s $WD/5_SubSystem/2_CARD/$SAMPLE_NAME.{results,stat.xls} 5_SubSystem/2_CARD
    ln -s $WD/5_SubSystem/3_prophage/{$SAMPLE_NAME.report.txt,prophage.result.xls} 5_SubSystem/3_prophage
    ln -s $WD/5_SubSystem/3_prophage/prophage.vfdb.card.png 5_SubSystem/3_prophage/prophage.vfs.card.png
    ln -s $WD/5_SubSystem/3_prophage/prophage.vfdb.card.pdf 5_SubSystem/3_prophage/prophage.vfs.card.pdf 

    ln -s $WD/5_SubSystem/3_prophage/output_sca* 5_SubSystem/3_prophage

    ln -s $WD/5_SubSystem/4_Islandview/{island.gene.png,island.gene.pdf,$SAMPLE_NAME.xls,island.result.xls,$SAMPLE_NAME.summary.xls,$SAMPLE_NAME.gbf} 5_SubSystem/4_Islandview
    ln -s $WD/5_SubSystem/4_Islandview/island.vfdb.card.pdf 5_SubSystem/4_Islandview/island.vfs.card.pdf
    ln -s $WD/5_SubSystem/4_Islandview/island.vfdb.card.png 5_SubSystem/4_Islandview/island.vfs.card.png

    ln -s $WD/5_SubSystem/4_Islandview/output_sca* 5_SubSystem/4_Islandview
    ln -s $WD/5_SubSystem/5_CAZy/CAZy.{png,pdf} 5_SubSystem/5_CAZy
    ln -s $WD/5_SubSystem/5_CAZy/$SAMPLE_NAME.{cazy.class.stat.xls,cazy.parse.anno.xls} 5_SubSystem/5_CAZy

    ln -s $WD/5_SubSystem/6_Mvirdb/$SAMPLE_NAME.mvirdb.xls 5_SubSystem/6_Mvirdb

    mkdir -p 6_SubcellularLocations/{1_Signal,2_Tmhmm,3_Secretory_Protein,4_T3SS,5_antiSMASH}
    ln -s $WD/6_SubcellularLocations/1_Signal/signalp.xls 6_SubcellularLocations/1_Signal
    ln -s $WD/6_SubcellularLocations/2_Tmhmm/tmhmm_final.txt 6_SubcellularLocations/2_Tmhmm
    ln -s $WD/6_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 6_SubcellularLocations/3_Secretory_Protein
    ln -s $WD/6_SubcellularLocations/4_T3SS/T3SS.txt 6_SubcellularLocations/4_T3SS
    ln -s $WD/6_SubcellularLocations/5_antiSMASH/antiSMASH.pdf 6_SubcellularLocations/5_antiSMASH
    ln -s $WD/6_SubcellularLocations/5_antiSMASH/antismash.xls 6_SubcellularLocations/5_antiSMASH
    ln -s $WD/6_SubcellularLocations/5_antiSMASH/antismash 6_SubcellularLocations/5_antiSMASH

    mkdir -p 7_Annotation/{1_NR,2_eggNOG,3_KEGG,4_SwissProt,5_GO,6_TCDB,7_Pfam,8_PHI,9_MEROPS}
    ln -s $WD/7_Annotation/1_NR/{blastnr.xls,nr.species.png,nr.species.pdf} 7_Annotation/1_NR
    ln -s $WD/7_Annotation/2_COG/$SAMPLE_NAME.COG_annotations.xls  7_Annotation/2_eggNOG/$SAMPLE_NAME.eggNOG_annotations.xls
    ln -s $WD/7_Annotation/2_COG/$SAMPLE_NAME.COG_summary.xls  7_Annotation/2_eggNOG/$SAMPLE_NAME.eggNOG_summary.xls
    ln -s $WD/7_Annotation/2_COG/COG.pdf  7_Annotation/2_eggNOG/eggNOG.pdf
    ln -s $WD/7_Annotation/2_COG/COG.png  7_Annotation/2_eggNOG/eggNOG.png
    ln -s $WD/7_Annotation/3_KEGG/{*pdf,*xls,*png,map} 7_Annotation/3_KEGG
    ln -s $WD/7_Annotation/4_SwissProt/$SAMPLE_NAME.SwissProt.xls 7_Annotation/4_SwissProt
    ln -s $WD/7_Annotation/5_GO/{*png,*pdf,*xls} 7_Annotation/5_GO
    ln -s $WD/7_Annotation/6_TCDB/tcdb{*png,*pdf,*xls,*summary} 7_Annotation/6_TCDB
    ln -s $WD/7_Annotation/7_Pfam/pfam.xls 7_Annotation/7_Pfam
    ln -s $WD/7_Annotation/8_PHI/{*png,*pdf,*xls} 7_Annotation/8_PHI
    ln -s $WD/7_Annotation/9_MEROPS/$SAMPLE_NAME* 7_Annotation/9_MEROPS
    ln -s $WD/$SAMPLE_NAME.summary* .
    cd ../..
done

ln -s $(realpath report) ./scp
