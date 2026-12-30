#!/bin/bash
if [ $# != 2 ]
then
	echo  -e "Usage\n\tsh $0 09_LncRNA/expression/ lnc_annotation.xls\n"
	exit 1
fi

expression_dir=$1
annotation=$2

if [ -s ${expression_dir}/FPKM.xls ] && [ -s ${expression_dir}/transcript_count ]
then
	sed '1s/\t/\tfpkm:/g' ${expression_dir}/FPKM.xls > ${expression_dir}/fpkm_tmp
	sed '1s/\t/\tread_count:/g' ${expression_dir}/transcript_count > ${expression_dir}/transcript_count_tmp
	perl $SCRIPTMANAGER_LIB/Annotation/add_Annotation/add_Annotation.pl -i ${expression_dir}/fpkm_tmp -a ${expression_dir}/transcript_count_tmp -o ${expression_dir}/Expression.xls
	sed  -i 's/\r//' ${expression_dir}/Expression.xls
	perl $SCRIPTMANAGER_LIB/Annotation/add_Annotation/add_Annotation.pl -i ${expression_dir}/Expression.xls -a ${annotation} -o ${expression_dir}/Expression_with_Annotation.xls
	perl $SCRIPTMANAGER_LIB/Tools/write_excel/write_excel.pl -i ${expression_dir}/Expression_with_Annotation.xls -o ${expression_dir}/Expression.xlsx
else
	echo  -e "Error:NO file ${expression_dir}/FPKM.xls or ${expression_dir}/transcript_count\n"
	exit 1
fi





