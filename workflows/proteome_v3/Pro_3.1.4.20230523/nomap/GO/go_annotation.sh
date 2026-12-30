#!/bin/bash

#set -e

while getopts "f:d:i:p:n" opt;do
	case $opt in
		f)
			prefix=$OPTARG
			;;
		d)
			db_path=$OPTARG
			;;
		i)
			id=$OPTARG
			;;
		p)
			nthread=$OPTARG
			;;
		n)
			noenrich=1
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done	


program_path=`dirname $0`
echo $program_path
echo "bash go_annotation.sh -f $prefix -d $db_path -i $id $noenrich" >> command.txt

#########################################################################################################

input_file=all_list.txt
input_fasta=all.fasta

if [ -e $input_file ]
then
	echo "Begin to use $input_file to GO mapping"
else
	echo "Cannot find $input_file or $input_fasta file in `pwd`"
	exit 1
fi

dos2unix $input_file $input_fasta

mapping_result=${prefix}_mapping.annot
novel=novelprotein_list.txt

# mappingfail=mapping.fail
# mappingsuccess=mapping.success

if [ ! $id ];then
	$id=1
fi

if [ -e $mapping_result ];then
	echo "$mapping_result has been already completed!"
	dos2unix $mapping_result 2>/dev/null
else
	if [ $id -eq 1 ];then
		echo "You choose the Uniprot ID mapping process !!!"
		echo "Begin to mapping uniprot goid, please wait a while !!!"
		
		Rscript $program_path/unirpot_mapping.R $prefix #2>/dev/null
		
		if [ "$?" -ne 0 ]; then
			echo "Error : GO mapping is failed and exit"
			exit 1
		fi
		
		if [ -e mapping.fail ] && [ -e $input_fasta ];then
			echo "Maybe there are below 70% uniprot ids failed to mapping !!!"
			echo "This failed uniprot ids should be execute blast+ & blast2go !!!"
			
			input_list=${prefix}_nomapping_list.txt
			output_fasta=${prefix}_nomapping.fasta

			perl $program_path/extract_fasta.pl $input_fasta $input_list >$output_fasta

			blast_output=${prefix}_nomapping.xml
			
			echo "Blastp program running!"
			
			blastp -query $output_fasta -db /database/blastdb/nr2/nr -taxidlist $db_path -evalue 1e-5 -out $blast_output -outfmt 5 -num_alignments 10 -max_hsps 10 -num_threads 12
			
			sed -i 's/BLASTP 2.8.0+/BLASTP 2.2.25+/' $blast_output
			
			echo "Blast2go program running!"
			java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $blast_output -out ${prefix}_65 -prop /database/blast2go/configuration/b2gPipe_65.properties -v -annot -dat 1>${prefix}_65.log &
			java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $blast_output -out ${prefix}_55 -prop /database/blast2go/configuration/b2gPipe_55.properties -v -annot -dat 1>${prefix}_55.log &

			wait
				
			if [ "$?" -ne 0 ]; then
				echo "Error : Blast2go is failed and exit"
				exit 1
			fi		
				
			perl $program_path/merge_annot.pl ${prefix}_65.annot ${prefix}_55.annot >${prefix}_tmp.annot

			cat ${prefix}_tmp.annot >> $mapping_result
			rm -f ${prefix}_tmp.annot
			
			rm -f mapping.fail
			
		fi

	elif [ $id -eq 2 ];then
		echo "You choose to extract the Ensembl & NCBI annotation information from local database !!!"
		echo "Begin to extract idmapping information !!!"
		
		Rscript $program_path/extract_idmpping.R $prefix
		
		if [ "$?" -ne 0 ]; then
			echo "Error : Extract idmapping is failed and exit"
			exit 1
		fi
		
		if [ -e $novel ];then
			echo "Maybe there are some novelprotein.fasta in pwd !!!"
			echo "Do blast+ & blast2go to novelprotein.fasta !!!"
			novel_fasta=novelprotein.fasta
			
			perl $program_path/extract_fasta.pl $input_fasta $novel >$novel_fasta
			
			novel_blast=${prefix}_novelprotein.xml
			blastp -query $novel_fasta -db /database/blastdb/nr2/nr -taxidlist $db_path -evalue 1e-5 -out $novel_blast -outfmt 5 -num_alignments 10 -max_hsps 10 -num_threads 12
			
			sed -i 's/BLASTP 2.8.0+/BLASTP 2.2.25+/' $novel_blast
			
			java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $novel_blast -out ${prefix}_65 -prop /database/blast2go/configuration/b2gPipe_65.properties -v -annot -dat 1>${prefix}_65.log &
			java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $novel_blast -out ${prefix}_55 -prop /database/blast2go/configuration/b2gPipe_55.properties -v -annot -dat 1>${prefix}_55.log &

			wait
			
			if [ "$?" -ne 0 ]; then
				echo "Error : Blast2go is failed and exit"
				exit 1
			fi
			
			perl $program_path/merge_annot.pl ${prefix}_65.annot ${prefix}_55.annot >${prefix}_tmp.annot
			
			cat ${prefix}_tmp.annot >> $mapping_result
			rm -f ${prefix}_tmp.annot
			
			# touch mapping.success.ok
			
		fi
		# touch mapping.success.ok
		
	elif [ $id -eq 3 ];then
		# 公共库没有注释到的蛋白进行本地比对，比对各个物种对应的swissprot本地库
		# 比对结果再通过blast2go进行GO mapping以及annotation，这里65和55的cutoff（同时进行65和55的cutoff，然后合并处理两者的结果）
		echo "You choose the self-database annotation !!!"
		echo "Begin to blast2go idmapping !!!"
		
		blast_output=${prefix}.xml

		if [ ! $nthread ];then
			nthread=16
		fi
		
		echo "Blastp program running!"
		
		if [ -e $blast_output ];then
			echo "$blast_output has been already completed!"
		else
			blastp -query $input_fasta -db /database/blastdb/nr2/nr -taxidlist $db_path -evalue 1e-5 -out $blast_output -outfmt 5 -num_alignments 10 -max_hsps 10 -num_threads $nthread
			
			if [ "$?" -ne 0 ]; then
				echo "Error : Blastp is failed and exit"
				exit 1
			fi
		fi
		
		echo "Blast2go program running!"
		
		sed -i 's/BLASTP 2.8.0+/BLASTP 2.2.25+/' $blast_output
		
		java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $blast_output -out ${prefix}_65 -prop /database/blast2go/configuration/b2gPipe_65.properties -v -annot -dat 1>${prefix}_65.log &
		java -cp *:/database/blast2go/b2g4pipe/ext/*:/database/blast2go/b2g4pipe/blast2go.jar es.blast2go.prog.B2GAnnotPipe -in $blast_output -out ${prefix}_55 -prop /database/blast2go/configuration/b2gPipe_55.properties -v -annot -dat 1>${prefix}_55.log &

		wait
		
		if [ "$?" -ne 0 ]; then
			echo "Error : Blast2go is failed and exit"
			exit 1
		fi
		
		perl $program_path/merge_annot.pl ${prefix}_65.annot ${prefix}_55.annot >$mapping_result
		
		# touch mapping.success.ok
		
	else
		echo "Warning: -d parameter must be 1 or 2 or 3, default 1"
		exit 1
	fi
fi


########################################################################################################################################################################
#将上述mapping结果导入R进行annotation，整理出具报告（包含有富集及无富集）
########################################################################################################################################################################

echo "Begin to Enrichment !!!"

ori_path=`pwd`

for folder in `ls -d */ `
do	
	diff_list=$ori_path/${folder}diff_list.txt	

	if [ -e $diff_list ];then
		mkdir ${folder}go
		cd ./${folder}go
		dos2unix $diff_list

		if [ ! $noenrich ]
		then
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list ${ori_path}/all_list.txt #2>/dev/null
			
			Rscript $program_path/golevel2.R 1>/dev/null 2>/dev/null
			Rscript $program_path/enrichment_go.R 2>/dev/null

			Rscript $program_path/topGO.R $ori_path/${folder} ${ori_path}/$mapping_result 2>/dev/null

			Rscript $program_path/goUD.R
			cd $ori_path/${folder}go/up
			diff_list=$ori_path/${folder}go/up/diff_list.txt
			dos2unix $diff_list
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list ${ori_path}/all_list.txt #2>/dev/null
			
			Rscript $program_path/golevel2.R 1>/dev/null 2>/dev/null
			Rscript $program_path/enrichment_go.R 2>/dev/null

			Rscript $program_path/topGO.R $ori_path/${folder} ${ori_path}/$mapping_result 2>/dev/null

			cd $ori_path/${folder}go/down
			diff_list=$ori_path/${folder}go/down/diff_list.txt
			dos2unix $diff_list
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list ${ori_path}/all_list.txt #2>/dev/null
			
			Rscript $program_path/golevel2.R 1>/dev/null 2>/dev/null
			Rscript $program_path/enrichment_go.R 2>/dev/null

			Rscript $program_path/topGO.R $ori_path/${folder} ${ori_path}/$mapping_result 2>/dev/null


		else
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list #2>/dev/null

			Rscript /$program_path/golevel2.R 1>/dev/null 2>/dev/null
		fi
		
		perl $program_path/creat_go.pl ./
		
		cd $ori_path
	fi	
	
	if [ ${folder} == WGCNA/ ];then
		WGCNA=${folder}
		for enrichfolder in `ls $ori_path/${WGCNA}Module_Enrichment/ `
		do
			echo $enrichfolder
			diff_list=$ori_path/${WGCNA}Module_Enrichment/${enrichfolder}/diff_list.txt
			dos2unix $diff_list
			mkdir $ori_path/${WGCNA}Module_Enrichment/${enrichfolder}/go
			cd $ori_path/${WGCNA}Module_Enrichment/${enrichfolder}/go
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list ${ori_path}/all_list.txt #2>/dev/null
			
			Rscript $program_path/golevel2.R 1>/dev/null 2>/dev/null
			Rscript $program_path/enrichment_go.R 2>/dev/null
		
			Rscript $program_path/topGO.R $WGCNA/Module_Enrichment/${enrichfolder} ${ori_path}/$mapping_result 2>/dev/null

			perl $program_path/creat_go.pl ./
			cd $ori_path		

		done
	fi

	bothpath=$ori_path/${folder}onlyMP
	if [ -e $bothpath ];then
		for enrichfolder in `ls $ori_path/${folder} `
		do
			echo $enrichfolde
			diff_list=$ori_path/${folder}${enrichfolder}/diff_list.txt
			dos2unix $diff_list
			mkdir $ori_path/${folder}${enrichfolder}/go
			cd $ori_path/${folder}${enrichfolder}/go
			Rscript $program_path/go_analysis.R ${ori_path}/$mapping_result $diff_list ${ori_path}/all_list.txt #2>/dev/null
			Rscript $program_path/golevel2.R 1>/dev/null 2>/dev/null
			Rscript $program_path/enrichment_go.R 2>/dev/null
			Rscript $program_path/topGO.R $ori_path/${folder}${enrichfolder} ${ori_path}/$mapping_result 2>/dev/null
			perl $program_path/creat_go.pl ./
			cd $ori_path
		done
	fi

done




