#!/usr/bin/bash

for i in `ls $1/*xml` 
	do
	cmd="java -cp /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/noref_piplibe/Annotation/b2g4pipe/*:/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/noref_piplibe/Annotation/b2g4pipe/ext/*: es.blast2go.prog.B2GAnnotPipe -in $i -out $i -prop /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/noref_piplibe/Annotation/b2g4pipe/blast2go.properties -v -annot"
	echo $cmd
	done
