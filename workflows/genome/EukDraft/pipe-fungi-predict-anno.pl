#!/usr/bin/perl -w 
use strict;

if(@ARGV < 2){
	die "usage: perl pipe-fungi-predict-anno.pl \${project} \${sample} \${species_familiy}\n";
}

my $project=$ARGV[0];
my $sample=$ARGV[1];
my $families="all" ;

my $cmd="echo -e \"#!/bin/bash\nperl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/pipe_Fungi_Geneprediction.pl -c config.txt -a 4_Assembly/${sample}.scaffolds.fna -i ${project} -s ${sample} -f ${families} \" | sbatch --job-name=euk-annotation-${sample} -e \$(pwd)/${sample}_prediction_anno.e -o \$(pwd)/${sample}_prediction_anno.o -n 1 -c 2 -p Batch1,Batch2,Batch3,Batch5,Batch6";
system("$cmd");

