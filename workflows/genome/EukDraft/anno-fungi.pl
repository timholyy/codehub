#!/usr/bin/perl -w
use strict;

if(@ARGV < 2){
	die "usage: perl pipe-fungi-predict-anno.pl \${project} \${sample}\n";
}

my $project=$ARGV[0];
my $sample=$ARGV[1];

my $cmd="echo -e \"#!/bin/bash\nperl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Fungi_Annotation.pl -i 5_FunctionalElements/10_Final_result/${sample}.protein_final.faa -p ${project} -s ${sample}\" | sbatch --job-name=euk-anno-${sample} -e \$(pwd)/${sample}_anno.e -o \$(pwd)/${sample}_anno.o -n 1 -c 1 -p Batch6";
system("$cmd");
