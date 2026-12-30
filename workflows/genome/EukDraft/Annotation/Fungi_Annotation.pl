#!/usr/bin/perl 

use Getopt::Long;

my ($protein,$project,$sample)= &parse_Params();

open(OUT,">log_Annotation_${project}");
my $log_path="PBS_log";
`mkdir -p $log_path `;

#dir
my $script_dir="/PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation";
my $pwd=$ENV{'PWD'};
my $dir_Assembly="4_Assembly";

my $dir_subsystem="6_SubSystem";
my $dir_SubcellularLocations="7_SubcellularLocations";
my $dir_annotation="8_Annotation";

my $dir_cazy="$pwd/$dir_subsystem/1_CAZy";
my $dir_card="$pwd/$dir_subsystem/2_CARD";
my $dir_dfvf="$pwd/$dir_subsystem/3_DFVF";

my $dir_signalp="$pwd/$dir_SubcellularLocations/1_Signal";
my $dir_tmhmm="$pwd/$dir_SubcellularLocations/2_Tmhmm";
my $dir_sp="$pwd/$dir_SubcellularLocations/3_Secretory_Protein";
my $dir_TargetP="$pwd/$dir_SubcellularLocations/4_TargetP";
my $dir_antiSMASH="$pwd/$dir_SubcellularLocations/5_antiSMASH";

my $dir_t3ss="$pwd/$dir_SubcellularLocations/6_T3SS";
my $dir_EffectorP="$pwd/$dir_SubcellularLocations/7_EffectorP";


my $dir_nr="$pwd/$dir_annotation/1_NR";
my $dir_eggnog="$pwd/$dir_annotation/2_eggNOG";
my $dir_kegg="$pwd/$dir_annotation/3_KEGG";
my $dir_swissprot="$pwd/$dir_annotation/4_SwissProt";
my $dir_go="$pwd/$dir_annotation/5_GO";
my $dir_p450="$pwd/$dir_annotation/6_P450";
my $dir_tcdb="$pwd/$dir_annotation/7_TCDB";
my $dir_pfam="$pwd/$dir_annotation/8_Pfam";
my $dir_phi="$pwd/$dir_annotation/9_PHI";
my $dir_merops="$pwd/$dir_annotation/10_MEROPS";

################################Pipe##########################################
my $fna=get_realpath("$pwd/4_Assembly/${sample}.scaffolds.fna");


#3_KEGG
`mkdir -p $dir_kegg `;
my $cmd_kegg="#sh /PERSONALBIO/work/genome/g10/proj_doing/04_FungiDraft/kegg.sh  ${sample} ";
system("$cmd_kegg");
&LOG(OUT,$cmd_kegg);

`#nohup cd $dir_kegg ; /PERSONALBIO/work/genome/g00/software/local/bin/python3.7 /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/kegg/kassAutov3.py ${sample} $protein eukaryotes &`;


##3_depth-gc
my $cmd_gcdepth="echo -e \"#!/bin/bash\ncd  $dir_Assembly\;sh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/depthGC/plot_GC.sh ${sample} $fna ../2_HQData/${sample}*R1*q.gz ../2_HQData/${sample}*R2*q.gz && touch depth-gc.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_depth-gc.e -o \$(pwd)/PBS_log/${sample}_depth-gc -n 1  -c 2 --job-name=depth-gc-${sample} ";
system("$cmd_gcdepth");
&LOG(OUT,$cmd_gcdepth);

#Cazy

`mkdir -p $dir_cazy `;
my $cmd_cazy="echo -e \"#!/bin/bash\ncd  $dir_cazy\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/cazy_stream.pl -i $protein -o $sample && touch CAZy.Done\" |sbatch --job-name=CAZy-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_cazy.e -o \$(pwd)/PBS_log/${sample}_cazy.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_cazy");
&LOG(OUT,$cmd_cazy);


#card
`mkdir -p $dir_card `;
my $cmd_card="echo -e \"#!/bin/bash\ncd  $dir_card\;perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Antibiotic_prediction.pl $protein $sample && touch CARD.Done\" |sbatch --job-name=CARD-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_card.e -o \$(pwd)/PBS_log/${sample}_card.o -n 1 -c 1 --mem=2G  -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_card");
&LOG(OUT,$cmd_card);

#DFVF
`mkdir -p $dir_dfvf `;
my $cmd_dfvf="echo -e \"#!/bin/bash\ncd  $dir_dfvf\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_DFVF.sh $protein $sample && touch DFVF.Done\" |sbatch --job-name=DFVF-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_dfvf.e -o \$(pwd)/PBS_log/${sample}_dfvf.o -n 1 -c 1 --mem=2G  -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_dfvf");
&LOG(OUT,$cmd_dfvf);

#SignalP
`mkdir -p $dir_signalp `;
my $cmd_signalp="echo -e \"#!/bin/bash\ncd  $dir_signalp\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_Signalp_V5.0.sh $protein && touch Signalp.Done\" |sbatch --job-name=Signalp-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_signalp.e -o \$(pwd)/PBS_log/${sample}_signalp.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_signalp");
&LOG(OUT,$cmd_signalp);

#Tmhmm
`mkdir -p $dir_tmhmm `;
my $cmd_tmhmm="echo -e \"#!/bin/bash\ncd  $dir_tmhmm\;python2 /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/tmhmm_detect.py $protein && touch Tmhmm.Done\" |sbatch --job-name=Tmhmm-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_tmhmm.e -o \$(pwd)/PBS_log/${sample}_tmhmm.o -n 1 -c 4 --mem=5G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_tmhmm");
&LOG(OUT,$cmd_tmhmm);


#antismash
`mkdir -p  $dir_antiSMASH`;

my $cmd_antiSMASH="echo -e \"#!/bin/bash\ncd  $dir_antiSMASH\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/antismash.sh  $sample ; touch antiSMASH.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_antiSMASH.e -o \$(pwd)/PBS_log/${sample}_antiSMASH.o -n 1  -c 4 --time=48:00:00 --job-name=antiSMASH-${sample} ";
system("$cmd_antiSMASH");
&LOG(OUT,$cmd_antiSMASH);

`cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/antiSMASH/antiSMASH.pdf $dir_antiSMASH/`;

#my $dir_TargetP="$pwd/$dir_SubcellularLocations/6_TargetP";
#TargetP
`mkdir -p  $dir_TargetP`;
my $cmd_TargetP="echo -e \"#!/bin/bash\ncd  $dir_TargetP\;/PERSONALBIO/work/genome/g00/software/biosoftware/targetp2/targetp-2.0/bin/targetp -fasta $protein  -org non-pl ; touch TargetP.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_TargetP.e -o \$(pwd)/PBS_log/${sample}_TargetP.o -n 1  -c 2 --mem=2G  --time=48:00:00 --job-name=TargetP-${sample} ";
system("$cmd_TargetP");
&LOG(OUT,$cmd_TargetP);

#EffectorP
`mkdir -p  $dir_EffectorP`;
my $cmd_EffectorP="echo -e \"#!/bin/bash\ncd  $dir_EffectorP\;sh /PERSONALBIO/work/genome/g00/software/biosoftware/EffectorP-3.0/EffectorP-3.0/EffectorP.sh  $protein; touch EffectorP.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_EffectorP.e -o \$(pwd)/PBS_log/${sample}_EffectorP.o -n 1  -c 4 --mem=2G --time=48:00:00 --job-name=EffectorP-${sample} ";
system("$cmd_EffectorP");
&LOG(OUT,$cmd_EffectorP);


#1_NR
`mkdir -p $dir_nr `;
my $cmd_nr="echo -e \"#!/bin/bash\ncd  $dir_nr\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_NR.sh $protein $sample && touch NR.Done\" |sbatch --job-name=NR-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_nr.e -o \$(pwd)/PBS_log/${sample}_nr.o -n 1 -c 6 --mem=10G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_nr");
&LOG(OUT,$cmd_nr);

#4_Swissprot
`mkdir -p $dir_swissprot `;
my $cmd_swissprot="echo -e \"#!/bin/bash\ncd  $dir_swissprot\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_SwissProt.sh $protein $sample && touch SwissProt.Done\" |sbatch --job-name=SwissProt-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_swissprot.e -o \$(pwd)/PBS_log/${sample}_swissprot.o -n 1 -c 6 --mem=10G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_swissprot");
&LOG(OUT,$cmd_swissprot);

#6_P450
`mkdir -p $dir_p450 `;
my $cmd_p450="echo -e \"#!/bin/bash\ncd  $dir_p450\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_P450.sh $protein $sample && touch P450.Done\" |sbatch --job-name=P450-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_p450.e -o \$(pwd)/PBS_log/${sample}_p450.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_p450");
&LOG(OUT,$cmd_p450);

#7_TCDB
`mkdir -p $dir_tcdb`;
my $cmd_tcdb="echo -e \"#!/bin/bash\ncd  $dir_tcdb\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_TCDB.sh $protein ${sample} && touch TCDB.Done\" |sbatch --job-name=TCDB-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_tcdb.e -o \$(pwd)/PBS_log/${sample}_tcdb.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_tcdb");
&LOG(OUT,$cmd_tcdb);


#8_Pfam
`mkdir -p $dir_pfam `;
my $cmd_pfam="echo -e \"#!/bin/bash\ncd  $dir_pfam\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_Pfam.sh $protein && touch Pfam.Done\" |sbatch --job-name=Pfam-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_pfam.e -o \$(pwd)/PBS_log/${sample}_pfam.o -n 1 -c 6 -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_pfam");
&LOG(OUT,$cmd_pfam);


#9_PHI
`mkdir -p $dir_phi `;
my $cmd_phi="echo -e \"#!/bin/bash\ncd  $dir_phi\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_PHI.sh $protein ${sample} && touch PHI.Done\" |sbatch --job-name=PHI-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_phi.e -o \$(pwd)/PBS_log/${sample}_phi.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_phi");
&LOG(OUT,$cmd_phi);

##7.10 MEROPS
`mkdir -p $dir_merops `;
my $cmd_merops="echo -e \"#!/bin/bash\ncd  $dir_merops\;sh  /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/merops/MEROPS.sh ${sample} $protein && touch MEROPS.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_merops.e -o \$(pwd)/PBS_log/${sample}_merops.o -n 1  -c 8  --job-name=merops-${sample} ";
system("$cmd_merops");
&LOG(OUT,$cmd_merops);



#2_eggNOG
`mkdir -p $dir_eggnog `;
my $cmd_eggnog="echo -e \"#!/bin/bash\ncd  $dir_eggnog\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_eggNOG.sh $protein $sample && touch EggNOG.Done\" |sbatch --job-name=EggNOG-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_eggnog.e -o \$(pwd)/PBS_log/${sample}_eggnog.o -n 1 -c 2 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_eggnog");
&LOG(OUT,$cmd_eggnog);

#5_GO
&wait("$dir_eggnog/EggNOG.Done",60);
`mkdir -p $dir_go `;
my $eggnog_result="${dir_eggnog}/${sample}.annotation.xls";
my $cmd_go="echo -e \"#!/bin/bash\ncd  $dir_go\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_GO.sh $eggnog_result  $sample && touch GO.Done\" |sbatch --job-name=GO-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_go.e -o \$(pwd)/PBS_log/${sample}_go.o -n 1 -c 2 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_go");
&LOG(OUT,$cmd_go);

#3_Secretory_Protein
&wait("$dir_signalp/Signalp.Done",60);
&wait("$dir_tmhmm/Tmhmm.Done",60);

`mkdir -p $dir_sp `;
my $cmd_sp="echo -e \"#!/bin/bash\ncd  $dir_sp\;python /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/secretoryprotein.py $sample && touch Secretory_Protein.Done\" |sbatch --job-name=Secretory_Protein-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_secretoryprotein.e -o \$(pwd)/PBS_log/${sample}_secretoryprotein.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_sp");
&LOG(OUT,$cmd_sp);

&wait("$dir_swissprot/SwissProt.Done",60);
`mkdir -p $dir_t3ss`;
my $cmd_t3ss="echo -e \"#!/bin/bash\ncd  $dir_t3ss\;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/Anno_Fungi_t3ss.sh $protein $sample  && touch t3ss.Done\"|sbatch -p Batch2,Batch5,Batch6,Batch7,Genome -e \$(pwd)/PBS_log/${sample}_t3ss.e -o \$(pwd)/PBS_log/${sample}_t3ss.o -n 1  -c 1 --mem=4G  --job-name=t3ss-${sample} ";
system("$cmd_t3ss");
&LOG(OUT,$cmd_t3ss);


&wait("$dir_antiSMASH/antismash.xls",60);

if( -e "$dir_antiSMASH/antismash/index.html" ){
	`touch $dir_antiSMASH/antismash.done `;
}else{
	`rm -rf $dir_antiSMASH/antismash/`;
	system("$cmd_antiSMASH");
	&LOG(OUT,$cmd_antiSMASH);
}


&wait("$dir_cazy/${sample}.cazy.parse.anno.xls",60);
&wait("$dir_card/${sample}.results",60);
&wait("$dir_dfvf/dfvf.xls",60);
&wait("$dir_signalp/signalp.xls",60);
&wait("$dir_tmhmm/tmhmm_final.txt",60);
&wait("$dir_sp/secretory_protein.xls",60);
&wait("$dir_t3ss/T3SS.txt",60);
&wait("$dir_TargetP/${sample}.protein_final_summary.targetp2",60);
&wait("$dir_nr/${sample}.blastnr_fmt0.result.xls",60);
&wait("$dir_eggnog/${sample}.KOG_annotations.xls",60);
&wait("$dir_kegg/${sample}.kegg.xls",60);
&wait("$dir_swissprot/${sample}.swiss_fmt0.result.xls",60);
&wait("$dir_go/${sample}.GO_annotation.xls",60);
&wait("$dir_p450/${sample}.p450.result.xls",60);
&wait("$dir_tcdb/tcdb.xls",60);
&wait("$dir_pfam/pfam.xls",60);
&wait("$dir_phi/phi.xls",60);
&wait("$dir_merops/MEROPS.Done",60);
&wait("$dir_kegg/KEGG.pdf",160);
&wait("$dir_antiSMASH/antismash/index.html",60);

my $cmd_summary="echo -e \"#!/bin/bash\ncd $pwd;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/summary.sh ${sample} \" |sbatch --job-name=summary-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_summary.e -o \$(pwd)/PBS_log/${sample}_summary.o -n 1 -c 1 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_summary");
&LOG(OUT,$cmd_summary);

my $cmd_circos="echo -e \"#!/bin/bash\ncd $pwd;sh /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/circos/circos.sh ${sample} \" |sbatch --job-name=circos-${sample}-${project} -e \$(pwd)/PBS_log/${sample}_circos.e -o \$(pwd)/PBS_log/${sample}_circos.o -n 1 -c 4 --mem=2G -p Batch2,Batch5,Batch6,Batch7,Genome";
system("$cmd_circos");
&LOG(OUT,$cmd_circos);


###########################SUB####################################
sub parse_Params {
	my($protein,$project,$sample);
	GetOptions(
		"i=s"=>\$protein,
		"p=s"=>\$project,
		"s=s"=>\$sample,
		);
	my $usage=<<"USAGE";
Usage:
	perl Fungi_Annotation.pl -i xxx.protein.faa -p Mg202101011   -s samplename
	-i    <file>         protein  
	-p    <string>       projectID
	-s    <string>       Sample name
	
USAGE
	unless ( $protein && -f $protein && $project && $sample){
	print $usage;
	exit;
	}
	$protein=get_realpath($protein);
	return($protein,$project,$sample);
}


sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}

sub LOG {
	my $OUT=$_[0];
	my $info=$_[1];
	my $nowtime=&GetTime();
	print $OUT "[$nowtime]\t$info\n";
}


sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d:%02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

sub wait {
	my $file=$_[0];
	my $time=$_[1];
	$time||=60;
	$file=get_realpath($file);
	while( ! -e $file){
		sleep ($time);
	}
}
