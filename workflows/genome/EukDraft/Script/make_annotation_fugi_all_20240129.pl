#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV != 19){
	print ">>> $#ARGV\n";
	print " perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/make_annotation_fugi_all.pl 6_SubSystem/1_CAZy/*.cazy.parse.anno.xls 6_SubSystem/2_CARD/*.results 6_SubSystem/3_DFVF/dfvf.xls 7_SubcellularLocations/1_Signal/signalp.xls  7_SubcellularLocations/2_Tmhmm/tmhmm_final.txt 7_SubcellularLocations/3_Secretory_Protein/secretory_protein.xls 7_SubcellularLocations/4_TargetP/*protein_final_summary.targetp2 7_SubcellularLocations/6_T3SS/T3SS.txt 8_Annotation/1_NR/*.blastnr_fmt0.result.xls 8_Annotation/2_eggNOG/*.KOG_annotations.xls 8_Annotation/3_KEGG/*.kegg.xls 8_Annotation/4_SwissProt/*.swiss_fmt0.result.xls 8_Annotation/5_GO/*.GO_annotation.xls 8_Annotation/6_P450/*p450.result.xls 8_Annotation/7_TCDB/tcdb.xls 8_Annotation/8_Pfam/pfam.xls 8_Annotation/9_PHI/phi.xls 8_Annotation/10_MEROPS/*MEROPS.xls 7_SubcellularLocations/7_EffectorP/EffectorP.xls 5_FunctionalElements/10_Final_result/*.protein_final.faa >summary.xls\n";
	exit;
}
`cat $ARGV[19]  |sed "s/(/ /g" |sed "s/)//g" |awk -F "[ :]" '{if ( \$0 ~/^>/){print \$1" "\$4" "\$5}else{print \$0}}' >protein.daa `;
my $faa="protein.daa";
my %hash;
#CAZy
open(CAZY,$ARGV[0]);
while(<CAZY>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{cazy_f}=$a[1];
	$hash{$a[0]}{cazy_class}=$a[5];
}

#CARD
open(CARD,$ARGV[1]);
while(<CARD>){
	chomp;
	my @a=split(/\t/,$_);
	my $record_card="$a[5]($a[6])";
	if(exists $hash{$a[0]}{card} ){		
		$hash{$a[0]}{card}=$hash{$a[0]}{card}."\;".$record_card;
	}else{
		$hash{$a[0]}{card}=$record_card;
	}
}

#VFDf
open(VFDF,$ARGV[2]);
while(<VFDF>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{vfdf}=$a[5];
}

#Signal

open(Signal,$ARGV[3]);
while(<Signal>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{Signal}=$a[0];
}

open(Tmhmm,"cat $ARGV[4]|grep 'Number of predicted TMHs' |sed 's/ Number of predicted TMHs:  /\t/g'|sed 's/# //g' |");
while(<Tmhmm>){
	chomp;
	my @a=split(/\t/,$_);
	#print @a;
	$hash{$a[0]}{Tmhmm}=$a[1];

}

#Secretory_Protein  

open(Secretory,$ARGV[5]);
while(<Secretory>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{Secretory}=$a[0];

}

open(TargetP,$ARGV[6]);
while(<TargetP>){
	chomp;
	my @a=split(/\t/,$_);
	if($a[0]=~/#/){
		next
	}else{
	$hash{$a[0]}{TargetP}=$a[1];
	}
}


#T3SS  
open(T3SS,$ARGV[7]);
while(<T3SS>){
	chomp;
	my @a=split(/\t/,$_);
	if(/true/){
		$hash{$a[1]}{T3SS}=$a[4];
	}
}


#NR
open(NR,$ARGV[8]);
while(<NR>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{NR}=$a[6];
}

#KOG
open(KOG,$ARGV[9]);
while(<KOG>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{KOGID}=$a[1];
	$hash{$a[0]}{KOG_CATE}=$a[2];
	$hash{$a[0]}{KOG_FUN}=$a[3];
}

#KEGG
open(KEGG,$ARGV[10]);
while(<KEGG>){
	chomp;
	my @a=split(/\t/,$_);
	$a[1]=~s/ .*//;
	$hash{$a[0]}{KO}=$a[1];
}

#SWISSPROT
open(SWISS,$ARGV[11]);
while(<SWISS>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{SWISSID}=$a[5];
	$hash{$a[0]}{SWISS_DES}=$a[6];
	($hash{$a[0]}{SYMBOL})=$a[6]=~/GN=(\S+)/;
	$hash{$a[0]}{SYMBOL}||="-";
}

#GO
open(GO,$ARGV[12]);
while(<GO>){
	chomp;
	my @a=split(/\t/,$_);
	if(exists $hash{$a[0]}{GO}){
		$hash{$a[0]}{GO}=$hash{$a[0]}{GO}."\;".$a[1];
	}else{
		$hash{$a[0]}{GO}=$a[1];
	}
}

#6_P450
open(P450,$ARGV[13]);
while(<P450>){
        chomp;
        my @a=split(/\t/,$_);
        $hash{$a[0]}{p450}=$a[5];
}

#TCDB
open(TCDB,$ARGV[14]);
while(<TCDB>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{TCDB}=$a[5];
	$hash{$a[0]}{TCDB_DES}=$a[6];
}

#Pfam
open(PFAM,$ARGV[15]);
while(<PFAM>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{Pfam}=$a[1];
}

#PHI
open(PHI,$ARGV[16]);
while(<PHI>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{phi}=$a[6];
}
#PHI
open(MEROPS,$ARGV[17]);
while(<MEROPS>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{merops}=$a[1];
}


#PHI
#open(Tmhmm,"cat $ARGV[4]|grep 'Number of predicted TMHs' |sed 's/ Number of predicted TMHs:  /\t/g'|sed 's/# //g' |");
open(EffectorP,"cat $ARGV[18]|sed 's/ EVM scaffold.*\tscaffold/\tscaffold/g' | ");
while(<EffectorP>){
	chomp;
	my @a=split(/\t/,$_);
	$hash{$a[0]}{effector_Prediction}=$a[5];
	$hash{$a[0]}{Cytoplasmic_effector}=$a[2];
	$hash{$a[0]}{Apoplastic_effector}=$a[3];
	$hash{$a[0]}{Non_effector}=$a[4];

}


#protein
open(PROTEIN,$faa);

my $header="GeneID\tChr\tStart\tEnd\tnucleotideLength\tStrand\tGenesymbol\tCAZy_Family\tCAZy_Class\tCARD\tDFVF\tSignal\tTmhmm\tSecretory\tTargetP\tT3SS\tNR\tENOG_number\tCOG_categories\tCOG_function\tKEGG_ID\tSWISSID\tSWISS_Description\tGO\tP450\tTCDB\tTCDB_description\tPfam\tPHI\tMEROPS\teffector_Prediction\tCytoplasmic_effector\tApoplastic_effector\tNon_effector";
print "$header\n";
$"="\t";
#>chr_2 1398-2498 + length=366 aa
while(<PROTEIN>){
	chomp;
	my $line=$_;
	if(/^>/){
		my ($geneid,$start,$end,$strand)=$line=~/>(\S+) (\d+)-(\d+) ([+-])/;
		my ($chr)=$geneid=~/(\S+).t\d+/;
		my $length=$end-$start+1;

		if(! exists $hash{$geneid}{vfdf} ){
			$hash{$geneid}{vfdf}="-";
		}
		if(! exists $hash{$geneid}{card} ){
			$hash{$geneid}{card}="-";
		}
		if(! exists $hash{$geneid}{effectorp} ){
			$hash{$geneid}{effectorp}="-";
		}
		if(! exists $hash{$geneid}{effector} ){
			$hash{$geneid}{effector}="-";
		}
		if(! exists $hash{$geneid}{Apoplastic_effector} ){
			$hash{$geneid}{Apoplastic_effector}="-";
		}
		if(! exists $hash{$geneid}{Non_effector} ){
			$hash{$geneid}{Non_effector}="-";
		}
		if(! exists $hash{$geneid}{TargetP} ){
			$hash{$geneid}{TargetP}="-";
		}
		if(! exists $hash{$geneid}{cazy_f} ){
			$hash{$geneid}{cazy_f}="-";
			$hash{$geneid}{cazy_class}="-";
		}
		if( exists $hash{$geneid}{Signal} ){
			$hash{$geneid}{Signal}="+";
		}
		#if( exists $hash{$geneid}{Tmhmm} ){
		#	$hash{$geneid}{Tmhmm}="+";
		#}
		if( exists $hash{$geneid}{Secretory} ){
			$hash{$geneid}{Secretory}="+";
		}
		if(! exists $hash{$geneid}{Signal} ){
			$hash{$geneid}{Signal}="-";
		}
		if(! exists $hash{$geneid}{Tmhmm} ){
			$hash{$geneid}{Tmhmm}="-";
		}
		if(! exists $hash{$geneid}{Secretory} ){
			$hash{$geneid}{Secretory}="-";
		}
		if(! exists $hash{$geneid}{T3SS} ){
			$hash{$geneid}{T3SS}="-";
		}
		
		if(! exists $hash{$geneid}{NR} ){
			$hash{$geneid}{NR}="-";
		}
		if(! exists $hash{$geneid}{SWISSID} ){
			$hash{$geneid}{SWISSID}="-";
			$hash{$geneid}{SWISS_DES}="-";
			$hash{$geneid}{SYMBOL}="-";
		}
		if(! exists $hash{$geneid}{KOGID} ){
			$hash{$geneid}{KOGID}="-";
			$hash{$geneid}{KOG_CATE}="-";
			$hash{$geneid}{KOG_FUN}="-";
		}
		if(! exists $hash{$geneid}{KO} ){
			$hash{$geneid}{KO}="-";
		}
		if(! exists $hash{$geneid}{GO} ){
			$hash{$geneid}{GO}="-";
		}
		if(! exists $hash{$geneid}{p450} ){
			$hash{$geneid}{p450}="-";
		}
		if(! exists $hash{$geneid}{TCDB} ){
			$hash{$geneid}{TCDB}="-";
			$hash{$geneid}{TCDB_DES}="-";
		}
		if(! exists $hash{$geneid}{Pfam} ){
			$hash{$geneid}{Pfam}="-";
		}
		if(! exists $hash{$geneid}{phi} ){
			$hash{$geneid}{phi}="-";
		}
		if(! exists $hash{$geneid}{merops} ){
			$hash{$geneid}{merops}="-";
		}
		print "$geneid\t$chr\t$start\t$end\t$length\t$strand\t$hash{$geneid}{SYMBOL}\t$hash{$geneid}{cazy_f}\t$hash{$geneid}{cazy_class}\t$hash{$geneid}{card}\t$hash{$geneid}{vfdf}\t$hash{$geneid}{Signal}\t$hash{$geneid}{Tmhmm}\t$hash{$geneid}{Secretory}\t$hash{$geneid}{TargetP}\t$hash{$geneid}{T3SS}\t$hash{$geneid}{NR}\t$hash{$geneid}{KOGID}\t$hash{$geneid}{KOG_CATE}\t$hash{$geneid}{KOG_FUN}\t$hash{$geneid}{KO}\t$hash{$geneid}{SWISSID}\t$hash{$geneid}{SWISS_DES}\t$hash{$geneid}{GO}\t$hash{$geneid}{p450}\t$hash{$geneid}{TCDB}\t$hash{$geneid}{TCDB_DES}\t$hash{$geneid}{Pfam}\t$hash{$geneid}{phi}\t$hash{$geneid}{merops}\t$hash{$geneid}{effector_Prediction}\t$hash{$geneid}{Cytoplasmic_effector}\t$hash{$geneid}{Apoplastic_effector}\t$hash{$geneid}{Non_effector}\n";
	}
}





