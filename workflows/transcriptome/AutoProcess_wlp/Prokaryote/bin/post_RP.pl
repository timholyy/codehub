#!perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $dir_hp="/PERSONALBIO/work/transcriptome/t00/software/biosoftware/transterm_hp_v2.09/";
my $dir_elph="elph";
my $dir_seq_db="/Business/psn_company/t01/public/Database/";


my $usage=<<"USAGE";
	Usage:
		perl $0 <gi_file> <RP_dir> <db_dir> <Genome_file> <mRNA_list>
USAGE

my ($gi,$RP_dir,$db_dir,$G_file,$mRNA)=@ARGV;
$db_dir=~s/,.*//g;
$db_dir=~s/\/*$//g;
$db_dir=~s/\/[^\/]+$//g;
#my $gi="/home/R05/R201706007/RPL20170742/Database/DNA/gi";
#my $RP_dir="/home/R05/R201706007/RPL20170742/08_Rockhopper";
#my $G_file="/home/R05/R201706007/RPL20170742/Database/DNA/genome.fa";
#my $mRNA="/home/R05/R201706007/RPL20170742/Database/Protein/orf.fa";

if(! -d "$RP_dir/Novol"){`mkdir "$RP_dir/Novol"`};
if(! -d "$RP_dir/Antisense"){`mkdir "$RP_dir/Antisense"`};
if(! -d "$RP_dir/UTR"){`mkdir "$RP_dir/UTR"`};
if(! -d "$RP_dir/TSS_TTS"){`mkdir "$RP_dir/TSS_TTS"`};
if(! -d "$RP_dir/Operons"){`mkdir "$RP_dir/Operons"`};

#if(! -d "$RP_dir/IntaRNA"){`mkdir "$RP_dir/IntaRNA"`};
if(! -d "$RP_dir/sRNA"){`mkdir "$RP_dir/sRNA"`};

my $blastNR="$RP_dir/Novol/novol_transcript.blast.nr";
my $blastegg="$RP_dir/Novol/novol_transcript.blast.eggnog";
my $blastswiss="$RP_dir/Novol/novol_transcript.blast.uniprot";

my $novol_tmp="$RP_dir/Novol/novol_tmp";
my $novolTXT_out="$RP_dir/Novol/novol_transcript.txt";
my $novolBED_out="$RP_dir/Novol/novol_transcript.bed";
my $novolFA_out="$RP_dir/Novol/novol_transcript.fa";

my $antiTXT_out="$RP_dir/Antisense/antisense_transcript.txt";
my $UndetermindTXT_out="$RP_dir/Undetermind/undetermind_transcript.txt";
my $TSS_TTS_TXT_out="$RP_dir/TSS_TTS/TSS_TTS.txt";
my $Operons_out="$RP_dir/Operons/Operons.txt";
my $UTRTXT_out="$RP_dir/UTR/UTR.txt";
my $bed5_out="$RP_dir/UTR/UTR5.bed";
my $bed3_out="$RP_dir/UTR/UTR3.bed";
my $fa5_out="$RP_dir/UTR/UTR5.fa";
my $fa3_out="$RP_dir/UTR/UTR3.fa";
my $terminators_out="$RP_dir/UTR/terminators.txt";

my $terminators="Chromosome	Gene	TermStart	TermEnd	Strand	5'tail	5'stem-loop-3'temp	3'tail\n";
my $TSS_TTS="TSS	TTS	Chromoeome	Strand	GeneName	Product\n";
my $novolTXT="ID	Chromosome	Start	End	Strand	Lentgh	UniProt	eggNOG	Description\n";
my $antiTXT="ID	Chromosome	Start	End	Strand	Lentgh	Name\n";
my $UTRTXT="Chromosome	Start	End	Name	Strand	Length\n";
my $operons="Chromosome	Start	Stop	Strand	Number of Genes	Genes\n";
my $All_up25fa="cat";
my (%TSS_TTS,%antiTXT,%UTRTXT,%bed3,%bed5,%novolBED,%operons,%terminators);

my %gi_list=%{&GI($gi)};
print Dumper(\%gi_list);
my ($sys_DB);

foreach my $ref (keys %gi_list) {
	my $chr_all=$gi_list{$ref}{all};
	my $gi_id=$gi_list{$ref}{gi_id};
	my $NC_id=$gi_list{$ref}{NC_id};

	my $transcript_file="$RP_dir/$NC_id\_transcripts.txt";
	my $operons_file="$RP_dir/$NC_id\_operons.txt";
	$transcript_file=~s/\.\d//g;
	$operons_file=~s/\.\d//g;
	print $transcript_file,"\n";
	if(-f $transcript_file){
		
		open F,$transcript_file;
		while (<F>) {
	        next unless(/\S/);
	        chomp;
	        next if(/^Transcription/);
	        my ($sTP,$sTL,$eTL,$eTP,$Strand,$Symbol,$Name,$Product)=(split(/\t/,$_))[0,1,2,3,4,5,6,7];
		if(($sTP ne "") and ($eTP ne "")){
			$TSS_TTS{"$sTP	$eTP	$NC_id	$Strand	$Name	$Product\n"}=1;
		}
	        if(($sTP ne "") and ($sTL ne "") and ($sTL ne $sTP) ){
	                if($Strand eq "+"){
	                        my $l_utr=$sTL-$sTP+1;my $sTP_new=$sTP-1;
	                        $bed5{"$chr_all	$sTP_new	$sTL	5_UTR|$Name	0	$Strand\n"}=1;
	                        $UTRTXT{"$NC_id	$sTP	$sTL	5_UTR|$Name|	$Strand	$l_utr\n"}=1;
	        }elsif($Strand eq "-"){
	                        my $l_utr=1-$sTL+$sTP;my $sTL_new=$sTL-1;
	                        $bed3{"$chr_all	$sTL_new	$sTP	3_UTR|$Name	0	$Strand\n"}=1;
	                        $UTRTXT{"$NC_id	$sTL	$sTP	3_UTR|$Name	$Strand	$l_utr\n"}=1;
	                }
	        }
        	if(($eTP ne "") and ($eTL ne "") and ($eTP ne $eTL)){
        	        if($Strand eq "+"){
        	                my $l_utr=1+$eTP-$eTL;my $eTL_nes=$eTL-1;
        	                $bed3{"$chr_all	$eTL_nes	$eTP	3_UTR|$Name	0	$Strand\n"}=1;
        	                $UTRTXT{"$NC_id	$eTL	$eTP	3_UTR|$Name	$Strand	$l_utr\n"}=1;
        	      }elsif($Strand eq "-"){
        	                my $l_utr=1-$eTP+$eTL;my $eTP_new=$eTP-1;
        	                $bed5{"$chr_all	$eTP_new	$eTL	5_UTR|$Name	0	$Strand\n"}=1;
        	                $UTRTXT{"$NC_id	$eTP	$eTL	5_UTR|$Name	$Strand	$l_utr\n"}=1;
        	       }
        	}
		next unless($Name=~/predicted/);
		if($Product =~ /antisense: (.+)$/){
        	        my $name_anti=$1;
        	        if($Strand eq "-"){($sTP,$eTP)=($eTP,$sTP)};
        	        my $lTP=$eTP-$sTP+1;
        	        $antiTXT{"anti_id	$NC_id	$sTP	$eTP	$Strand	$lTP	$name_anti\n"}=1;
        	}elsif($Strand ne "?"){
        	        if($Strand eq "-"){($sTP,$eTP)=($eTP,$sTP)};
        	        my $lTP=$eTP-$sTP+1;my $sTP_new=$sTP-1;
        	        #$novolTXT{}{"$chr_all	$sTP	$eTP	$Strand	$lTP\n"}=1;
	                $novolBED{"novo_id	$chr_all	$sTP_new	$eTP	$Strand	$lTP\n"}{"$chr_all	$sTP_new	$eTP	novo_id	0	$Strand\n"}=1;
		}
	}
	close F;
}

	if(-f $operons_file){
	open F2,"$operons_file";
	while (<F2>) {
        next unless(/\S/);
        chomp;
        next if(/^Start/);
        my ($Start,$Stop,$Strand,$Number,$Genes)=(split(/\t/,$_));
		$operons{"$NC_id	$Start	$Stop	$Strand	$Number	$Genes\n"}=1;

	}
	close F2;
	}

	
	my $fna="$db_dir/$NC_id/$NC_id.fna";
	print ">>>>>>>>>>>>>>>>>>>>>>$fna\n\n";
	my $ptt="$db_dir/$NC_id/$NC_id.ptt";
	my $up25="$db_dir/$NC_id/$NC_id.up25.bed";
	my $up25fa="$db_dir/$NC_id/$NC_id.up25.fa";
	my $terminators_pre="$db_dir/$NC_id/$NC_id.terminators_pre.txt";
	print $ptt,"\n";
	if(-f $ptt){
		my $sys_DB_tmp.="$dir_hp/transterm -p $dir_hp/expterm.dat $fna $ptt > $terminators_pre\n";
		$sys_DB_tmp.="perl $Bin/post_transterm.pl $terminators_pre $db_dir/$NC_id.terminators.txt\n";
		print "\n>>>PROGRAM: \n$sys_DB_tmp\n";
		`$sys_DB_tmp`;
		open F3,"$db_dir/$NC_id.terminators.txt";
		while (<F3>) {
			next unless(/\S/);
			next if(/^Gene\s/);
			chomp;
			$terminators{"$NC_id	$_\n"}=1;
		}
		close F3;
	
		$sys_DB.="\nawk 'BEGIN{FS=OFS=\"\\t\";chr=\"$chr_all\"}\$2==\"+\"{split(\$1,a,\".\");if(a[1]>24){print chr,a[1]-25,a[1],\"Upstream25|\"\$6\"|\"\$5,\"0\",\$2}}\$2==\"-\"{split(\$1,a,\".\");if(a[3]>0){print chr,a[3],a[3]+25,\"Upstream25|\"\$6\"|\"\$5,\"0\",\$2}}' $ptt > $up25\n";
		$sys_DB.="bedtools getfasta -fi $fna -bed $up25 -fo $up25fa -name -s\n\n";
		$All_up25fa.=" $up25fa";
	}
	
}

`$sys_DB `;
$All_up25fa.=" > $RP_dir/UTR/up25.fa";

open R,">$RP_dir/run_tmp0.sh";
print R "$sys_DB\n\n";
print R "$All_up25fa";
close R;
`$sys_DB`;
`$All_up25fa `;

my $sys_DB2="$dir_elph $RP_dir/UTR/up25.fa LEN=6 > $RP_dir/UTR/ELPH.RBS\n";
$sys_DB2.="sed -n '/Seq.no/,\$p' $RP_dir/UTR/ELPH.RBS |awk 'BEGIN{OFS=\"\\t\"}{if(NF==7){if(\$3~/[A-Z]/){\$3=\"-\\t\"\$3}else{\$4=\$4\"\\t-\"};print \$1,\$2,\$3,\$4,\$5,\$6,\$7}else if(NF==8){print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8}else{}}' > $RP_dir/UTR/ELPH_report.txt\n";


#open R,">$RP_dir/To_194_ELPH.sh";
print "$sys_DB2";
#close R;
`$sys_DB2 `;

my $anti_num=10000;
my $novo_num=10000;

open R2,">$novolBED_out";
open R1,">$novol_tmp";
print R1 $novolTXT;
foreach my $novel_txt (keys %novolBED) {
	my $key=$novel_txt;
	$novo_num++;
	my $novo_id=$novo_num;
	$novo_id=~s/^1/Novo_/g;
	$novel_txt=~s/novo_id/$novo_id/g;
	print R1 $novel_txt;

	foreach my $term (keys %{$novolBED{$key}}) {
		$term=~s/novo_id/$novo_id/g;
		print R2 $term;
	}
}
close R1;
close R2;

open R1,">$bed5_out";
foreach my $term (keys %bed5) {
	print R1 $term;
}
close R1;

open R1,">$bed3_out";
foreach my $term (keys %bed3) {
	print R1 $term;
}
close R1;

open R1,">$UTRTXT_out";
print R1 $UTRTXT;
foreach my $term (keys %UTRTXT) {
	print R1 $term;
}
close R1;

open R1,">$terminators_out";
print R1 $terminators;
foreach my $term (keys %terminators) {
	print R1 $term;
}
close R1;


open R1,">$antiTXT_out";
print R1 $antiTXT;
foreach my $term (keys %antiTXT) {
	$anti_num++;
	my $anti_id=$anti_num;
	$anti_id=~s/^1/Anti_/g;
	$term=~s/anti_id/$anti_id/g;
	print R1 $term;
}
close R1;

open R1,">$TSS_TTS_TXT_out";
print R1 $TSS_TTS;
foreach my $term (keys %TSS_TTS) {
	print R1 $term;
}
close R1;

open R1,">$Operons_out";
print R1 "$operons";
foreach my $term (keys %operons) {
	print R1 $term;
}
close R1;

my $sys1="bedtools getfasta -name -fi $G_file -bed $novolBED_out -fo $novolFA_out \n";
$sys1.="bedtools getfasta -name -fi $G_file -bed $bed5_out -fo $fa5_out \n";
$sys1.="bedtools getfasta -name -fi $G_file -bed $bed3_out -fo $fa3_out \n\n";
print "\n\n$sys1\n\n";
`$sys1`;


#my $sys2="bsub -q psnpublic -p 8 -o swiss.%J.o blastx -db $dir_seq_db/swissprot/uniprot_sprot.fasta -query $novolFA_out -out $blastswiss -evalue 0.00001 -outfmt 7 -num_threads 8\n";

my $sys2="diamond blastx -d /PERSONALBIO/work/transcriptome/Datum/Database/Swissport/uniprot_sprot.fasta.dmnd -q $novolFA_out -o $blastswiss -e 0.00001 -f 5 -p 12 --more-sensitive --max-target-seqs 5\n";


#$sys2.="bsub -q psnpublic -p 8 -o egg.%J.o blastx -db $dir_seq_db/eggNOG/eggnogv4.proteins.all.fa -query $novolFA_out -out $blastegg -evalue 0.00001 -outfmt 7 -num_threads 8\n";

$sys2.="diamond blastx -d /PERSONALBIO/work/transcriptome/Datum/Database/eggnog_mapper_DB/EGGNOG_SpDB/Bacteria/eggnog_proteins.dmnd -q $novolFA_out -o $blastegg -e 0.00001 -f 5 -p 12 --more-sensitive --max-target-seqs 5\n";

$sys2.="diamond blastx -d /PERSONALBIO/work/transcriptome/Datum/Database/NR/Bacteria.fa.dmnd -q $novolFA_out -o $blastNR -e 0.00001 -f 5 -p 12 --more-sensitive --max-target-seqs 5\n";

my $sys3.="cd $RP_dir/ && perl $Bin/addNovoname.pl $novol_tmp $blastswiss $blastegg $blastNR $novolTXT_out $novolFA_out sRNA $mRNA > $RP_dir/To_194_sRNA_mRNA_target.sh\n\n";

my $sys4.="cd $RP_dir/sRNA && mkdir Structrue && RNAfold < RNAPredict_transcript.fa > Structrue/RNAfold.txt && mv *ps Structrue/\n";

open R,">$RP_dir/diamond_blast.sh";
print R "$sys2";
close R;

open R,">$RP_dir/run_tmp1.sh";
print R "Quick_Sbatch.pl -i $RP_dir/diamond_blast.sh -o $RP_dir/ -n 6 -m 40GB\n";
close R;

open R,">$RP_dir/run_tmp2.sh";
print R "$sys3";
close R;

open R,">$RP_dir/run_tmp3.sh";
print R "$sys4";
close R;
sub GI{
        my $gi_file=$_[0];
        my %gi;
        my $i=0;
        open G,$gi_file;
        while (<G>) {
                chomp;
                next unless(/\S/);
                my ($gi,$ref)=split(/\t/,$_);
                my $head="gi|$gi|ref|$ref|";
		my ($NC_id,$gi_id)=($ref,$gi);
                if($gi eq "unknown"){
                        $i++;
                        my $gi_tmp=900000000+$i;
                        my $ref_tmp=90000+$i;
                        $head="gi|$gi_tmp|ref|NC_$ref_tmp.1|";
			$gi_id=$gi_tmp;
			$NC_id="NC_$ref_tmp.1";

                }
                $gi{$ref}{all}=$head;
                $gi{$ref}{gi_id}=$gi_id;
                $gi{$ref}{NC_id}=$NC_id;
        }
        close G;
        return(\%gi);
}
