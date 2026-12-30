#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use ScriptManager;
use Data::Dumper;
use Thread;
use Thread::Queue;
use threads::shared;

use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#																					  #
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my %config=&Command_option();
my $iterm_ID=$config{"iterm_ID"};
my $out_dir=&ABSOLUTE_DIR($config{"outdir"});
mkdir $out_dir unless(-d $out_dir);
my $LOG_file=$out_dir."/log.".&GetTime();
print "program start at ",`date`,"see $LOG_file for more information!!!\n";
my $run_log;
open $run_log,">$LOG_file";
print $run_log "##program start at ",`date`,"##see $LOG_file for more information!!!\n";
&config_check(\%config,$run_log);
my $species=$config{"Annotation"}{"species"};
#my $quick_sbatch=$config{"pro"}{"quick_sbatch"};
my $quick_sbatch=$config{"pro"}{"quick_sbatch"};
my $trinity_dir=$config{"pro"}{"trinity"};
my $primer3=$config{"pro"}{"primer3"};
my @samples=sort keys %{$config{"SampleInfo"}{"fastq"}};

my $str_spec="--SS_lib_type ".$config{"str_spec"};
$str_spec="" if($config{"str_spec"} eq "NO");

############################process########################
#####Triniy
###########################################################
my $Assembly_dir = $out_dir."/01_Assembly" ;
mkdir $Assembly_dir unless(-d $Assembly_dir);



if ($config{"Assembly"}{"trinity"} eq "yes") {
	#my $assembly_queue=LSF::JobQueue->new("-q"=> "psnvip");
	#$assembly_queue->start_queue();
	mkdir "$Assembly_dir/LOG";

	my $trinity_cmd = "perl ".$config{"pro"}{"trinity_v2.10"}."/Trinity --seqType fq --max_memory 50G --samples_file $out_dir/dataset/samplefile.txt  --min_kmer_cov 3 $str_spec --output $Assembly_dir/trinity_out_dir  --CPU 8 --full_cleanup --grid_exec \"/PERSONALBIO/work/transcriptome/t00/software/biosoftware/HpcGridRunner-1.0.2/hpc_cmds_GridRunner.pl -c \"";
	$trinity_cmd.=" --jaccard_clip " if ($species eq "fungi");

	open Assembly,">$Assembly_dir/LOG/$iterm_ID.assembly.sh";
	print Assembly $trinity_cmd,"\n";
	print $run_log $trinity_cmd,"\n";
	close Assembly;
	my $trinity_sbatch_command="perl $quick_sbatch -i $Assembly_dir/LOG/$iterm_ID.assembly.sh -p Batch2 -n 10 -m 60G -o  $Assembly_dir/LOG/ -J $iterm_ID.assembly.sh ";
	
	`perl $quick_sbatch -i $Assembly_dir/LOG/$iterm_ID.assembly.sh -p Batch3 -n 10 -m 200G -o  $Assembly_dir/LOG/ -J $iterm_ID.assembly.sh `;
	#$assembly_queue->add_job("-n"=>2,"-R"=>"span[hosts=1]","-e" => "$Assembly_dir/LOG/$iterm_ID.trinity.%J.e" ,"-o" => "$Assembly_dir/LOG/$iterm_ID.trinity.%J.o" , $trinity_cmd );
	#$assembly_queue->ended();
	print $run_log "Trinity assembly:",`date`,$trinity_cmd,"\n";
#	`cp $Assembly_dir/trinity_out_dir/trinity_out_dir.Trinity.fasta   $Assembly_dir/Trinity.fa `;
}

my ($transcript,$unigene) = ($config{"transcript"},$Assembly_dir."/Unigene.fa");
unless (-f $unigene) {
	my $rm_lt300_command="sh $Bin/Assembly/rm_lt300bp.sh $Assembly_dir/trinity_out_dir.Trinity.fasta >  $Assembly_dir/Trinity.fasta ";
	print $run_log "remove transcript under 300bp:",`date`,$rm_lt300_command,"\n";
	`$rm_lt300_command `;
	print $run_log "rm length < 300 seq",`date`,$rm_lt300_command,"\n";

	my $unigene_clust_command=join(" ","perl",$Bin."/Assembly/Get_Unigene.pl","-transcript",$transcript,"-o",$unigene);
	print $run_log "Unigene clust:",`date`,$unigene_clust_command,"\n";
	`$unigene_clust_command `;
	print $run_log "Assembly stat:",`date`,"perl $Bin/Assembly/Assembly_stat.pl -t $Assembly_dir/Trinity.fasta -u $Assembly_dir/Unigene.fa -o $Assembly_dir\n";
	`perl $Bin/Assembly/Assembly_stat.pl -t $Assembly_dir/Trinity.fasta -u $Assembly_dir/Unigene.fa -o $Assembly_dir `;
}
=split unigene
unless (-d "$Assembly_dir/split_unigene" ) {
	my $unigene_split_command=join(" ","perl",$Bin."/Assembly/split_fa.pl","-i",$unigene,"-o","$Assembly_dir/split_unigene","-n 20");
	print $run_log "Split unigene :",`date`,$unigene_split_command,"\n";
	`$unigene_split_command`;
}
=cut
#############################process########################
######Annotation
############################################################
print $run_log "##Annotation start at  ",`date`;
my $Annotation_dir = $out_dir."/02_Annotation";
mkdir $Annotation_dir unless(-d $Annotation_dir);
my ($NR_dir,$go_dir,$kegg_dir,$eggNOG_dir,$swissprot_dir,$pfam_dir)=($Annotation_dir."/BlastNR",$Annotation_dir."/GO",$Annotation_dir."/KEGG",$Annotation_dir."/eggNOG",$Annotation_dir."/Swissprot",$Annotation_dir."/PFAM");
map {mkdir $_ unless(-d $_)}($NR_dir,$Annotation_dir."/Split_xml",$go_dir,$kegg_dir,$eggNOG_dir,$swissprot_dir,$pfam_dir);
mkdir $Annotation_dir."/LOG" unless(-d $Annotation_dir."/LOG");
#blast NR
my $NR_xml="$NR_dir/blast.nr.xml";
my $NR_table="$NR_dir/table";
my $member=$config{"eggNOG"}{"member"};
my $funccat=$config{"eggNOG"}{"funccat"};
#my @unigene_fas=glob("$Assembly_dir/split_unigene/*fa");
#


#my $annotation_exp_queue=LSF::JobQueue->new("-q"=> "psnvip");
#$annotation_exp_queue->start_queue();

#my %runningjobs;
open Annotation_SH,">$Annotation_dir/$iterm_ID.Annotation.sh";

if ($config{"Annotation"}{"nr"} eq "yes") {
	`rm  $NR_dir/blast.nr.xml`;

	my $NR_run=$NR_dir."/LOG";
	mkdir $NR_run unless(-d $NR_run);
	open NR,">$NR_run/$iterm_ID.nr.sh";
	my $nr_command = "diamond blastx -q $unigene -d ".$config{'NR_diamond'}{$species}." -o $NR_dir/blast.nr.xml -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5";
	print NR $nr_command,"\n";
	print $run_log $nr_command,"\n";
	close NR;
	my $nr_sbatch_command="perl $quick_sbatch -i $NR_run/$iterm_ID.nr.sh  -n 8 -o  $NR_run -J $iterm_ID.nr.sh -m 30G";
	print $run_log "slurm:$nr_sbatch_command","\n";
	#`$nr_sbatch_command` ;
	print Annotation_SH "sh $NR_run/$iterm_ID.nr.sh\n";
	#$runningjobs{"NR"}=$annotation_exp_queue->add_job("-n"=>4,"-R"=>"span[hosts=1]","-e" => "$NR_dir/LOG/$iterm_ID.nr.sh.%J.e" ,"-o" => "$NR_dir/LOG/$iterm_ID.nr.sh.%J.o" , "sh $NR_dir/LOG/$iterm_ID.nr.sh" );
	sleep 10;
}

if ($config{"Annotation"}{"eggnog_mapper2go"} eq "yes") {
	my $go_run=$go_dir."/LOG";
	my $go_split=$go_dir."/Split";
	mkdir $go_run unless(-d $go_run);
	mkdir $go_split unless(-d $go_split);

	open SH,">$go_run/$iterm_ID.eggnog_mapper2go.sh";
	open SH_tmp,">$go_run/$iterm_ID.eggnog_mapper2go_tmp.sh";
	print $run_log "##eggnog-mapper2GO:",`date`;
	my $eggnog_mapper2go_dir=$config{"pro"}{"eggnog_mapper2go"};
	#print $run_log "source /Business/psn_company/t10/software/miniconda3/bin/activate eggnog-mapper\n\n $eggnog_mapper2go_dir -i $unigene  --output Annotation --output_dir $go_split  -m diamond  --data_dir  " .$config{'eggNOG_mapper2GO'}{$species}." --genepred search --itype genome --cpu 16 --evalue 0.00001 --usemem  --sensmode more-sensitive \n\nless -S $go_split/Annotation.emapper.annotations|cut -f1,10|grep -v \"^#\"|grep -vP \"\\t-\"| sed 's/_[0-9]\\tGO/\\tGO/' > $go_split/eggnog_map.txt\n";
	#print SH "source /Business/psn_company/t10/software/miniconda3/bin/activate eggnog-mapper\n\n $eggnog_mapper2go_dir -i $unigene  --output Annotation --output_dir $go_split  -m diamond  --data_dir  " .$config{'eggNOG_mapper2GO'}{$species}." --genepred search --itype genome --cpu 16 --evalue 0.00001 --usemem --sensmode more-sensitive \n\nless -S $go_split/Annotation.emapper.annotations|cut -f1,10|grep -v \"^#\"|grep -vP \"\\t-\"| sed 's/_[0-9]\\tGO/\\tGO/' > $go_split/eggnog_map.txt \n";
	print $run_log "source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/miniconda3/bin/activate eggnog-mapper\n\n $eggnog_mapper2go_dir -i $unigene  --output Annotation --output_dir $go_split  -m diamond  --data_dir  " .$config{'eggNOG_mapper2GO'}{$species}." --genepred search --itype genome --cpu 16  --usemem  --sensmode more-sensitive --go_evidence all --dbmem \n\nless -S $go_split/Annotation.emapper.annotations|cut -f1,10|grep -v \"^#\"|grep -vP \"\\t-\"| sed 's/_[0-9]\\tGO/\\tGO/' > $go_split/eggnog_map.txt\n";
	print SH "source /PERSONALBIO/work/transcriptome/t00/software/biosoftware/miniconda3/bin/activate eggnog-mapper\n\n $eggnog_mapper2go_dir -i $unigene  --output Annotation --output_dir $go_split  -m diamond  --data_dir  " .$config{'eggNOG_mapper2GO'}{$species}." --genepred search --itype genome --cpu 16 --usemem --sensmode more-sensitive --go_evidence all --dbmem \n\nless -S $go_split/Annotation.emapper.annotations|cut -f1,10|grep -v \"^#\"|grep -vP \"\\t-\"| sed 's/_[0-9]\\tGO/\\tGO/' > $go_split/eggnog_map.txt \n";
	print SH_tmp "sh $go_run/$iterm_ID.eggnog_mapper2go.sh";
	my $go_kegg_sbatch_command="perl ".$quick_sbatch." -i $go_run/$iterm_ID.eggnog_mapper2go_tmp.sh -o $go_run/ -n 8 -J $iterm_ID.eggnog_mapper2go.sh -m 60G";
	print $run_log "sbatch:$go_kegg_sbatch_command","\n";
	# `$go_kegg_sbatch_command` ;
	print SH "cat  $go_split/eggnog_map.txt > $go_dir/eggnog_map.txt \n" if($config{"Annotation"}{"eggnog_mapper2go"} eq "yes" );
	close SH;

	print Annotation_SH "sh $go_run/$iterm_ID.eggnog_mapper2go.sh\n";
	# `cat $go_split/eggnog_map.txt  > $go_dir/eggnog_map.txt` if($config{"Annotation"}{"eggnog_mapper2go"} eq "yes" );
#	$annotation_exp_queue->add_job("-e" => "$go_run/$iterm_ID.eggnog_mapper2go.sh.%J.e" ,"-o" => "$go_run/$iterm_ID.eggnog_mapper2go.sh.%J.o" , "sh $go_run/$iterm_ID.eggnog_mapper2go.sh" );
}
#	#eggNOG

if ($config{"Annotation"}{"KEGG"} eq "yes") {
	my $KEGG_run=$kegg_dir."/LOG";
	mkdir $KEGG_run unless(-d $KEGG_run);
	open KEGG,">$KEGG_run/$iterm_ID.KEGG.sh";

	my $KEGG_command="diamond blastx -q $unigene -d ".$config{"KEGG_diamond"}{$species}." -o $kegg_dir/blast.KEGG.result -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 5";
	print KEGG $KEGG_command,"\n";
	print $run_log $KEGG_command,"\n";
	#my $KEGG_sbatch_command="perl ".$quick_sbatch." -i $KEGG_run/blast.KEGG.sh -o $KEGG_run/ -p 8";
	#print $run_log "sbatch:$KEGG_sbatch_command","\n";

	#`$KEGG_sbatch_command` ;
	
	my $kobas_command="kobas-annotate -k ".$config{"pro"}{"kobas"}." -i $kegg_dir/blast.KEGG.result -t blastout:tab -s ko -o $kegg_dir/ko.txt ";
	print $run_log "kobas:$kobas_command","\n";
	print KEGG "source  /PERSONALBIO/work/transcriptome/t00/software/biosoftware/miniconda3/bin/activate kobas\n";
	print KEGG  $kobas_command,"\n";
	close KEGG;

	#open KOBAS,">$KEGG_run/blast.kobas.sh";
	#print KOBAS "source /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/anaconda2/bin/activate kobas\n";
	#print KOBAS  $kobas_command,"\n";
	my $kegg_sbatch_command="perl ".$quick_sbatch." -i $KEGG_run/$iterm_ID.KEGG.sh -o $KEGG_run/ -n 8 -J $iterm_ID.KEGG.sh -run_all_cmd -m 20G";
	print $run_log "kobas:$kegg_sbatch_command","\n";
	# `$kegg_sbatch_command`;
	print Annotation_SH "sh $KEGG_run/$iterm_ID.KEGG.sh\n";
	#$annotation_exp_queue->add_job("-n"=>4,"-R"=>"span[hosts=1]","-e" => "$kegg_dir/LOG/$iterm_ID.KEGG.sh.%J.e" ,"-o" => "$kegg_dir/LOG/$iterm_ID.KEGG.sh.%J.o" , "sh $kegg_dir/LOG/$iterm_ID.KEGG.sh" );
	sleep 10;
}
#	#Swissprot
if ($config{"Annotation"}{"swissprot"} eq "yes") {
	my $SWISS_run=$swissprot_dir."/LOG";
	mkdir $SWISS_run unless(-d $SWISS_run);
	open SWISS,">$SWISS_run/blast.SWISS.sh";
	my $swissprot_command="diamond blastx -q $unigene -d ".$config{"swissprot_diamond"}{"all"}." -o $swissprot_dir/blast.swissprot.xml -e 0.00001 -f 5 -p 20 --more-sensitive --max-target-seqs 5";
	print SWISS $swissprot_command,"\n";
	print $run_log $swissprot_command,"\n";
	close SWISS;
	my $SWISS_sbatch_command="perl ".$quick_sbatch." -i $SWISS_run/blast.SWISS.sh -o $SWISS_run/ -n 8  -J $iterm_ID.blast.SWISS.sh -m 20G";
	print $run_log "sbatch:$SWISS_sbatch_command","\n";
	# `$SWISS_sbatch_command` ;

	print Annotation_SH "sh $SWISS_run/blast.SWISS.sh\n";
	#$annotation_exp_queue->add_job("-n"=>4,"-R"=>"span[hosts=1]","-e" => "$swissprot_dir/LOG/$iterm_ID.SWISS.sh.%J.e" ,"-o" => "$swissprot_dir/LOG/$iterm_ID.SWISS.sh.%J.o" , "sh $swissprot_dir/LOG/$iterm_ID.SWISS.sh" );

	sleep 10;
}

my $structure_dir=$out_dir."/07_Structure";
if ($config{"Annotation"}{"Pfam"} eq "yes"||$config{"Structure"}{"ORF"} eq "yes" ) {
	if (!-f "$structure_dir/ORF/Unigene.fa.transdecoder.pep"||$config{"Structure"}{"ORF"} eq "yes") {
		mkdir $structure_dir unless(-d $structure_dir);
		my $orf_dir=$structure_dir."/ORF";
		mkdir $orf_dir unless(-d $orf_dir);
		mkdir $orf_dir."/LOG" unless(-d $orf_dir."/LOG");
		open SH,">$orf_dir/LOG/$iterm_ID.orf.sh" ;
		print $run_log "ORF start at :",`date`;
		my $LongOrfs_command="$config{pro}{transdecoder}/TransDecoder.LongOrfs -t $unigene -O $orf_dir/tmp\n";
		print $run_log $LongOrfs_command,"\n";
		print SH $LongOrfs_command,"\n";

		###blast track##
		my $longorfs="$structure_dir/tmp/longest_orfs.pep";

		my $orf_blast_command="blastp -query $longorfs -db $config{swissprot_diamond}{all} -max_target_seqs 1 -outfmt 6 -evalue 1e-5 -num_threads 30 -out $orf_dir/tmp/blastp.outfmt6";
		my $pfam_command="hmmscan --cpu 30 --domtblout $structure_dir/tmp/pfam.domtblout /path/to/Pfam-A.hmm $longorfs";

		my $Predict_command="$config{pro}{transdecoder}/TransDecoder.Predict -t $unigene -O $structure_dir/ORF/tmp --single_best_only ";
		print $run_log $Predict_command,"\n";
		print SH $Predict_command,"\n";
		
		print SH "cp $orf_dir/tmp/Unigene.fa.transdecoder* $orf_dir/\n";
		close SH;
		my $ORF_sbatch_command="perl ".$quick_sbatch." -i $orf_dir/LOG/$iterm_ID.orf.sh -o $orf_dir/LOG/ -n 4   -J $iterm_ID.orf.sh -run_all_cmd ";
		print $run_log "sbatch:$ORF_sbatch_command","\n";
		# `$ORF_sbatch_command` ;

		print Annotation_SH "sh $orf_dir/LOG/$iterm_ID.orf.sh\n";
		#`$LongOrfs_command `;
		# $Predict_command `;
		#`cp $orf_dir/tmp/Unigene.fa.transdecoder* $orf_dir/ `;
#		$annotation_exp_queue->add_job("-e" => "$orf_dir/LOG/$iterm_ID.orf.sh.%J.e" ,"-o" => "$orf_dir/LOG/$iterm_ID.orf.sh.%J.o" , "sh $orf_dir/LOG/$iterm_ID.orf.sh" );
#		sleep 10;
	}
	close Annotation_SH;

	my $Annotation_sbatch_command="perl ".$quick_sbatch." -i $Annotation_dir/$iterm_ID.Annotation.sh -o $Annotation_dir/ -n 8  -m 50G -J $iterm_ID.Annotation.sh";
	print $run_log "sbatch:$Annotation_sbatch_command","\n";
	`$Annotation_sbatch_command`;
	
	if ($config{"Annotation"}{"Pfam"} eq "yes") {
		if ( -f "$structure_dir/ORF/Unigene.fa.transdecoder.pep") {
			my $PFAM_run=$pfam_dir."/LOG";
			mkdir $PFAM_run unless(-d $PFAM_run);
			open PFAM,">$PFAM_run/blast.PFAM.sh";
			my $pfam_command="source $config{pro}{miniconda} pfam_scan &&  $config{pro}{pfamscan} -outfile  $pfam_dir/Unigene.pfam.result -fasta $structure_dir/ORF/Unigene.fa.transdecoder.pep -dir $config{pfam}{all} -cpu 30";
			print PFAM $pfam_command,"\n";
			close PFAM;
			my $PFAM_sbatch_command="perl ".$quick_sbatch." -i $PFAM_run/blast.PFAM.sh -o $PFAM_run/ -n 8 -J $iterm_ID.blast.PFAM.sh -m 20G";
			print $run_log "sbatch:$PFAM_sbatch_command","\n";
			`$PFAM_sbatch_command` ;

			
			#$annotation_exp_queue->add_job("-n"=>4,"-R"=>"span[hosts=1]","-e" => "$PFAM_run/$iterm_ID.PFAM.sh.%J.e" ,"-o" => "$PFAM_run/$iterm_ID.PFAM.sh.%J.o" , "sh $PFAM_run/$iterm_ID.PFAM.sh" );

		}else{
			print "Must run ORF predict before analysis PFAM,\n";
		}


	}
}






#############################process########################
######Expression
############################################################




my $expression_dir=$out_dir."/03_Expression";
mkdir $expression_dir unless(-d $expression_dir);
my $rsem_dir=$expression_dir."/RSEM";
mkdir $rsem_dir unless(-d $rsem_dir);
if ($config{"Expression"}{"rsem"} eq "yes") {
	
	print $run_log "##Expression(RSEM):",`date`;
	my $index_dir=$rsem_dir."/index";
	mkdir $index_dir unless(-d $index_dir);
	unless (-f "$index_dir/index.finish") {
		print $run_log `date`,"Trinity.fasta index:\n";
		my $index_command="perl ".$trinity_dir."/util/align_and_estimate_abundance.pl --transcripts $index_dir/Trinity.fasta --est_method RSEM --aln_method bowtie2 --trinity_mode --prep_reference";
		print $run_log $index_command,"\n";
		`ln -s $transcript $index_dir/ && $index_command && touch $index_dir/index.finish `;
	}
	mkdir $rsem_dir."/LOG" unless(-d "$rsem_dir/LOG");
	open SH,">$rsem_dir/$iterm_ID.resm.sh";
	foreach my $sample (@samples) {
		my $str_spec="--SS_lib_type ".$config{"str_spec"};
		$str_spec="" if($config{"str_spec"} eq "NO");
		my $expression_command = "perl $trinity_dir/util/align_and_estimate_abundance.pl --transcripts $index_dir/Trinity.fasta --seqType fq ".$str_spec." --left ".$config{"SampleInfo"}{"fastq"}{$sample}{"R1"}." --right ".$config{"SampleInfo"}{"fastq"}{$sample}{"R2"}."   --est_method RSEM --aln_method bowtie2 --trinity_mode --output_dir $rsem_dir/$sample ";
		print SH $expression_command,"\n";
		print $run_log $expression_command,"\n";
		#$annotation_exp_queue->add_job("-n"=>2,"-R"=>"span[hosts=1]","-e" => "$rsem_dir/LOG/$iterm_ID.resm.$sample.%J.e" ,"-o" => "$rsem_dir/LOG/$iterm_ID.resm.$sample.%J.o" , $expression_command );
	}close SH;
	my $rsem_sbatch_command="perl $quick_sbatch -i $rsem_dir/$iterm_ID.resm.sh -o $rsem_dir/LOG -n 4 -J $iterm_ID.resm.sh";
	print $run_log "\n$rsem_sbatch_command\n";
	`$rsem_sbatch_command `;



}


# my $mapqc_structure_queue=LSF::JobQueue->new("-q"=> "psnvip");
# $mapqc_structure_queue->start_queue();
#############################process########################
######MapQC
############################################################
##

#open Mapqc_Structure_SH,">$out_dir/Mapqc_Structure.SH";

my $MapQC_dir=$out_dir."/06_MapQC";
mkdir $MapQC_dir unless(-d $MapQC_dir);
print $run_log "MapQC start at ",`date`;
#unigene bowtie2
my $unigene_index_dir=$MapQC_dir."/index";
mkdir $unigene_index_dir unless(-d $unigene_index_dir);
my $bam_dir=$MapQC_dir."/bam";
mkdir $bam_dir unless(-d $bam_dir);
if ( $config{"Structure"}{"SNP"} eq "yes" || $config{"MapQC"}{"saturation"} eq "yes" ) {
	print $run_log "bowtie2 start at:",`date`;
	unless(-f "$unigene_index_dir/index.finish"){
		my $unigene_index_command="bowtie2-build $unigene $unigene_index_dir/unigene";
		print $run_log $unigene_index_command,"\n";
		`$unigene_index_command && touch "$unigene_index_dir/index.finish" `;
	}
	open SH,">$bam_dir/$iterm_ID.bowtie2.sh";
	foreach my $sample (@samples) {
		my $bowtie2_command = "bowtie2 -x $unigene_index_dir/unigene -p 4 -1 ".$config{"SampleInfo"}{"fastq"}{$sample}{"R1"}." -2 ".$config{"SampleInfo"}{"fastq"}{$sample}{"R2"}." | samtools view -F4 -Sb - |samtools sort -T $bam_dir/$sample -o $bam_dir/$sample.sorted.bam -   ";
		print SH $bowtie2_command,"\n";
		print $run_log $bowtie2_command,"\n";
	}close SH;
	my $bowtie2_sbatch_command="perl $quick_sbatch -i $bam_dir/$iterm_ID.bowtie2.sh -n 4 -o $bam_dir/LOG ";
	unless (-f "$bam_dir/bowtie2.finish") {
		print $run_log $bowtie2_sbatch_command,"\n";
		`$bowtie2_sbatch_command  `;
		my $bam_exists=1;
		foreach my $sample (@samples) {
			unless(-f "$bam_dir/$sample.sorted.bam"){
				$bam_exists=0 ;
				print $run_log "!!!!!!!!!!\nwarning:$sample.sorted.bam is not exist\n!!!!!!!!!!!!!!!\n";
			}
		}
		`touch $bam_dir/bowtie2.finish ` if($bam_exists);
	}
}
#unigene saturation
my $saturation_dir=$MapQC_dir."/Saturation";
mkdir $saturation_dir unless(-d $saturation_dir);
if ($config{"MapQC"}{"saturation"} eq "yes" ) {
	mkdir $saturation_dir unless(-d $saturation_dir);
	mkdir $saturation_dir."/LOG" unless(-d "$saturation_dir/LOG");
	print $run_log "saturation start at :",`date`;
	open SH,">$saturation_dir/$iterm_ID.saturation.sh";
	my $bam_exists=1;
	foreach my $sample (@samples) {
		unless(-f "$bam_dir/$sample.sorted.bam"){
			$bam_exists=0 ;
			print $run_log "!!!!!!!!!!\nwarning:$sample.sorted.bam is not exist\n!!!!!!!!!!!!!!!\n";
			next;
		}else{
			`samtools index $bam_dir/$sample.sorted.bam `;
		}
		my $saturation_command="perl $Bin/QC/bam_saturation.pl -bam $bam_dir/$sample.sorted.bam -k $sample -o $saturation_dir ";
		print $run_log $saturation_command,"\n";
		print SH $saturation_command,"\n";

		#$mapqc_structure_queue->add_job("-n"=>2,"-R"=>"span[hosts=1]","-e" => "$saturation_dir/LOG/$iterm_ID.saturation.$sample.%J.e","-o" => "$saturation_dir/LOG/$iterm_ID.saturation.$sample.%J.o",$saturation_command);
	}close SH;
	my $saturation_sbatch_command="perl $quick_sbatch  -i $saturation_dir/$iterm_ID.saturation.sh -o $saturation_dir/LOG -n 4 -J $iterm_ID.saturation.sh -m 20G";
	print $run_log $saturation_sbatch_command,"\n";
	`$saturation_sbatch_command `;

	#print Mapqc_Structure_SH "sh $saturation_dir/$iterm_ID.saturation.sh";
}
#unigene coverage
my $coverage_dir=$MapQC_dir."/Coverage";
if ($config{"MapQC"}{"coverage"} eq "yes" ) {
	mkdir $coverage_dir unless(-d $coverage_dir);
	mkdir $coverage_dir."/LOG" unless(-d "$coverage_dir/LOG");
	print $run_log "coverage start at :",`date`;
	my $unigene_bed_command="perl $Bin/QC/Transcrpt2bed.pl -i $unigene -o $coverage_dir/unigene.bed";
	print $run_log $unigene_bed_command,"\n";
	`$unigene_bed_command `;
	open SH,">$coverage_dir/$iterm_ID.coverage.sh";
	my $bam_exists=1;
	foreach my $sample (@samples) {
		unless(-f "$bam_dir/$sample.sorted.bam"){
			$bam_exists=0 ;
			print $run_log "!!!!!!!!!!\nwarning:$sample.sorted.bam is not exist\n!!!!!!!!!!!!!!!\n";
			next;
		}
		my $coverage_command="geneBody_coverage.py -i $bam_dir/$sample.sorted.bam  -r $coverage_dir/unigene.bed -o $coverage_dir/$sample";
		print $run_log $coverage_command,"\n";
		print SH $coverage_command,"\n";
		#$mapqc_structure_queue->add_job("-n"=>2,"-R"=>"span[hosts=1]","-e" => "$coverage_dir/LOG/$iterm_ID.coverage.$sample.%J.e","-o" => "$coverage_dir/LOG/$iterm_ID.coverage.$sample.%J.o",$coverage_command);
	}close SH;
	my $coverage_sbatch_command="perl $quick_sbatch -i $coverage_dir/$iterm_ID.coverage.sh -o $coverage_dir/LOG -n 2 -J $iterm_ID.coverage.sh";
	print $run_log $coverage_sbatch_command,"\n";
	`$coverage_sbatch_command `;
}
#############################process########################
######Structure
############################################################
#my $structure_dir=$out_dir."/07_Structure";
mkdir $structure_dir unless(-d $structure_dir);
#SNP
my $snp_dir=$structure_dir."/SNP";
if ($config{"Structure"}{"SNP"} eq "yes" and scalar(@samples) > 1) {
	mkdir $snp_dir unless(-d $snp_dir);
	print $run_log "SNP start at :",`date`;
	my $snp_command="samtools mpileup -f $unigene  ";
	my $bam_exists=1;
	open SH,">$snp_dir/$iterm_ID.snp.sh";
	open SA,">".$snp_dir."/sample_list";
	foreach my $sample (@samples) {
		unless(-f "$bam_dir/$sample.sorted.bam"){
			$bam_exists=0 ;
			print $run_log "!!!!!!!!!!\nwarning:$sample.sorted.bam is not exist\n!!!!!!!!!!!!!!!\n";
			next;
		}
		print SA $sample,"\n";
		$snp_command.="$bam_dir/$sample.sorted.bam ";
	}
	$snp_command.="|java -jar $Bin/SNP/VarScan.v2.3.7.jar mpileup2cns  -p-value 0.01 --min-avg-qual 20 --variants --vcf-sample-list $snp_dir/sample_list --output-vcf > $snp_dir/variants.vcf";
	$snp_command.="&&perl $Bin/SNP/Vcf_stat.pl -i  $snp_dir/variants.vcf -o $snp_dir";
	if($bam_exists){
		print $run_log $snp_command,"\n";
		print SH $snp_command,"\n";
	}
	#$mapqc_structure_queue->add_job("-n"=>4,"-R"=>"span[hosts=1]","-e" => "$snp_dir/$iterm_ID.snp.sh.%J.e","-o" => "$snp_dir/$iterm_ID.snp.sh.%J.o","sh $snp_dir/$iterm_ID.snp.sh");
	close SH;

	my $SNP_sbatch_command="perl $quick_sbatch -i $snp_dir/$iterm_ID.snp.sh -o $snp_dir/ -n 6 -J $iterm_ID.snp.sh -m 40G";
	print $run_log $SNP_sbatch_command,"\n";
	`$SNP_sbatch_command `;
}

#SSR
my $ssr_dir=$structure_dir."/SSR";
if ($config{"Structure"}{"SSR"} eq "yes" ) {
	mkdir $ssr_dir unless(-d $ssr_dir);
	print $run_log "SSR start at :",`date`;
	open SH,">$ssr_dir/$iterm_ID.ssr.sh";
	`ln -s $unigene $ssr_dir/Unigene.fa `;
	my $ssr_command="perl $Bin/SSR/misa.pl $ssr_dir/Unigene.fa ";
	$ssr_command.="&&perl $Bin/SSR/p3_in.pl $ssr_dir/Unigene.fa.misa";
	$ssr_command.="&&$primer3 -default_version=1 $ssr_dir/Unigene.fa.p3in > $ssr_dir/Unigene.fa.p3out ";
	$ssr_command.="&&perl $Bin/SSR/p3_out.pl $ssr_dir/Unigene.fa.p3out $ssr_dir/Unigene.fa";
	$ssr_command.="&&sh $Bin/SSR/summary.sh $ssr_dir/Unigene.fa.statistics > $ssr_dir/SSR_summary.txt";
	print $run_log $ssr_command,"\n";
	print SH $ssr_command,"\n";
	close SH;

	my $SSR_sbatch_command="perl $quick_sbatch -i $ssr_dir/$iterm_ID.ssr.sh -o $ssr_dir -n 6 -J $iterm_ID.ssr.sh";
	print $run_log $SSR_sbatch_command,"\n";
	`$SSR_sbatch_command `;
	#$mapqc_structure_queue->add_job("-e" => "$ssr_dir/$iterm_ID.ssr.sh.%J.e","-o" => "$ssr_dir/$iterm_ID.ssr.sh.%J.o","sh $ssr_dir/$iterm_ID.ssr.sh");
}

#ORF
#my $orf_dir=$structure_dir."/ORF";
#if ($config{"Structure"}{"ORF"} eq "yes" ) {
#	mkdir $orf_dir unless(-d $orf_dir);
#	print $run_log "ORF start at :",`date`;
#	my $LongOrfs_command="$config{pro}{transdecoder}/TransDecoder.LongOrfs -t $unigene -O $structure_dir/tmp\n";
#	print $run_log $LongOrfs_command,"\n";
#	print SH $LongOrfs_command,"\n";
#
#	###blast track##
#	my $longorfs="$structure_dir/tmp/longest_orfs.pep";
#
#	my $orf_blast_command="blastp -query $longorfs -db $config{swissprot}{all} -max_target_seqs 1 -outfmt 6 -evalue 1e-5 -num_threads 30 -out $structure_dir/tmp/blastp.outfmt6";
#	my $pfam_command="hmmscan --cpu 30 --domtblout $structure_dir/tmp/pfam.domtblout /path/to/Pfam-A.hmm $longorfs";
#	my $Predict_command="$config{pro}{transdecoder}/TransDecoder.Predict -O $structure_dir/tmp --single_best_only --retain_pfam_hits $structure_dir/tmp/pfam.domtblout --retain_blastp_hits $structure_dir/tmp/blastp.outfmt6 ";
#
#
#	`cp $structure_dir/tmp/Unigene.fa.transdecoder* $structure_dir/ `;
#
#
#}
#close SH;
#my $structure_sbatch_command="perl $quick_sbatch -i $structure_dir/$iterm_ID.Structure.sh -o $structure_dir/LOG";
#system $structure_sbatch_command ;



#merge and stat

#$annotation_exp_queue->ended();
##eggnog
if ($config{"Annotation"}{"eggNOG"} eq "yes") {
	my $NOG_run=$eggNOG_dir."/LOG";
	
	mkdir $NOG_run unless(-d $NOG_run);
	open NOG,">$NOG_run/$iterm_ID.eggNOG.sh";
	my $eggNOG_command="sh $Bin/Annotation/eggNOG/eggnog_mapper.sh $go_dir/Split/Annotation.emapper.annotations >$eggNOG_dir/eggNOG.result \nperl $Bin/Annotation/eggNOG/eggNOG_mapper_summary.pl -i $eggNOG_dir -o $eggNOG_dir";
	print NOG $eggNOG_command,"\n";
	print $run_log $eggNOG_command,"\n";
	close NOG;
        `$eggNOG_command`;
#	my $NOG_sbatch_command="perl ".$quick_sbatch." -i $NOG_run/blast.eggNOG.sh -o $NOG_run/ -p 8";
#	print $run_log "sbatch:$NOG_sbatch_command","\n";
#	`$NOG_sbatch_command` ;

	#$annotation_exp_queue->add_job("-e" => "$eggNOG_dir/LOG/$iterm_ID.eggNOG.sh.%J.e" ,"-o" => "$eggNOG_dir/LOG/$iterm_ID.eggNOG.sh.%J.o" , "sh $eggNOG_dir/LOG/$iterm_ID.eggNOG.sh" );

	sleep 10;
}

if ($config{"Annotation"}{"merge_stat"} eq "yes") {
	my $nr_table_command="perl $Bin/Annotation/blastXmlParser.pl $NR_xml $NR_table ";
	my $nr_stat_command="perl $Bin/Annotation/Nr_tophit_stat.pl -i $NR_table -o $NR_dir";
	my $swissprot_table_command="perl $Bin/Annotation/blastXmlParser.pl $swissprot_dir/blast.swissprot.xml $swissprot_dir/swissprot.table && awk '{if(!a[\$1]){print;a[\$1]=1}}' $swissprot_dir/swissprot.table > $swissprot_dir/swissprot.tophit";
	#my $eggNOG_pipline_command="perl $Bin/Annotation/eggNOG/eggNOG.pip.pl -i $eggNOG_dir/blast.eggNOG.result -o $eggNOG_dir/ -f ".$config{"eggNOG"}{"funccat"}." -m ".$config{"eggNOG"}{"member"};
	my $merge_command="perl $Bin/Annotation/mergeAnnotation.pl -o $Annotation_dir -u $unigene -p $pfam_dir/Unigene.pfam.result -n $NR_table -g $go_dir/eggnog_map.txt -k $kegg_dir/ko.txt -e $eggNOG_dir/eggNOG.result -s $swissprot_dir/swissprot.table";
	my $annotation_upset_command="Rscript $Bin/Upset/plot_upset.R -i $Annotation_dir/annotation.upset.xls -o $Annotation_dir/&&mv $Annotation_dir/UpSet.png $Annotation_dir/Annotation.upset.png&&mv $Annotation_dir/UpSet.pdf $Annotation_dir/Annotation.upset.pdf";
	my $gaf_command="perl $Bin/Annotation/Enrichment/creat_gaf.pl -annotation $Annotation_dir/Annotation.result.xls -obo $Bin/Annotation/Enrichment/gene_ontology_edit.obo -o $go_dir/annotation.gaf";
	my $go_level2_command="perl $Bin/Annotation/Enrichment/GO_level2.pl -gaf $go_dir/annotation.gaf -obo $Bin/Annotation/Enrichment/gene_ontology_edit.obo -o $go_dir/";
	my $kegg_level2_command="perl $Bin/Annotation/Enrichment/Enrichment_SingleSample.pl -Annotation $Annotation_dir/Annotation.result.xls -out_dir $kegg_dir/";
	print $run_log "##Anootation stat and merge:",`date`,"\n";
	print $run_log join("\n",$nr_table_command,$nr_stat_command,$swissprot_table_command,$merge_command,$annotation_upset_command,$gaf_command,$go_level2_command,$kegg_level2_command),"\n";
	foreach my $command ($nr_table_command,$nr_stat_command,$swissprot_table_command,$merge_command,$annotation_upset_command,$gaf_command,$go_level2_command,$kegg_level2_command) {
		`$command`;
	}
}




if ($config{"Expression"}{"fpkm"} eq "yes") {
	my $reads_count_matrix_command="perl $trinity_dir/util/abundance_estimates_to_matrix.pl --est_method RSEM --out_prefix $expression_dir/gene_counts --name_sample_by_basedir ";
	my @sample_rsem=glob("$expression_dir/RSEM/*/RSEM.genes.results");
	$reads_count_matrix_command.=join(" ",sort @sample_rsem);
	print $run_log $reads_count_matrix_command,"\n";
	if (! -f "$expression_dir/unigene.reads_count.xls"){
		if(scalar(@sample_rsem) > 1){
			`$reads_count_matrix_command && mv $expression_dir/gene_counts.counts.matrix $expression_dir/unigene.reads_count.xls  ` ;

			`mv $expression_dir/gene_counts.not_cross_norm.fpkm.tmp $expression_dir/unigene.fpkm.xls`;
			`sed -i \'1s/^/ID/\' $expression_dir/unigene.reads_count.xls`;
			`sed -i \'1s/^/ID/\' $expression_dir/unigene.fpkm.xls`;
		}else{
			`cut -f 1,5 $sample_rsem[0] > $expression_dir/unigene.reads_count.xls `;
			`cut -f 1,7 $sample_rsem[0] > $expression_dir/unigene.fpkm.xls `;
			`sed -i \'s/FPKM/$samples[0]/\' $expression_dir/unigene.fpkm.xls` ;
			`sed -i \'s/expected_count/$samples[0]/\' $expression_dir/unigene.reads_count.xls` ;
		}
	}
	my $merge_read_count="perl $Bin/Expression/merge_readcount_fpkm.pl -f $expression_dir/unigene.fpkm.xls -r $expression_dir/unigene.reads_count.xls -o $expression_dir/Expression\n";
	`$merge_read_count `;
	print $run_log $merge_read_count,"\n";
	my $expression_add_annotation="perl $Bin/Annotation/add_Annotation.pl -i $expression_dir/Expression -o $expression_dir/Expression.xls -a $Annotation_dir/Annotation.result.xls ";
	print $run_log $expression_add_annotation,"\n";
	`$expression_add_annotation`;
	my $exp_plot_dir="$expression_dir/picture";
	mkdir $exp_plot_dir unless(-d $exp_plot_dir);
	my $fpkm_distribution_command="perl $Bin/Expression/exp_distribution.pl -i $expression_dir/unigene.fpkm.xls -o $exp_plot_dir/\n";
#	$fpkm_distribution_command.="Rscript $Bin/Expression/distribution_barplot.r $exp_plot_dir/fpkm_distribute.txt $exp_plot_dir/\n";
	
	my $sample_upset_command="perl $Bin/Upset/change_expression_matrix_to_upset.pl -i $expression_dir/unigene.fpkm.xls -o $exp_plot_dir/expression.upset.txt\n";
	$sample_upset_command.="Rscript $Bin/Upset/plot_upset.R -i $exp_plot_dir/expression.upset.txt -o $exp_plot_dir\n";

	my $fpkm_violion_command="Rscript $Bin/Expression/violin.r -i $expression_dir/unigene.fpkm.xls -o $exp_plot_dir\n";

	
	print $run_log  $fpkm_distribution_command,"\n",$sample_upset_command,"\n",$fpkm_violion_command,"\n";

	`$fpkm_distribution_command `;
	`$sample_upset_command`;
	`$fpkm_violion_command`;
}

`mv $expression_dir/gene_counts.counts.matrix $expression_dir/unigene.reads_count.xls ` if (!-f "$expression_dir/unigene.reads_count.xls") ;
`mv $expression_dir/gene_counts.not_cross_norm.fpkm.tmp $expression_dir/unigene.fpkm.xls` if(!-f "$expression_dir/unigene.fpkm.xls");


#fpkm density
my $density_dir=$MapQC_dir."/Density";
if ($config{"MapQC"}{"density"} eq "yes" ) {
	mkdir $density_dir unless(-d $density_dir);
	print $run_log "density start at :",`date`;
	my $density_command="Rscript  $Bin/QC/plot_FPKM.R $expression_dir/unigene.fpkm.xls $density_dir && Rscript  $Bin/QC/boxplot.r $expression_dir/unigene.fpkm.xls $density_dir";
	print $run_log $density_command,"\n";
	`$density_command `;
	
}
#PCA
my $pca_dir=$MapQC_dir."/PCA";
if ($config{"MapQC"}{"PCA"} eq "yes" ) {
	mkdir $pca_dir unless(-d $pca_dir);
	print $run_log "PCA start at :",`date`;
	open GROUP,">$pca_dir/group.txt";
	my %group=%{$config{"SampleInfo"}{"group"}};
	foreach my $sample (keys %group) {
		print GROUP $group{$sample},"\t",$sample,"\n";
	}
	close GROUP;

	my $density_command="Rscript  $Bin/QC/PCA.r $expression_dir/unigene.reads_count.xls $pca_dir/group.txt $pca_dir ";
	print $run_log $density_command,"\n";
	`$density_command `;
	
}
#sample correction
my $correlation_dir=$MapQC_dir."/Correlation";
if ($config{"MapQC"}{"correlation"} eq "yes" and scalar(@samples) > 1 ) {
	mkdir $correlation_dir unless(-d $correlation_dir);
	print $run_log "correction start at :",`date`;
	my $correlation_command="Rscript  $Bin/QC/correlation.r $expression_dir/unigene.fpkm.xls $correlation_dir ";
	print $run_log $correlation_command,"\n";
	`$correlation_command `;
}


#############################process########################
######DEG
############################################################
my $DEG_dir = $out_dir."/04_DEG";
my $DESeq_dir= $DEG_dir."/DESeq";
if($config{"Expression"}{"DESeq"} eq "yes" && scalar(@samples) > 1 ){
	print $run_log "##DESeq Analysis:",`date`;
	mkdir $DEG_dir unless(-d $DEG_dir);
	mkdir $DESeq_dir unless(-d $DESeq_dir);
	my %group=%{$config{"SampleInfo"}{"group"}};
	my %contract=%{$config{"SampleInfo"}{"contract"}};
	open GROUP,">$DESeq_dir/group.txt";
	foreach my $sample (keys %group) {
		print GROUP $group{$sample},"\t",$sample,"\n";
	}
	close GROUP;
	unless (%contract) {
		my @groups=sort values %group;
		for (my $i=0;$i< @groups-1 ;$i++) {
			for (my $j=$i+1;$j<@groups ;$j++) {
				next if($groups[$i] eq $groups[$j]);
				$contract{$groups[$i]}{$groups[$j]}=1;
			}
		}
	}
	`cp $expression_dir/unigene.reads_count.xls $DESeq_dir/reads_count `;
	`date >> $LOG_file`;
	`echo "DESeq Analysis " >> $LOG_file`;
	mkdir $DESeq_dir."/LOG" unless(-d $DESeq_dir."/LOG");
	open LOG,">$DESeq_dir/LOG/run.sh";
	mkdir $DESeq_dir."/Run" unless (-d $DESeq_dir."/Run" );
	mkdir $DESeq_dir."/Result" unless (-d $DESeq_dir."/Result" );
	foreach my $g1 (keys %contract) {
		foreach my $g2 (keys %{$contract{$g1}}) {
			next if($g1 eq $g2);
			open CON,">$DESeq_dir/contract.txt";
			print CON $g1,"\t",$g2,"\n";
			close CON;
			`rm -r $DESeq_dir/Run/$g1\_$g2 ` if(-d "$DESeq_dir/Run/$g1\_$g2");
			print LOG "nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq.log\n";
			print $run_log "nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq.log\n";
			`nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq.log`;
			print $DESeq_dir."/Run/$g1\_$g2/reads_count.$g1\_vs_$g2.DESeq.DE_results\n";
			unless (-f $DESeq_dir."/Run/$g1\_$g2/reads_count.$g1\_vs_$g2.DESeq.DE_results") {
				`rm -r $DESeq_dir/Run/$g1\_$g2\_local ` if(-d "$DESeq_dir/Run/$g1\_$g2\_local");
				print LOG "nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2\_local --DESEQ_fitType local  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq_local.log\n";
				print $run_log "nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2\_local --DESEQ_fitType local  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq_local.log\n";
				`nohup perl $trinity_dir/Analysis/DifferentialExpression/run_DE_analysis.pl  --matrix $DESeq_dir/reads_count --method DESeq --min_rowSum_counts 1 --samples_file $DESeq_dir/group.txt  --output $DESeq_dir/Run/$g1\_$g2\_local --DESEQ_fitType local  --contrasts $DESeq_dir/contract.txt > $DESeq_dir/LOG/$g1\_$g2.deseq_local.log`;
				`cp $DESeq_dir/Run/$g1\_$g2\_local/*results $DESeq_dir/Result`;
				`echo "The Analysis of $g1 vs $g2 was unfinished ,please try it by yourself " >> $DESeq_dir/error.log` unless(-f $DESeq_dir."/Run/$g1\_$g2\_local/reads_count.$g1\_vs_$g2.DESeq.DE_results");
			}else {
				`cp $DESeq_dir/Run/$g1\_$g2/*results $DESeq_dir/Result`;
			}
		}
	}
	`touch $DEG_dir/DESeq.finish  `;
	
	my $DESeq_stat_command="perl $Bin/DEG/DEG_count.pl -input $DESeq_dir/Result -out_dir $DEG_dir/ ";
	`$DESeq_stat_command `;

	my @DESeq_results=glob($DESeq_dir."/Result/*results");
	my $DESeq_venn_command="perl ".$SCRIPT_PATH->{'DE-diff_gene_venn'}." -o $DEG_dir ".join(" ",@DESeq_results);
	`$DESeq_venn_command `;

	open FILE,">$DEG_dir/file";

	foreach my $deseq (@DESeq_results) {
		my ($vs)=$deseq=~/reads_count.(.+_vs_.+).DESeq.DE_results/;
		print FILE $vs,"\t",$deseq,"\n";
	}close FILE;
	
	my $DESeq_upset_command="perl $Bin/Upset/make_deseq_matrix_to_upset.pl -i $DEG_dir/file -o $DEG_dir/deg.matrix\n";
	$DESeq_upset_command.="Rscript $Bin/Upset/plot_upset.R -i $DEG_dir/deg.matrix -o $DEG_dir/ \n";
	print $DESeq_stat_command,"\n",$DESeq_venn_command,"\n",$DESeq_upset_command,"\n";
	`$DESeq_upset_command`;
}

#############################process########################
######Enrichment
############################################################
my $enrichment_dir=$out_dir."/05_Enrichment";
if ($config{"Expression"}{"enrichment"} eq "yes" && scalar(@samples) > 1 ) {
	print $run_log "##Enrichment:",`date`;
	mkdir $enrichment_dir unless(-d $enrichment_dir);
	my $DESeq_Pass_command="perl $Bin/DEG/Pass_DESeq_result.pl -input $DESeq_dir/Result -Annotation $Annotation_dir/Annotation.result.xls -out_dir $enrichment_dir/  ";
	print $run_log "Pass DESeq result:\n",$DESeq_Pass_command,"\n";
	`$DESeq_Pass_command`;
	open SH,">$enrichment_dir/$iterm_ID.enrichment.sh";
	my @deseq_results=glob("$enrichment_dir/*vs*");
	my $enrichment_command;
	foreach my $deseq_result (@deseq_results) {
		my ($contract)=$deseq_result=~/([^\/]+)$/;
		$enrichment_command.="perl $Bin/Enrichment/Gene_enrichment.pl -title $contract -up $deseq_result/$contract.Up.xls -down $deseq_result/$contract.Down.xls -org $species  -o $deseq_result -Annotation $Annotation_dir/Annotation.result.xls \n";
		$enrichment_command.="perl $Bin/Enrichment/Gene_enrichment.pl -title $contract -l $deseq_result/$contract.Up.xls -org $species  -o $deseq_result.UP -Annotation $Annotation_dir/Annotation.result.xls \n";
		$enrichment_command.="perl $Bin/Enrichment/Gene_enrichment.pl -title $contract -l $deseq_result/$contract.Down.xls -org $species  -o $deseq_result.DOWN -Annotation $Annotation_dir/Annotation.result.xls \n";
	}
	print $run_log $enrichment_command;
	print SH $enrichment_command;
	my $enrichment_sbatch="perl $quick_sbatch -i $enrichment_dir/$iterm_ID.enrichment.sh -o $enrichment_dir/LOG -n 2 -J $iterm_ID.enrichment.sh ";
	`$enrichment_sbatch `;
#	`sh $enrichment_dir/$iterm_ID.enrichment.sh`;
}


#############################process########################
######heatmap
############################################################

my $heatmap_dir=$out_dir."/08_Heatmap";
if ($config{"Expression"}{"heatmap"} eq "yes" && scalar(@samples) > 2 && -d $enrichment_dir ) {
	mkdir $heatmap_dir unless(-d $heatmap_dir);
	my $heatmap_command="sed \'1d\' $enrichment_dir/*/*Up* $enrichment_dir/*/*Down* $enrichment_dir/*/*Down*|cut -f 1 |sort|uniq > $heatmap_dir/list \n";
	$heatmap_command.="Rscript $Bin/Heatmap/heatmap_name.R -l $heatmap_dir/list -exp $expression_dir/unigene.fpkm.xls -sample $DESeq_dir/group.txt  -prefix $heatmap_dir/heatmap -trend \n";
        my @DESeq_results=glob($DESeq_dir."/Result/*results");
	$heatmap_command.="perl /PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib//DE/run_heatmap/run_heatmap.pl -g $DESeq_dir/group.txt -fpkm $expression_dir/unigene.fpkm.xls -o $heatmap_dir/ -log2fc 1 -pval 0.05 ".join(" ",@DESeq_results) ." \n";
	print $run_log $heatmap_command,"\n";
	`$heatmap_command`;
}






#############################process########################
######TF
############################################################

my $tf_dir=$out_dir."/09_TFs";
if ($config{"Additional"}{"TF"} eq "yes"  ) {
	mkdir $tf_dir unless(-d $tf_dir);
	my $tf_command="diamond blastx -q $unigene -d $config{TF}{$species}.dmnd -e 0.00001 -f 6 -p 20 --more-sensitive -o $tf_dir/blast.tf.txt --max-target-seqs 1\n";
 	print $run_log $tf_command,"\nsh $Bin/TF/blast2tf.sh $species $tf_dir\n";
	`$tf_command`;
	`sh $Bin/TF/blast2tf.sh $species $tf_dir `;
	`python3 $Bin/TF/diffTF/diff_TF.py -d $out_dir/04_DEG/DESeq/Result/ -t $out_dir/09_TFs/TF.detail.xls -o $out_dir/11_diffTF/`;
	print $run_log "python3 $Bin/TF/diffTF/diff_TF.py -d $out_dir/04_DEG/DESeq/Result/ -t $out_dir/09_TFs/TF.detail.xls -o $out_dir/11_diffTF/\n";
	
}


#############################process########################
######Network
############################################################

my $network_dir=$out_dir."/10_PPI";
if ($config{"Additional"}{"Network"} eq "yes"  ) {
	mkdir $network_dir unless(-d $network_dir);
	my $network_command="python3  $Bin/PPI/PPI.py -f $unigene -s $species  -o $network_dir";
        my $total_DE_results=`ls -d $out_dir/04_DEG/DESeq/Result/reads_count*|xargs`;
	$total_DE_results=~ s/\n//g ;
        $network_command.="  &&  perl $Bin/PPI/degPPI.pl -pair $network_dir/PPI.txt -log2fc 1 -pval 0.05 -score 0.95 -mode both -o $network_dir  $total_DE_results -useGeneID";
 	print $run_log $network_command,"\n";
	open SH,">$network_dir/$iterm_ID.NetWork.sh";
	print SH $network_command;
	close SH;
	my $network_sbatch="perl $quick_sbatch -i $network_dir/$iterm_ID.NetWork.sh -o $network_dir/LOG -n 4 -J $iterm_ID.NetWork.sh -m 20G";
	`$network_sbatch `;
}

#############################process########################
#######GSEA
#############################################################

my $GSEA_dir=$out_dir."/12_GSEA";
if ($config{"Additional"}{"GSEA"} eq "yes"  ) {
	mkdir $GSEA_dir unless(-d $GSEA_dir);
	my $GSEA_command="python3  $Bin/GSEA/GSEA_main.py -A $Annotation_dir/Annotation.result.xls -org $species".
	"  -o $GSEA_dir --item_type NoRef --fpkm $expression_dir/unigene.fpkm.xls --group $out_dir/dataset/group.txt --contrast $out_dir/dataset/contract.txt";
    print $run_log $GSEA_command,"\n";
	open SH,">$GSEA_dir/$iterm_ID.GSEA.sh";
	print SH $GSEA_command;
	close SH;
	my $GSEA_sbatch="perl $quick_sbatch -i $GSEA_dir/$iterm_ID.GSEA.sh -o $GSEA_dir/LOG -n 4 -m 32G  -J $iterm_ID.GSEA.sh";
	`$GSEA_sbatch `;
}


#$mapqc_structure_queue->ended();

foreach my $sample (@samples) {
	my $coverage_command="sed -i 's/pdf/png/g' $coverage_dir/$sample.geneBodyCoverage.r && Rscript $coverage_dir/$sample.geneBodyCoverage.r";
	`$coverage_command`;
}

#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub Command_option{
	my ($dOut,$cfg,$transcript,$def_set,$str_spec);
	GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"cfg:s"=>\$cfg,
				"trans:s"=>\$transcript,
				"str_spec:s"=>\$str_spec,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2016.08.17
       Usage:
		Options:
		-cfg <file>	config file with path to genome info and sample file ,see $Bin/config.txt\n
		-o <file>	output directory,optional,default ./\n
		-trans <file>	Trinity.fasta if Trinity has done ,default out_dir/01_Assembly/Trinity.fasta\n
		-str_spec<string>	RF or FR or NO,defualt is  NO
		-h		help
USAGE
	unless ($cfg && -f $cfg){
		print $usage;
		exit;
	}
	$dOut||="./";
	$str_spec||="NO";
	$dOut=&ABSOLUTE_DIR($dOut);
	mkdir $dOut unless(-d $dOut);
	mkdir $dOut."/dataset" unless(-d $dOut."/dataset");
	print $dOut,"\n";
	$transcript||=$dOut."/01_Assembly/Trinity.fasta";
	$def_set||="$Bin/Defualt_set.txt";
	open CFG,"$cfg";
	my %config;
	$config{"outdir"}=$dOut;
	$config{"str_spec"}=$str_spec;
	$config{"transcript"}=$transcript;
	open DEF,$def_set or die $!;
	while (<DEF>) {
		chomp $_;
		s/\r//;
		next if($_=~/^$/||$_=~/^\#/);
		my @lines=split /,/,$_;
		$config{$lines[0]}{$lines[1]}=$lines[2];
	}
	close DEF;
	open CONTRACT,">$dOut/dataset/contract.txt";
	my $tt=0;
	while (<CFG>) {
		chomp $_;
		s/\r//;
		next if($_=~/^$/);
		if ($_=~/Annotation information/) {
			$tt=1;next;
		}elsif ($_=~/sample information/) {
			$tt=2;next;
		}elsif ($_=~/Analysis pipline/) {
			$tt=3;next;
		}
		next if($_=~/^\#/);
		$_=~s/\s//g;
		my @lines=split /,/,$_;
		if ($tt==1) {
			$config{"Annotation"}{$lines[0]}=$lines[1];
			if ($lines[0] eq "kaas_org") {
				$config{"Annotation"}{$lines[0]}=join(",",@lines[1..$#lines]);
			}
		}elsif ($tt == 2) {
			if ($lines[0] eq "fastq") {
				$config{"SampleInfo"}{"fastq"}{$lines[1]}{"R1"}=$lines[2];
				$config{"SampleInfo"}{"fastq"}{$lines[1]}{"R2"}=$lines[3];
			}elsif($lines[0] eq "group"){
				$config{"SampleInfo"}{$lines[0]}{$lines[1]}=$lines[2];
			}elsif ($lines[0] eq "contract") {
				$config{"SampleInfo"}{$lines[0]}{$lines[1]}{$lines[2]}=1;
				print CONTRACT "$lines[1]\t$lines[2]\n";
			}
		}elsif ($tt == 3) {
			$config{$lines[0]}{$lines[1]}=$lines[2];
		}else{
			my @lines=split /,/,$_;
			$config{$lines[0]}=$lines[1];
		}
	}
	
	close CFG;
	
	open GROUP,">$dOut/dataset/group.txt" ;
	open SAMP,">$dOut/dataset/samplefile.txt" ;
	foreach my $sample (sort keys %{$config{"SampleInfo"}{"fastq"}}) {
		print GROUP join("\t",$config{"SampleInfo"}{"group"}{$sample},$sample),"\n";
		print SAMP  join("\t",$config{"SampleInfo"}{"group"}{$sample},$sample,$config{"SampleInfo"}{"fastq"}{$sample}{"R1"},$config{"SampleInfo"}{"fastq"}{$sample}{"R2"}),"\n";
	}
	close GROUP;
	close SAMP;
	close CONTRACT;
	return %config;
}
=head2  Tophat
 Title   : FastaStat
 Usage   : my ($stat) = FastaStat($seqfile);
 Function: based on sequence input, it return the statistics of the sequences
 Return  : statistics of the sequence 
 Args    : Sequence file
=cut
sub config_check{
	my %config=%{$_[0]};
	my $log=$_[1];
	my @samples=(keys %{$config{"SampleInfo"}{"fastq"}});
	my $die=0;
#	print Dumper($config{"SampleInfo"}{"group"});
#	foreach my $sample (sort keys %{$config{"SampleInfo"}{"group"}}) {
#		print $sample,"1\t",$config{"SampleInfo"}{"group"}{$sample},"\n";
#	}
	foreach my $sample (@samples) {
		unless (-f $config{"SampleInfo"}{"fastq"}{$sample}{"R1"} && -f $config{"SampleInfo"}{"fastq"}{$sample}{"R2"}) {
			$die++;
			print $log "fastq file for $sample is not exist ,check!\n";
			print $log "the fastq file gived  is :\n",$config{"SampleInfo"}{"fastq"}{$sample}{"R2"},$config{"SampleInfo"}{"fastq"}{$sample}{"R1"},"\n";
		}
		if ($config{"SampleInfo"}{"fastq"}{$sample}{"R1"} eq  $config{"SampleInfo"}{"fastq"}{$sample}{"R2"}) {
			$die++;
			print $log "sample:$sample R1 R2 was the same file!\n";
		}
		unless($config{"SampleInfo"}{"group"}{$sample}){
			$die++;
			print $log "sample:$sample has no group info,check!\n";
		}
	}
	die "there is at least $die errors in the config file ,please check!\n" if $die ;
	@samples = keys %{$config{"SampleInfo"}{"group"}};
	my %groups;
	foreach my $sample (@samples) {
		$groups{$config{"SampleInfo"}{"group"}{$sample}}=1;
	}
	foreach my $group1 (keys %{$config{"SampleInfo"}{"contract"}}) {
		unless (exists $groups{$group1}) {
			$die++;
			print "group id: $group1 in contract is not exist in sample group info";
		}
		foreach my $group2 (keys %{$config{"SampleInfo"}{"contract"}{$group1}}) {
			unless (exists $groups{$group2}) {
				$die++;
				print "group id: $group2 in contract is not exist in sample group info";
			}
		}
	}
	my $species=$config{"Annotation"}{"species"};
	unless ($config{"NR"}{$species} && $config{"eggNOG"}{$species}) {
		$die++;
		print $log "species:$species- is wrong!!\n";
	}
	die "there is at least $die errors in the config file ,please check!\n" if $die ;

}
########################################################################################################
sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}
################################################################################################################
sub revcom(){#&revcom($ref_seq);
	#��ȡ�ַ������еķ��򻥲����У����ַ�����ʽ���ء�ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}
################################################################################################################
sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_%02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
################################################################################################################
