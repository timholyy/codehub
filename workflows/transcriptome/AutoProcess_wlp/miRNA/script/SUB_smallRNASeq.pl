#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($ProgramDirectory,$Index1,$Project_ID,$linux_sys,$chromosome);
GetOptions(
                "D=s"=>\$ProgramDirectory,
                "I=s"=>\$Index1,
		"C=s"=>\$chromosome,
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );


my $usage=<<"USAGE";
	Usage:
	$0 -D <ProgramDirectory> -I <bowtie1-index> -C <chromosome> -P <Project_ID> -IP <240>
		<-D> ProgramDirectory
		<-I> bowtie1-index name
		<-C> chromosome.txt

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($ProgramDirectory and $Index1 and $Project_ID and $chromosome);

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($perl_sRNA_split_unique_reads,$perl_sRNA_split_distribution_in_genome);
if($linux_sys eq "240"){
	my $SH_sRNA_dir="/home/R05/bin/miRNA/sRNA/smallRNA";
	my $SH_wlp_sRNA_dir="/home/R05/bin/miRNA/sRNA/small_wlp";
	$perl_sRNA_split_unique_reads="$SH_sRNA_dir/sRNA_split_unique_reads.pl";
	$perl_sRNA_split_distribution_in_genome="$SH_wlp_sRNA_dir/sRNA_split_distribution_in_genome.pl";
}
if($linux_sys eq "YZ2"){
	my $SH_sRNA_dir="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script";
	$perl_sRNA_split_unique_reads="$SH_sRNA_dir/sRNA_split_unique_reads.pl";
	$perl_sRNA_split_distribution_in_genome="$SH_sRNA_dir/sRNA_split_distribution_in_genome.pl";
}


#------------------- directory ------------------------------------
my $dir_smallRNASeq="$ProgramDirectory/03_smallRNASeq";
my $dir_design="$ProgramDirectory/design";
&OutDir($dir_smallRNASeq);
&OutDir("$dir_smallRNASeq/SH");
#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="\n";
$tmp_command.="cd $dir_smallRNASeq && ";

# Group read plates into batches
if($Index1 eq "None"){
	$tmp_command.="mapper_196_bak.pl $dir_design/config_mirdeep -d -e -h -m -s $dir_smallRNASeq/reads_collapsed.fa -v -n\n\n";
}else{
	$tmp_command.="mapper_196_bak.pl $dir_design/config_mirdeep -d -e -h -m -r 10 -p $Index1 -s $dir_smallRNASeq/reads_collapsed.fa -t $dir_smallRNASeq/reads_collapsed_vs_genome.arf -v -n\n\n";
}

#-e              input file is fastq format
#-d              input file is a config, options -a -b -c or -e nust be given with option -d 
#-g              three-letter prefix for reads (by default 'seq')
#-h              parse to fasta format
#-l              discard reads shorter than length,default 18
#-m              collapse reads
#-g              genome bowtie index.
#-q              map with one mismatch in the seed (mapping takes longer)
#-r int          a read is allowed to map up to this number of positions in the genome  default is 5
#-s file         print processed reads to this file
#-t file         print read mappings to this file
#-u              do not remove directory with temporary files
#-v              outputs progress report
#-n              overwrite existing files
#-o              number of threads to use for bowtie

$tmp_command.="perl $perl_sRNA_split_unique_reads $dir_design/config $dir_smallRNASeq/reads_collapsed.fa $dir_smallRNASeq\n\n";

if($Index1 ne "None"){
	$tmp_command.="perl $perl_sRNA_split_distribution_in_genome $dir_design/config $dir_smallRNASeq/reads_collapsed_vs_genome.arf $chromosome $dir_smallRNASeq/\n\n";
}


#print "$tmp_command\n";

open R,">$dir_smallRNASeq/SH/$Project_ID.tmp_smallRNASeq.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_smallRNASeq/SH/$Project_ID.smallRNASeq.sh";
print R "sh $dir_smallRNASeq/SH/$Project_ID.tmp_smallRNASeq.sh\n";
close R;

#------------------- sub function ------------------------------------
sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}
