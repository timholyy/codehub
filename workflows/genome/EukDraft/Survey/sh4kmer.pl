#!/usr/bin/perl 

#=================================================================================================================================================

=head1 Name

sh4kmer.pl

=head1 Description

Survey is the first step for denovo assembly. This program is used to generate shell files for kmer analysis which helps to estimate genome size, repeats and heterozygosous rate.

    Here, the program could possibly produce 6 shells at most. They are
    (1) k*_fq2fa.sh is used for format transformation from fastq to fasta, only be produced when needed;
    (2) k*_cutfa.sh is used to cut large fasta files and delete them after cutting, produced when input compressed files with size >6G or large fasta file with size >12G, the size of each splitted fasta file is about 5~10G;
    (3) k*_meryl.sh is used for meryl to build tables;
    (4) k*_run.sh is used to merge all the meryl tables and transform to xls file, then using the xls file to estimate genome size, heterozygous rate, repeat and draw Poisson figures;
    (5) delete.sh is used to delete files in data and shell directories, including intermediate data naming as "*.fa*" and shells naming as "*.sh.*"; the "*merge.mc*" will not be deleted in case for further survey, delete them manually if needed;
    (6) k*_qsub.sh is used to run all the above shells.
	It generates data directory to store intermediate data, shell directory to store shells and their logs, result directory to store all result files and a final Result_summary.xls in the outdir directory. A newlist with cutting fasta files is produced for a different kmer analysis saving fq2fa and cut procedures.

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  04/30/2012 10:36:05 PM

=head1 Usage

    Parameters Options:
    -h|help                      description for this program
    -l|list    <str> [required]  input a list containing absolute paths and files' names, no soft links or shortcuts for paths, otherwise errors will be caused 
    -k|kmer    <str> [required]  set a kmer number, usually is 17,31
    -vf        <str> [optional]  set a virtual free memory to run meryl when building a table, default is 16G; for 17-kmer is 16G, for 31-kmer is 30G
    -o|outdir  <str> [optional]  set a output directory, default is current directory
    -cutf      <int> [optional]  set a number of pieces to cut, default number could be calculated by the program, the splitted file about 5~10G 
    -mj|maxjob <int> [optional]  set a maximum number of jobs to throw out for the same time, only applied for jobs in shells k*_fq2fa.sh, k*_cutfa.sh and k*_meryl.sh, default number is about half of the total jobs number in each shell calculated by the program
    -q|queue   <str> [optional]  set a queue for all shells, default is pg.q and all.q
    -rm|remove <int> [optional]  set whether automatically remove some files and directories in data ("*.fa*") and shell ("*.sh.*"), 1 for yes, 0 for no, default is 0; It is not recommended to be used, a better way is to run delete.sh separately after checking the result
    -add       <str> [optional]  set an additional file path of previous meryl result for further survey, absolute path is required.
    perl sh4kmer.pl -l <list> -k <kmer> [-vf 30G] [-o outdir] [-cutf 4] [-mj 10] [-q all.q] [-rm 1] [-add absolute path]
    nohup sh k*_qsub.sh >k*_qsub.sh.log 2>k*_qsub.sh.err &

=head1 Exmple

    perl sh4kmer.pl -l list -k 31 -vf 30G  
    nohup sh k31_qsub.sh >k31_qsub.sh.log 2>k31_qsub.sh.err &

=cut

#================================================================================================================================================

use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use Cwd 'abs_path';

my ($help,$list,$kmer,$outdir,$cutf,$vf,$queue,$home_node,$project,$mj,$rm,$add);

GetOptions(
		"h|?|help"         =>\$help,      
		"l|list=s"         =>\$list,      
		"k|kmer=s"         =>\$kmer,      
		"o|outdir:s"       =>\$outdir,    
		"cutf:i"           =>\$cutf,
		"vf:i"             =>\$vf,
		"q|queue:s"        =>\$queue,
		"p|project:s"      =>\$project,
		"nd|homenode:s"    =>\$home_node,
		"mj|maxjob:i"      =>\$mj,
		"rm|remove:i"      =>\$rm,
		"add:s"            =>\$add,
		);
die `pod2text $0` if $help;
die `pod2text $0` unless $list;

print STDERR "Program begin at:\t".`date`."\n";

##set initial parameters
$outdir ||= ".";
$outdir = abs_path ($outdir);
my $shell = "$outdir/shell";
my $data = "$outdir/data";
my $result ||= "$outdir/result";
`mkdir $outdir` unless (-d "$outdir");
`mkdir $shell` unless (-d "$shell");
`mkdir $data` unless (-d "$data");
`mkdir $result` unless (-d $result);
$vf ||= "16";
$rm ||= 0;

my @fqs=qw();     ##@fqs:fastq format files;
my @fas=qw();     ##@fa:fasta format files;
my @fas_cut=qw(); ##@fas_cut: fasta files with large size;
my @merge_s=qw(); ##@merge_s:files processed by meryl and to be merge by merge;
my $out_name = basename $outdir; ##outdir name
my $sh_prefix = "$shell/k$kmer\_$out_name"; ##shell prefix

##read files in list and sort them by their formats
open IN_LST, "<$list" or die $!;
while (<IN_LST>){
	chomp;
	if ($_ =~ /\.gz/ || $_ =~ /\.fq/|| $_ =~ /\.fastq/){push (@fqs,$_);
	}else {&cut_fa($_,$_,12);}
}
close IN_LST;

##variables with suffix of "_path" means the path for each software
my $qsub_path = "perl /ngs/PG/xinying/bin/survey/qsub-sge.pl --convert no";
#my $qsub_path = "perl /ngs/PG/zhangjinbo/bin/common/qsub-sge.pl --convert no";
#my $qsub_path = "perl /ngs/PG/zhangyuan/software/annotation/work/qsub-sge.pl";
$qsub_path .= " --queue $queue" if (defined $queue);
$qsub_path .= " --project $project" if (defined $project);
$qsub_path .= " --homenode $home_node" if (defined $home_node);
$qsub_path .= " --resource";

##open the qsub_sge.sh
open OUT_QSUB,">$sh_prefix\_qsub.sh" or die $!;

##decide whether to create fq2fa.sh which transforms the format from fq2fa and change names as well
my $fqs_len = @fqs;
if ($fqs_len != 0 ){
	my $fq2fa_path = "perl /ngs/PG/xinying/bin/survey/fq2fa.pl";

	open OUT_FQ2FA, ">$sh_prefix\_fq2fa.sh" or die $!;
	foreach (@fqs){
		my $fa = basename $_;
		$fa =~ s/\.fq.gz|\.fastq.gz|\.fq|\.fastq|\.fa.gz|\.fasta.gz/\.fa/;
		$fa =~ s/\.gz//;
		if ($_ =~ /\.fa.gz/|| $_ =~ /\.fasta.gz/){
			print OUT_FQ2FA "gunzip -dc $_ >$data/$fa\n";
		}else{
			print OUT_FQ2FA "$fq2fa_path $_ $data/$fa\n";
		}
		&cut_fa($_,"$data/$fa",20);
	}
    my $mj2=(defined $mj)? $mj : &estimate($fqs_len,2,4);
	print OUT_QSUB "$qsub_path vf=1G -maxjob $mj2 $sh_prefix\_fq2fa.sh\n";
    close OUT_FQ2FA;
}	

##cut fasta file and defined cutf
sub cut_fa
{
	my ($in,$out,$std) = @_;
	my $size = (split/\s+/,`du -sh $in`)[0];
    if ( $size =~/G/ ){
		$size =~ s/G$//;
		if ($size < $std ){push (@fas,$out);
		}else {
		    my $cutf2 = (defined $cutf)? $cutf : &estimate($size,$std);
			my $out2 = join ":",$out,$cutf2;
			push (@fas_cut,$out2);
		}
	}else{push (@fas,$out);}
}

##estimate maxjob number and cutf for each cutfa
sub estimate{
	my ($total,$piece,$max) = @_;
	my $rtn = int($total/$piece)+1;
	if (defined $max) {$rtn = ($rtn-1>$max)? $rtn-1 : $max;}
	return $rtn;
}

##decide whether to create cutfa.sh which to cut large size fasta files into small pieces
my $fas_cut_len = @fas_cut;
if ($fas_cut_len != 0){
	my $cutfa_path = "perl /ngs/PG/xinying/bin/survey/cutfa.pl";

    open OUT_CUTFA, ">$sh_prefix\_cutfa.sh" or die $!;
	foreach (@fas_cut){
		my $file = (split/\:/,$_)[0];
		my $prefix = basename $file;
		my $cutf2 = (split/\:/,$_)[1];
		print OUT_CUTFA "$cutfa_path -cutf $cutf2 $file $data\n";
		print OUT_CUTFA "rm $file\n";
		for my $i (1..$cutf2){
			my $cut = "$data/$prefix.$i";
			push (@fas,$cut);
		}
	}
    my $mj2=(defined $mj)? $mj : &estimate($fas_cut_len,2,4);
	print OUT_QSUB "$qsub_path vf=1G --line 2 -maxjob $mj2 $sh_prefix\_cutfa.sh\n";	
	close OUT_CUTFA;
}

##use meryl to build a table and produce new list
my $meryl_path = "/ngs/PG/xinying/software/survey/meryl";
my $memory = sprintf("%.f",$vf*0.8*1000);
my $params = "-B -C -v -memory $memory -c 0 -m $kmer";

open OUT_LST, ">$outdir/$out_name.newlst" or die$!;
open OUT_MERYL, ">$sh_prefix\_meryl.sh" or die $!;
foreach (@fas){
	my $prefix = basename $_;
	my $name = "$prefix\_$kmer";
	print OUT_MERYL "$meryl_path $params -s $_ -o $data/$name\n";
	print OUT_LST "$_\n";
	my $s = "$data/$name";
	push (@merge_s, $s);
}
my $fas_len = @fas;
my $mj2=(defined $mj)? $mj : &estimate($fas_len,2,4);
print OUT_QSUB "$qsub_path vf=$vf"."G -maxjob $mj2 $sh_prefix\_meryl.sh\n";
close OUT_MERYL;
close OUT_LST;

##use meryl to modify the table, R.pl to draw a figure and gce to calculate the genome size
#my $kmer_path = "perl /ngs/PG/xinying/bin/survey/stat4krst_v1.0.pl";
my $kmer_path = "perl /ngs/PG/xinying/bin/survey/2result.pl";

open OUT_RUN, ">$sh_prefix\_run.sh" or die $!;
push (@merge_s,$add) if (defined $add);
my $merges = join " -s ", @merge_s;
my $xls_prefix = "k$kmer\_$out_name\_merge";
print OUT_RUN "$meryl_path -M add -s $merges -o $data/$xls_prefix\n";
print OUT_RUN "$meryl_path -Dh -s $data/$xls_prefix > $result/$xls_prefix.xls\n";
print OUT_RUN "source /ngs/PG/xinying/software/package/.bash_profile\n";
#print OUT_RUN "source /novogene/home/xinying/.bash_profile\n";
print OUT_RUN "$kmer_path -k $kmer -l $outdir/$out_name.newlst -n $out_name $result/$xls_prefix.xls $outdir\n";
close OUT_RUN;
#print OUT_QSUB "$qsub_path vf=1G --lines 4 -maxjob 1 $sh_prefix\_run.sh\n";
print OUT_QSUB "qsub -cwd -l vf=1G -q pg.q -V $sh_prefix\_run.sh\n";

##delete intermediate files
open OUT_RM, ">$shell/delete.sh" or die $!;
print OUT_RM "rm -r $shell/*.sh.*\n";
print OUT_RM "rm -r $data/*.fa*\n";
#print OUT_RM "rm -r $add.*\n" if (defined $add);
close OUT_RM;

if ($rm == 1){print OUT_QSUB "nohup sh $shell/delete.sh >delete.sh.log 2>delete.sh.err &\n";}
close OUT_QSUB;

print "NOTE: New directories data, shell, result and a newlist has been created in $outdir!\nPLEASE nohup the k$kmer\_$out_name\_qsub.sh in directory $shell.\nCOMMAND: nohup sh k$kmer\_$out_name\_qsub.sh >k$kmer\_$out_name\_qsub.sh.log 2>k$kmer\_$out_name\_qsub.sh.err & \n\n";
print STDERR "Program finally at:\t".`date`."\n";
