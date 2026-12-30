#!/usr/bin/perl 

#=================================================================================================================================================

=head1 Name

sh4kmer.pl

=head1 Description

Survey is the first step for denovo assembly. This program is used to generate shell files for kmer analysis which helps to estimate genome size, repeats and heterozygosous rate.

    Here, the program could possibly produce 5 shells at most. They are
    (1) k*_fq2cutfa.sh is used for format transformation from fastq to fasta; besides, it is also used to cut large fasta files and delete them after cutting, produced when input compressed files with size >6G or large fasta file with size >12G, the size of each splitted fasta file is about 5~10G, only created when needed;
    (2) k*_meryl.sh is used for meryl to build tables;
    (3) k*_run.sh is used to merge all the meryl tables and transform to xls file, then using the xls file to estimate genome size, heterozygous rate, repeat and draw Poisson figures;
    (4) delete.sh is used to delete files in data and shell directories, including intermediate data naming as "*.fa*" and shells naming as "*.sh.*"; the "*merge.mc*" will not be deleted in case for further survey, delete them manually if needed;
    (5) k*_qsub.sh is used to run all the above shells.
	It generates data directory to store intermediate data, shell directory to store shells and their logs, result directory to store all result files and a final Result_summary.xls in the outdir directory. A newlist with cutting fasta files is produced for a different kmer analysis saving fq2cutfa and cut procedures.

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  04/30/2012 10:36:05 PM

=head1 Usage

    Parameters Options:
    -h|help                      description for this program
    -l|list      <str> [required]  input a list containing absolute paths and files' names, no soft links or shortcuts for paths, otherwise errors will be caused 
    -k|kmer      <int> [required]  set a kmer number, usually is 17,31
    -o|outdir    <str> [optional]  set a output directory, default is current directory
    -n|name      <str> [optional]  set a title name for the result, default is list name
    -vf          <str> [optional]  set a virtual free memory to run meryl when building a table, default is 16G; for 17-kmer is 16G, for 31-kmer is 30G
    -cutf        <int> [optional]  set a number of pieces to cut, default number could be calculated by the program, the splitted file about 5~10G 
    -mj|maxjob   <int> [optional]  set a maximum number of jobs to throw out for the same time, only applied for jobs in shells k*_fq2cutfa.sh, k*_cutfa.sh and k*_meryl.sh, default number is about half of the total jobs number in each shell calculated by the program
    -q|queue     <str> [optional]  set a queue for all shells, default is pg.q and all.q
    -P|project   <str> [optional]  set a projects for all shells, default is empty
    -h|homenode  <str> [optional]  set a home node for all shells, default is all nodes
    -rm|remove   <int> [optional]  set whether automatically remove some files and directories in data ("*.fa*") and shell ("*.sh.*"), 1 for yes, 0 for no, default is 0; It is not recommended to be used, a better way is to run delete.sh separately after checking the result
    -Dt          <int> [optional]  set whether output kmer frequences result, 1 for yes, 0 for no, default is 0
    -add         <str> [optional]  set an additional file path of previous meryl result for further survey, absolute path is required.
    perl sh4kmer.pl -l <list> -k <kmer> [-vf 30G] [-o outdir] [-cutf 4] [-mj 10] [-q all.q] [-rm 1] [-add absolute path]
    nohup sh k*_qsub.sh >k*_qsub.sh.log 2>k*_qsub.sh.err &

=head1 Exmple

    perl sh4kmer.pl -l species.lst -k 17 -n species  
    perl sh4kmer.pl -l species.newlst -k 31 -vf 30G
    perl sh4kmer.pl -l species.lst -k 17 -add *merge_17 -o species_new
    perl sh4kmer.pl -l species.lst -k 17 -Dt 1
    perl sh4kmer.pl -l species.lst -k 17 -q mem.q -P mem -h compute-0-0
    nohup sh k*_qsub.sh >k*_qsub.sh.log 2>k*_qsub.sh.err &

=cut

#================================================================================================================================================

use strict;
use warnings;
use Getopt::Long;
use File::Basename;
use Cwd 'abs_path';

my ($help,$list,$kmer,$outdir,$name,$cutf,$vf,$queue,$home_node,$project,$mj,$rm,$Dt,$add);

GetOptions(
		"help"             =>\$help,      
		"l|list=s"         =>\$list,      
		"k|kmer=i"         =>\$kmer,      
		"o|outdir:s"       =>\$outdir,    
		"n|name:s"         =>\$name,
		"cutf:i"           =>\$cutf,
		"vf:s"             =>\$vf,
		"q|queue:s"        =>\$queue,
		"P|project:s"      =>\$project,
		"h|homenode:s"     =>\$home_node,
		"mj|maxjob:i"      =>\$mj,
		"rm|remove:i"      =>\$rm,
		"Dt:i"             =>\$Dt,
		"add:s"            =>\$add,
		);
die `pod2text $0` if $help;
die `pod2text $0` unless $list;
die "cutf should >=1\n" if (defined $cutf && $cutf == 0);

print STDERR "Program begin at:\t".`date`."\n";

##set initial parameters
$outdir ||= "./";
$outdir = abs_path ($outdir);
my $shell = "$outdir/shell";
my $data  = "$outdir/data";
my $result ||= "$outdir/result";
`mkdir $outdir` unless (-d $outdir);
`mkdir $shell`  unless (-d $shell);
`mkdir $data`   unless (-d $data);
`mkdir $result` unless (-d $result);
$vf ||= "16G";
$rm ||= 0;
$Dt ||= 0;

my @fqs=qw();     ##@fqs:     fa.gz, fq & fq.gz;
my @fas=qw();     ##@fa:      fa with small size;
my @cuts=qw();    ##@cuts:    fa, fq & fq.gz with large size;
my @merge_s=qw(); ##@merge_s: files processed by meryl and to be merge by merge;
my $out_name= (defined $name) ? $name : basename $list; ##title name
$out_name =~ s/\.lst|\.list|\.newlst|\.newlist//;
my $sh_prefix="$shell/k$kmer\_$out_name"; ##shell prefix
my $basecnt =""; ##base.cnt

##variables with suffix of "_path" means the path for each software
my $qsub_path = "perl /ngs/PG/xinying/bin/survey/qsub-sge.pl --convert no";
#my $qsub_path = "perl /ngs/PG/zhangyuan/software/annotation/work/qsub-sge.pl";
my $fq2cutfa_path = "perl /ngs/PG/xinying/bin/survey/fq2cutfa.pl";
my $cnt_bases4fls_path = "perl /ngs/PG/xinying/bin/survey/cnt_bases4fls.pl";
#my $kmer_path = "perl /ngs/PG/xinying/bin/survey/stat4krst_v1.0.pl";
my $kmer_path = "perl /ngs/PG/xinying/bin/survey/kmer_result.pl";
my $meryl_path = "/ngs/PG/xinying/software/survey/meryl";
#my $params = "-B -C -v -memory 614400 -threads 3 -c 0 -m $kmer";
my $params = "-B -C -v -memory 644000 -threads 1 -c 0 -m $kmer";

##open the shells
open OUT_QSUB,">$sh_prefix\_qsub.sh" or die $!;

##read files in list and sort them by their formats
open IN_LST, "<$list" or die $!;
while (<IN_LST>){
	chomp;
	if ($_ =~ /\.gz$|\.fq|\.fastq/g){
		my $cutf1 = &cutfa($_,7);
		my $out = join ":",$_,$cutf1;
		push (@cuts,$out);
	}else {
		my $cutf1 = &cutfa($_,12);
		if ($cutf1 ==1 ){
			push (@fas,$_);
		}else{
			my $out = join ":",$_,$cutf1;
			push (@cuts,$out);
#			print "@fas\n\n";
		}
	}
}
close IN_LST;

## create fq2cutfa.sh which transforms the format from fq2fa and cut large ones as well
my $cut_len = @cuts;
if ($cut_len != 0){
	open OUT_Q2CA, ">$sh_prefix\_fq2cutfa.sh" or die $!;
	if (@fas ne ""){
		foreach (@fas){
			print OUT_Q2CA "$cnt_bases4fls_path -n $out_name $_ $data\n";
		}
	}
	foreach (@cuts){
		my $file = (split/\:/,$_)[0];
		my $prefix = basename $file;
		my $cutf2 = (split/\:/,$_)[1];
		$prefix=~ s/\.fq.gz|\.fastq.gz|\.fq|\.fastq|\.fa.gz|\.fasta.gz/\.fa/g;
		$prefix=~ s/\.gz|\.fq|\.fastq//g;
		print OUT_Q2CA "$fq2cutfa_path -cutf $cutf2 -n $out_name $file $data\n";
		if ($cutf2 == 1){
			my $cut = "$data/$prefix";
			push (@fas,$cut);
		}else{
			for my $i (1..$cutf2){
				my $cut = "$data/$prefix.$i";
				push (@fas,$cut);
			}
		}
	}
    my $mj2=(defined $mj)? $mj : &estimate($cut_len,2,4);
	print OUT_QSUB "$qsub_path --resource vf=1G -maxjob $mj2 $sh_prefix\_fq2cutfa.sh\n";
    close OUT_Q2CA;
	$basecnt="$data/$out_name.base.cnt";
}

##cut fasta file and defined cutf
sub cutfa
{
	my ($in,$std) = @_;
	my $cutf0 = 1;
	if (!(defined $cutf && $cutf == 1 )){
		if (defined $cutf) {
			$cutf0 = $cutf;
		}else{
			my $size = (split/\s+/,`du -sh $in`)[0];
			if ( $size =~/G/ ){
				$size =~ s/G$//;
				if ($size > $std ){
					$cutf0 = (defined $cutf)? $cutf : &estimate($size,$std);
				}
			}
		}
	}
	return $cutf0;
}

##estimate maxjob number and cutf for each cutfa
sub estimate{
	my ($total,$piece,$max) = @_;
	my $rtn = int($total/$piece)+1;
	if (defined $max) {$rtn = ($rtn-1>$max)? $rtn-1 : $max;}
	return $rtn;
}

##use meryl to build a table and produce new list
open OUT_LST, ">$outdir/$out_name.newlst" or die$!;
open OUT_MERYL, ">$sh_prefix\_meryl.sh" or die $!;
foreach (@fas){
	my $prefix = basename $_;
	my $s = "$data/$prefix\_$kmer";
	print OUT_MERYL "$meryl_path $params -s $_ -o $s\n";
	print OUT_LST "$_\n";
	push (@merge_s, $s);
}
my $fas_len = @fas;
my $mj3=(defined $mj)? $mj : &estimate($fas_len,2,4);

##use meryl to modify the table, R.pl to draw a figure and gce to calculate the genome size
open OUT_RUN, ">$sh_prefix\_run.sh" or die $!;
my $xls_prefix = "k$kmer\_$out_name\_merge";
my $tmp;
push (@merge_s,$add) if (defined $add);
if (@merge_s == 1) {
	$tmp = $merge_s[0];
}else{
	my $merges = join " -s ", @merge_s;
	print OUT_RUN "$meryl_path -M add -s $merges -o $data/$xls_prefix\n";
	$tmp = "$data/$xls_prefix";
}
print OUT_RUN "$meryl_path -Dh -s $tmp > $result/$xls_prefix.xls\n";

if ($basecnt ne ""){
	print OUT_RUN "$kmer_path -k $kmer -l $basecnt -n $out_name $result/$xls_prefix.xls $outdir\n";}else {print OUT_RUN "$kmer_path -k $kmer -n $out_name $result/$xls_prefix.xls $outdir\n";}

if ($Dt == 1){
	print OUT_RUN "$meryl_path -Dt -n 1 -s $tmp > $data/$xls_prefix.kfreq\n";
	print OUT_RUN "gzip -1 $data/$xls_prefix.kfreq\n";
}else{
	print OUT_RUN "#$meryl_path -Dt -n 1 -s $tmp > $data/$xls_prefix.kfreq\n";
	print OUT_RUN "#gzip -1 $data/$xls_prefix\_freq.kfreq\n";
}

open OUT_RM, ">$shell/delete.sh" or die $!;
##delete intermediate files
print OUT_RM "rm -r $shell/*.sh.*\n";
print OUT_RM "rm -r $data/*.fa*\n";
#print OUT_RM "rm -r $add.*\n" if (defined $add);

$qsub_path .= " --queue $queue --project $project --homenode $home_node " if (defined $queue && defined $project && defined $home_node);
#$qsub_path .= " --project $project" if (defined $project);
#$qsub_path .= " --homenode $home_node" if (defined $home_node);
print OUT_QSUB "$qsub_path --resource vf=$vf -maxjob $mj3 $sh_prefix\_meryl.sh\n";
print OUT_QSUB "qsub -cwd -l vf=1G $sh_prefix\_run.sh\n";
if ($rm == 1){print OUT_QSUB "nohup sh $shell/delete.sh >delete.sh.log 2>delete.sh.err &\n";}

close OUT_QSUB;
close OUT_LST;
close OUT_MERYL;
close OUT_RUN;
close OUT_RM;

print "NOTE: New directories data, shell, result and a newlist has been created in $outdir!\nPLEASE nohup the k$kmer\_$out_name\_qsub.sh in directory $shell .\nCOMMAND: nohup sh k$kmer\_$out_name\_qsub.sh >k$kmer\_$out_name\_qsub.sh.log 2>k$kmer\_$out_name\_qsub.sh.err & \n\n";
print STDERR "Program finally at:\t".`date`."\n";
