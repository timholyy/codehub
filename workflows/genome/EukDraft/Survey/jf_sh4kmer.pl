#!/usr/bin/perl 

#=================================================================================================================================================

=head1 Name

sh4kmer.pl

=head1 Description

Survey is the first step for denovo assembly. This program is used to generate shell files for kmer analysis which helps to estimate genome size, repeats and heterozygosous rate.

    Here, the program could possibly produce 4 shells. They are
    (1) k*_jellyfish.sh is used for jellyfish to build tables;
    (2) k*_run.sh is used to merge all the jellyfish tables and transform them to xls file, then using the xls file to estimate genome size, heterozygous rate, repeat and draw Poisson figures;
    (3) delete.sh is used to delete files in data and shell directories, including intermediate data naming as "*_0*" and shells naming as "*.sh.*"; the "*.merge" will not be deleted in case for further survey, delete them manually if needed;
    (4) k*_qsub.sh is used to run all the above shells.
	It generates data directory to store intermediate data, shell directory to store shells and their logs, result directory to store all result files and a final Result_summary.xls in the outdir directory. A newlist with cutting fasta files is produced for a different kmer analysis saving fq2fa and cut procedures.

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  2.0                                  
Created:  06/29/2012 11:06:05 PM

=head1 Usage

    Parameters Options:
    -h|help                      description for this program
    -l|list    <str> [required]  input a list containing absolute paths and files' names, no soft links or shortcuts for paths, otherwise errors will be caused 
    -k|kmer    <int> [required]  set a kmer number, usually is 17,31
    -vf        <int> [optional]  set a virtual free memory to run meryl when building a table, default is 16(G); for 17-kmer is 16(G), for 31-kmer is 30(G)
    -o|outdir  <str> [optional]  set a output directory, default is current directory
    -mj|maxjob <int> [optional]  set a maximum number of jobs to throw out for the same time, only applied for jobs in shells k*_jellyfish.sh, default number is about half of the total jobs number in each shell calculated by the program
    -q|queue   <str> [optional]  set a queue for all shells, default is pg.q and all.q
    -rm|remove <int> [optional]  set whether automatically remove some files and directories in data ("*_0") and shell ("*.sh.*"), 1 for yes, 0 for no, default is 0; It is not recommended to be used, a better way is to run delete.sh separately after checking the result
    -add       <str> [optional]  set an additional file path of previous meryl result for further survey, absolute path is required.
    perl sh4kmer.pl -l <list> -k <kmer> [-vf 30G] [-o outdir] [-mj 10] [-q all.q] [-rm 1] [-add absolute path]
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

my ($help,$list,$kmer,$outdir,$vf,$queue,$mj,$rm,$add);

GetOptions(
		"h|?|help"         =>\$help,      
		"l|list=s"         =>\$list,      
		"k|kmer=i"         =>\$kmer,      
		"o|outdir:s"       =>\$outdir,    
		"vf:i"             =>\$vf,
		"q|queue:s"        =>\$queue,
		"mj|maxjob:i"      =>\$mj,
		"rm|remove:i"      =>\$rm,
		"add:s"            =>\$add,
		);
die `pod2text $0` if $help;
die `pod2text $0` unless $list;

print STDERR "Program begin at:\t".`date`."\n";

##set initial parameters
$outdir    ||=  ".";
$outdir      =  abs_path ($outdir);
my $shell    =  "$outdir/shell";
my $data     =  "$outdir/data";
my $result ||=  "$outdir/result";
`mkdir $outdir` unless (-d $outdir);
`mkdir $shell`  unless (-d $shell);
`mkdir $data`   unless (-d $data);
`mkdir $result` unless (-d $result);
$vf ||= "16";
$rm ||= 0;

#my @fqs=qw();     ##@fqs:fastq format files;
my @merge_s=qw(); ##@merge_s:files processed by meryl and to be merge by merge;
my $out_name = basename $outdir; ##outdir name
my $sh_prefix = "$shell/k$kmer\_$out_name"; ##shell prefix

##variables with suffix of "_path" means the path for each software
my $qsub_path = "perl /ngs/PG/zhangjinbo/bin/common/qsub-sge.pl --convert no";
#my $qsub_path = "perl /ngs/PG/zhangyuan/software/annotation/work/qsub-sge.pl";
$qsub_path .= " --queue $queue" if (defined $queue);

my $jf_path = "/ngs/PG/xinying/software/survey/jellyfish-1.1.5/bin/jellyfish";
my $kmer_path = "perl /ngs/PG/xinying/bin/survey/2result.pl";
my $hash_size = sprintf ("%.f",$vf*0.8);
my $params = "-m $kmer -c 3 -s $hash_size"."G --timing";

##open all shells
open OUT_QSUB, ">$sh_prefix\_qsub.sh" or die $!;
open OUT_JF,   ">$sh_prefix\_jf.sh" or die $!;
open OUT_RUN,  ">$sh_prefix\_run.sh" or die $!;
open OUT_RM,   ">$shell/delete.sh" or die $!;

##use jellyfish to build a table and produce new list
open IN_LST,   "<$list" or die $!;
while (<IN_LST>){
	chomp;
	my $prefix = basename $_;
	my $name = "$data/$prefix\_$kmer";
	if ($_ =~ /\.gz$/){
		print OUT_JF "gzip -dc $_|$jf_path count $params $name.timing -o $name -C /dev/stdin\n";
	}else{
		print OUT_JF "$jf_path count $params $name.timing -o $name -C $_\n";
	}
	push (@merge_s, "$name\_0");
}
my $jf_len = @merge_s;
my $mj2=(defined $mj)? $mj : &estimate($jf_len,2,4);

##estimate maxjob number and cutf for each cutfa
sub estimate{
	my ($total,$piece,$max) = @_;
	my $rtn = int($total/$piece)+1;
	if (defined $max) {$rtn = ($rtn-1>$max)? $rtn-1 : $max;}
	return $rtn;
}

##use jellyfish to modify the table, R.pl to draw a figure and gce to calculate the genome size
push (@merge_s,$add) if (defined $add);
my $merges = join " ", @merge_s;
my $xls_prefix = "k$kmer\_$out_name";
print OUT_RUN "echo merge begin at:\tdate\n";
print OUT_RUN "$jf_path merge $merges -o $data/$xls_prefix.merge\n";
print OUT_RUN "echo merge end at:\tdate\necho stats begin at:\tdate\n";
print OUT_RUN "$jf_path stats $data/$xls_prefix.merge -o $result/$xls_prefix.stat\n";
print OUT_RUN "echo stats end at:\tdate\necho histo begin at:\tdate\n";
print OUT_RUN "$jf_path histo $data/$xls_prefix.merge -h 100000 -o $result/$xls_prefix\_histo.xls\n";
print OUT_RUN "echo histo end at:\tdate\necho estimate begin at:\tdate\n";
print OUT_RUN "source /ngs/PG/xinying/software/package/.bash_profile\n";
print OUT_RUN "$kmer_path -k $kmer -n $out_name $result/$xls_prefix\_histo.xls $outdir\n";
print OUT_RUN "echo estimate end at:\tdate\n";

##delete intermediate files
print OUT_RM "rm -r $shell/*.sh.*\n";
print OUT_RM "rm -r $data/*_0\n";

print OUT_QSUB "$qsub_path --resource vf=$vf"."G -maxjob $mj2 $sh_prefix\_jellyfish.sh\n";
print OUT_QSUB "qsub -cwd -l vf=1G -q pg.q -V $sh_prefix\_run.sh\n";
print OUT_QSUB "nohup sh $shell/delete.sh >delete.sh.log 2>delete.sh.err &\n" if ($rm == 1);

close IN_LST;
close OUT_JF;
close OUT_RUN;
close OUT_RM;
close OUT_QSUB;

print "NOTE: New directories data, shell, result and a newlist has been created in $outdir!\nPLEASE nohup the k$kmer\_$out_name\_qsub.sh in directory $shell.\nCOMMAND: nohup sh k$kmer\_$out_name\_qsub.sh >k$kmer\_$out_name\_qsub.sh.log 2>k$kmer\_$out_name\_qsub.sh.err & \n\n";
print STDERR "Program finally at:\t".`date`."\n";
