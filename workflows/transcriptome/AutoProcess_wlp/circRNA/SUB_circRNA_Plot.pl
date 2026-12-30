#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($ProgramDirectory,$chromosome,$Project_ID,$linux_sys);
GetOptions(
                "D=s"=>\$ProgramDirectory,
                "C=s"=>\$chromosome,
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys

            );



my $usage=<<"USAGE";
	Usage:
	$0 -D <ProgramDirectory> -C <chromosome> -P <Project_ID>
		<-D> ProgramDirectory
		<-C> chromosome file 
		<-P> Project_ID
		<-IP> linux_sys
USAGE

die $usage unless($ProgramDirectory and $chromosome and $Project_ID);

#------------------- circRNA perl script ------------------------------------
#my $linux_sys="YZ1";
my ($dir_perl);
if($linux_sys eq "240"){
	$dir_perl="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/";
}
if($linux_sys eq "YZ1"){
	$dir_perl="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA/bin/";
}
if($linux_sys eq "YZ2"){
	$dir_perl="$Bin/bin";
}

#------------------- programe info ------------------------------------

my $dir_circRNA_Expression="$ProgramDirectory/circRNA_Expression";
my $file_expression="$ProgramDirectory/circRNA_Find_circ/circRNA.exp";
my $file_circRNA_info="$ProgramDirectory/circRNA_Find_circ/circRNA.info";


#=====================================================================
#                     Main
#=====================================================================

my $tmp_command;
$tmp_command.="cd $dir_circRNA_Expression && perl $dir_perl/type_stat.pl $file_circRNA_info $file_expression $dir_circRNA_Expression\n";
$tmp_command.="cd $dir_circRNA_Expression && Rscript $dir_perl/chromosome.R $dir_circRNA_Expression/CHR.df.txt $chromosome\n";
$tmp_command.="Rscript $dir_perl/Length.R $dir_circRNA_Expression/length.df.txt $dir_circRNA_Expression/circRNA\n";
$tmp_command.="Rscript $dir_perl/type_stat.R $dir_circRNA_Expression/type.df.txt $dir_circRNA_Expression\n";
$tmp_command.="cd $dir_circRNA_Expression && rm Rplots.pdf\n";

&OutDir("$dir_circRNA_Expression/SH");
open R,">$dir_circRNA_Expression/SH/$Project_ID.tmp_circRNAPlot.sh";
print R "$tmp_command\n";
close R;

my $command="sh $dir_circRNA_Expression/SH/$Project_ID.tmp_circRNAPlot.sh\n";
&PRINT_COMMAND($command,"$dir_circRNA_Expression/","$Project_ID.circRNAPlot");


sub PRINT_COMMAND{
	#($command_unmap,"$dir_circRNA_Bowtie/SH","$Project_ID.unmap");
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	my $run= "Quick_Qsub.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -name $name > $dir_out/LOG/$name.log\n\n";
	# print "$run";
	#`$run`;
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir $out_dir";
	unless(-e $out_dir){system(`$sys`)};
}
