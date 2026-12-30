#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($Metazoa_mature_FA,$expressed_miR_FA,$dir_csv,$short);
my ($linux_sys,$Project_ID);
GetOptions(
                "OD=s"=>\$dir_csv,
                "A=s"=>\$Metazoa_mature_FA,
                "E=s"=>\$expressed_miR_FA,
                "S=s"=>\$short,
				
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys,

            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_csv> -A <Metazoa_mature_FA> -E <expressed_miR_FA> -S <short>
		<-OD> out directory for miRNA corservation
		<-A> Metazoa_mature.FA
		<-E> expressed_miR.FA
		<-S> short, get rid of this species from Metazoa_mature.FA

		<-P> Project_ID,default: test
		<-IP> 240,YZ1 or YZ2,default: YZ1

USAGE

die $usage unless($dir_csv and $Metazoa_mature_FA and $expressed_miR_FA and $short);

$Project_ID=$Project_ID||"Test";

#------------------- circRNA perl script ------------------------------------
my ($dir_smallscript);
if($linux_sys eq "YZ1"){
	$dir_smallscript="";
}
if($linux_sys eq "240"){
	$dir_smallscript="/home/R05/bin/miRNA/201901/script";
}
if($linux_sys eq "YZ2"){
	$dir_smallscript="$Bin";
}
#=====================================================================
#                     Main
#=====================================================================
#------------------- DESeq ------------------------------------
&OutDir($dir_csv);
&OutDir("$dir_csv/SH");

my $tmp_command;
$tmp_command.="perl $dir_smallscript/sRNA_add_length.pl $Metazoa_mature_FA $dir_csv/db.fa $short\n\n";
$tmp_command.="perl $dir_smallscript/sRNA_add_length.pl $expressed_miR_FA $dir_csv/query.fa\n\n";
$tmp_command.="makeblastdb -in $dir_csv/db.fa -dbtype nucl\n\n";
$tmp_command.="blastn -query $dir_csv/query.fa -db $dir_csv/db.fa -word_size 4 -outfmt 6  -num_threads 10 -out $dir_csv/blast_outn -evalue 0.001\n\n";
$tmp_command.="perl $dir_smallscript/Conservation.pl $dir_csv/blast_outn $dir_csv/\n\n";

open R,">$dir_csv/SH/$Project_ID.tmp_conversation.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_csv/SH/$Project_ID.conversation.sh";
print R "sh $dir_csv/SH/$Project_ID.tmp_conversation.sh";
close R;

#------------------- sub Function ------------------------------------
sub NAME_LIST{
	my $file=$_[0];

	my %name_list;
	open F,"$file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($name)=(split(/\t/,$_))[0];
		$name_list{$name}=1;
	}
	close F;
	return(\%name_list);
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system($sys)};
}
sub PRINT_COMMAND{
	#($command_unmap,"$dir_circRNA_Bowtie/SH","$Project_ID.unmap");
	my ($command,$dir_out,$name)=@_;
	&OutDir("$dir_out/LOG");
	&OutDir("$dir_out/SH");
	
	open F,">$dir_out/SH/$name.sh";
	print F "$command";
	close F;
	my $run= "Quick_Qsub.pl -i $dir_out/SH/$name.sh -o $dir_out/LOG/$name.o -name $name > $dir_out/LOG/$name.log\n\n";
	print "$run";
	#`$run`;
}


=cut


# miRNA family analysis
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_miR_family_analyse.pl /home/R05/bin/miRNA/Animal//04_miRBase/expressed_pre /home/R05/Database/miRBase22/miFam.dat /home/R05/bin/miRNA/Animal//10_bias_family/family/family.txt

# miRNA conservation analysis
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_add_length.pl /home/R05/Database/miRBase22/Metazoa/Metazoa_mature.fa > /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_add_length.pl /home/R05/bin/miRNA/Animal//04_miRBase/expressed_miR.fa > /home/R05/bin/miRNA/Animal//10_bias_family/conservation/query.fa
makeblastdb -in /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa -dbtype nucl
 blastn -query /home/R05/bin/miRNA/Animal//10_bias_family/conservation/query.fa -db /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa -word_size 4 -outfmt 6 -max_target_seqs 10 -num_threads 10 -out /home/R05/bin/miRNA/Animal//10_bias_family/conservation/blast_outn -evalue 0.001
perl /home/R05/bin/miRNA/sRNA/smallRNA/Conservation.pl /home/R05/bin/miRNA/Animal//10_bias_family/conservation/blast_outn /home/R05/bin/miRNA/Animal//10_bias_family/conservation/
