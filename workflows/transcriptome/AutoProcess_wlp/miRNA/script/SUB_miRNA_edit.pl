#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($dir_config,$miRBase_mrd,$dir_edit);
my ($linux_sys,$Project_ID);
GetOptions(
                "OD=s"=>\$dir_edit,
                "CD=s"=>\$dir_config,
                "MRD=s"=>\$miRBase_mrd,
				
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys,

            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_edit> -CD <dir_config> -MRD <miRBase.mrd>
		<-OD> out directory for miRNA edit
		<-CD> directory for config
		<-MRD> file:miRBase.mrd

		<-P> Project_ID,default: test
		<-IP> 240,YZ1 or YZ2,default: YZ1

USAGE

die $usage unless($dir_edit and $dir_config and $miRBase_mrd and $linux_sys);

$Project_ID=$Project_ID||"Test";

#------------------- circRNA perl script ------------------------------------
my ($dir_smallscript);
if($linux_sys eq "YZ2"){
	$dir_smallscript="/PERSONALBIO/work/transcriptome/t00/software/pipline/AutoProcess_wlp/miRNA/script";
}
if($linux_sys eq "240"){
	$dir_smallscript="/home/R05/bin/miRNA/201901/script";
}

#=====================================================================
#                     Main
#=====================================================================
#------------------- DESeq ------------------------------------
&OutDir($dir_edit);
&OutDir("$dir_edit/SH");

my $tmp_command;
$tmp_command.="perl $dir_smallscript/sRNA_split_mrd.pl $dir_config/config $miRBase_mrd $dir_edit\n\n";

my $name_list=&NAME_LIST("$dir_config/config");
my %name_list=%{$name_list};

open R,">$dir_config/mrd_files";
open S,">$dir_edit/SH/$Project_ID.editing_summary.sh";
foreach my $name (sort(keys %name_list)) {
	&OutDir("$dir_edit/$name");
	print S "cd $dir_edit/$name && perl $dir_smallscript/sRNA_editing_summary.pl ../$name\_miRBase.mrd $name\_miR_editing.txt\n";
	print R "$name\t$dir_edit/$name/$name\_miR_editing.txt\n";
}
close R;
close S;

$tmp_command.="Quick_Sbatch.pl -i $dir_edit/SH/$Project_ID.editing_summary.sh -o $dir_edit/LOG -p Batch2 -n 2 \n";
$tmp_command.="perl $dir_smallscript/base_edit.pl $dir_config/mrd_files $dir_edit/miRBase.txt\n";

open R,">$dir_edit/SH/$Project_ID.tmp_BaseEdit.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_edit/SH/$Project_ID.BaseEdit.sh";
print R "sh $dir_edit/SH/$Project_ID.tmp_BaseEdit.sh";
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
# base bias analysis
Rscript /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_plot_bias.R /home/R05/bin/miRNA/Animal//04_miRBase/expressed_miR.fa /home/R05/bin/miRNA/Animal//10_bias_family/bias

# miRNA family analysis
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_miR_family_analyse.pl /home/R05/bin/miRNA/Animal//04_miRBase/expressed_pre /home/R05/Database/miRBase22/miFam.dat /home/R05/bin/miRNA/Animal//10_bias_family/family/family.txt

# miRNA conservation analysis
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_add_length.pl /home/R05/Database/miRBase22/Metazoa/Metazoa_mature.fa > /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa
perl /home/R05/bin/miRNA/sRNA/smallRNA/sRNA_add_length.pl /home/R05/bin/miRNA/Animal//04_miRBase/expressed_miR.fa > /home/R05/bin/miRNA/Animal//10_bias_family/conservation/query.fa
makeblastdb -in /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa -dbtype nucl
 blastn -query /home/R05/bin/miRNA/Animal//10_bias_family/conservation/query.fa -db /home/R05/bin/miRNA/Animal//10_bias_family/conservation/db.fa -word_size 4 -outfmt 6 -max_target_seqs 10 -num_threads 10 -out /home/R05/bin/miRNA/Animal//10_bias_family/conservation/blast_outn -evalue 0.001
perl /home/R05/bin/miRNA/sRNA/smallRNA/Conservation.pl /home/R05/bin/miRNA/Animal//10_bias_family/conservation/blast_outn /home/R05/bin/miRNA/Animal//10_bias_family/conservation/
