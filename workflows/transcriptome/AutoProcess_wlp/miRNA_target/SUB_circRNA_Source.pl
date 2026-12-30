#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;
use ScriptManager;

my ($dir_circRNA_mRNA,$file_list_file,$info,$linux_sys,$Project_ID,$annotation,$short);
GetOptions(
                "OD=s"=>\$dir_circRNA_mRNA,
                "LS=s"=>\$file_list_file,
                "I=s"=>\$info,
                "ANN=s"=>\$annotation,
                "SHORT=s"=>\$short,
				
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys,

            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <circRNA_mRNA> -LS <list_file> -I <circRNA.info> -ANN <annotation.xls>
		<-OD> out directory \for circRNA_mRNA
		<-LS> contrasts file,contain: name and file of gene list
		<-I> circRNA.info
		<-ANN> annotation.xls
		<-SHORT> short name, i.e. hsa, or plant

		<-P> Project_ID,default: test
		<-IP> 240,YZ1 or YZ2,default: YZ1

USAGE

die $usage unless($dir_circRNA_mRNA and $file_list_file and $info and $annotation and $short);

$linux_sys=$linux_sys||"YZ1";
$Project_ID=$Project_ID||"Test";

#------------------- circRNA perl script ------------------------------------
my ($perl_list,$perl_Gene_enrichment);
if($linux_sys eq "YZ1"){
	$perl_list="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/circRNA_source.list.pl";
	$perl_Gene_enrichment="/YZGROUP/personalbio/transcriptome/work/shenl/bin/tools/Enrichment/Gene_enrichment.pl";
}
if($linux_sys eq "240"){
	$perl_list="/home/R05/bin/miRNA/201901/script/circRNA_source.list.pl";
	$perl_Gene_enrichment="/home/R01/bin/New_pipeline/New_pipeline/Enrichment/Gene_enrichment.pl";
}
if($linux_sys eq "YZ2"){
	$perl_list="$Bin/circRNA_source.list.pl";
	$perl_Gene_enrichment=$SCRIPT_PATH->{'Enrichment-Gene_enrichment'};
}

#=====================================================================
#                     Main
#=====================================================================
#------------------- DESeq ------------------------------------
&OutDir($dir_circRNA_mRNA);
&OutDir("$dir_circRNA_mRNA/gene");
&OutDir("$dir_circRNA_mRNA/Enrichment");
&OutDir("$dir_circRNA_mRNA/SH");

my $tmp_command;
$tmp_command.="perl $perl_list -OD $dir_circRNA_mRNA -FL $file_list_file -CI $info\n";

my $name_list=&NAME_LIST($file_list_file);
my %name_list=%{$name_list};
foreach my $name (keys %name_list) {
	$tmp_command.="perl $perl_Gene_enrichment -o $dir_circRNA_mRNA/Enrichment/$name -Annotation $annotation -l $dir_circRNA_mRNA/gene/$name -org $short && sed \"1iGene ID\" $dir_circRNA_mRNA/gene/$name > $dir_circRNA_mRNA/gene/$name.id &&  perl  \$SCRIPTMANAGER_LIB/Annotation/add_Annotation/add_Annotation.pl -i $dir_circRNA_mRNA/gene/$name.id -a $annotation -o $dir_circRNA_mRNA/Enrichment/$name/gene.xls\n";
	
}

open R,">$dir_circRNA_mRNA/SH/$Project_ID.tmp_source.sh";
print R $tmp_command;
close R;

open R,">$dir_circRNA_mRNA/SH/$Project_ID.source.sh";
print R "sh $dir_circRNA_mRNA/SH/$Project_ID.tmp_source.sh";
close R;

my $command="sh $dir_circRNA_mRNA/SH/$Project_ID.tmp_source.sh\n";
#&PRINT_COMMAND($command,"$dir_circRNA_mRNA/","$Project_ID.source");

#------------------- sub Function ------------------------------------
sub NAME_LIST{
	my $file=$_[0];

	my %name_list;
	open F,"$file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($name,$file_list)=split(/\t/,$_);
		$name_list{$name}=$file_list;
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

