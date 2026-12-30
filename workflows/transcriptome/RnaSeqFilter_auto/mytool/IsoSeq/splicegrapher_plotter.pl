#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);

require "/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/T01/bin/tools/PsnPipline/TaskRunner/task.pm";

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($ref,$pb_gtf,$dOut,$model,$ref_model,$AS_list);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"AS_model:s"=>\$model,
				"AS_list:s"=>\$AS_list,
				"ref:s"=>\$ref,
				"pb_gtf:s"=>\$pb_gtf,
				) or &USAGE;
&USAGE unless ($ref and $pb_gtf and $dOut and $model);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$ref=abs_path($ref);
$pb_gtf=abs_path($pb_gtf);
$model=abs_path($model);
mkdir $dOut unless -d $dOut;
$dOut=abs_path($dOut);
mkdir $dOut."/Picture" unless -d $dOut."/Picture";
mkdir $dOut."/cfg" unless -d $dOut."/cfg";

my %list;
if (defined $AS_list) {
	open IN,$AS_list;
	while (<IN>) {
		chomp $_;
		$list{$_}=1;
	}
}


mkdir $dOut."/splice_ref" unless(-d  $dOut."/splice_ref");

open GTF,$ref or die $!;
my $old='';

while (<GTF>) {
	next if($_=~/^#/);
	my ($gene_id)=$_=~/gene_id \"([^;]+)\"/;
	$gene_id=uc($gene_id);
	next unless(defined $gene_id);
	if (defined $AS_list) {
		next if ! exists $list{$gene_id};
	}
	if ($gene_id ne $old) {
		open TMP,">$dOut/splice_ref/$gene_id.gtf";
	}
	print TMP $_;
	$old=$gene_id;
}
close GTF;

open NOV,$pb_gtf or die $!;

while (<NOV>) {
	my ($gene_id)=$_=~/gene_id \"([^;]+)\"/;
	$gene_id=uc($gene_id);
	next if $gene_id!~/^NOVELGENE_/;
	if (defined $AS_list) {
		next if ! exists $list{$gene_id} ;
	}
	if ($gene_id ne $old) {
		open TMP,">$dOut/splice_ref/$gene_id.gtf";
	}
	print TMP $_;
}
close NOV;
close TMP;



open SH,">$dOut/plotter.sh" or die $!;
my @all_gffs=glob("$model/*gff");
foreach my $file (@all_gffs) {
	my ($gene)=$file=~/([^\/]+).gff/;
	next if (defined $AS_list and ! exists $list{$gene});
	open TMP,">".$dOut."/cfg/$gene.cfg" or die $!;
	print TMP &create_plot_cfg_text($gene,"$dOut/Picture/$gene.pdf",$file,"$dOut/splice_ref/$gene.gtf");
	close TMP;

	print SH "plotter.py $dOut/cfg/$gene.cfg\n";
}
close SH;

task::task_runner("in"=>"$dOut/plotter.sh","cpu"=>5,"exec_model"=>"local","conda"=>"tapis");


sub create_plot_cfg_text{
	my ($gene,$out_pdf,$gff,$gtf)=@_;
	my $text=<<"CFG";
[SinglePlotConfig]
legend        = True
output_file   = $out_pdf
width         = 9.0
height        = 11.0

[GeneModelGraph]
plot_type     = gene
gene_name     = $gene
relative_size = 10.0
source_file   = $gtf
file_format   = gene_model
title_string  = Gene Model for \%gene

[Pbtranscript]
plot_type     = isoforms
relative_size = 10.0
source_file   = $gff
title_string  = isoforms from Pacbio 

[SpliceGrapher]
plot_type     = splice_graph
relative_size = 10.0
source_file   = $gff
title_string  = SpliceGrapher for isoforms

CFG


	return $text;

}




#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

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

sub max{#&max(lists or arry);
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-o        <dir>	output file,xxx format,forced

		-AS_model <dir>	

		-ref      <gtf>	

		-pb_gtf   <gtf>	

		-AS_list   <file>  txt file with gene list from AS_statistics script, 	maybe <GeneWithAs.txt>

		
		-h		help

USAGE
	print $usage;
	exit;
}
