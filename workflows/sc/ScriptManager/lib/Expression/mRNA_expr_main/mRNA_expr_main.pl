#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;

my $BEGIN_TIME=time();

my ($gtf,$anno,$group,$fpkm,$s);
my ($expression,$boxplot,$density,$correlation,$PCA);
my ($item_id,$out_dir,$command_file,$log,$node);

&getopt;
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

my %samples;
my @samples;
foreach my $argv (@ARGV){
	my ($sample,$bam)=split /:/,$argv;
	$samples{$sample}=abs_path($bam);
	push @samples,$sample;
}

if($expression){
	INFO("expression begins.");
	mkdir "$out_dir/htseq_result" unless (-d "$out_dir/htseq_result");
	my @commands;
	my %result;
	foreach my $sample (@samples){
		my $sortbam=$samples{$sample};
		$sortbam=~s/\.bam$/\.sorted\.bam/;
		my $command="$PATH_IN_ENV->{'samtools'} sort -n $samples{$sample} > $sortbam && $PATH_IN_ENV->{'htseq-count'} -f bam -r name $sortbam $gtf -s $s > $out_dir/htseq_result/$sample.read_count";
		$result{"$out_dir/htseq_result/$sample.read_count"}=$command;
		push @commands,$command;
	}
	exec_command(\@commands,sh_name=>$item_id.".hitseqCount",node=>$node);

	my $command="perl $SCRIPT_PATH->{'Expression-mRNA_cal_fpkm'} -Annotation $anno -o $out_dir ".join(" ", map { "$out_dir/htseq_result/$_.read_count"} @samples)." && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/Expression.xls -o $out_dir/Expression.xlsx";
	if(check_result_warn(\%result)){
		exec_command($command);
		INFO("expression done.\n\n");
		$fpkm ="$out_dir/fpkm";
	}else{
		ERROR("Then run '$command' to get merged read_count and fpkm of all samples.");
	}
}

if($boxplot) {
	INFO("boxplot begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="Rscript $SCRIPT_PATH->{'Expression-boxplot'} -i $fpkm -o $out_dir/picture";
	exec_command($command);
	INFO("boxplot done.\n\n");
}

if($density) {
	INFO("density begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="Rscript $SCRIPT_PATH->{'Expression-density'} -i $fpkm -o $out_dir/picture";
	exec_command($command);
	INFO("density done.\n\n");
}

if($correlation) {
	INFO("correlation begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="Rscript $SCRIPT_PATH->{'Expression-cor_pearson'} -i $fpkm -o $out_dir/picture";
	exec_command($command);
	INFO("correlation done.\n\n");
}

if($PCA) {
	INFO("PCA begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="Rscript $SCRIPT_PATH->{'Expression-PCA'} $fpkm $group $out_dir/picture";
	exec_command($command);
	INFO("PCA done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO("---------------------------------------------------------------\n");
INFO("\nDone. Total elapsed time : ".(time()-$BEGIN_TIME)."s\n");

################################################
##USAGE
################################################
sub getopt{
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 [-gtf reference.gtf -Annotation Annotation.txt sampleA:sampleA/accepted_hits.bam sampleB:sampleB/accepted_hits.bam ... -expression | -fpkm fpkm -boxplot -density -correlation -PCA -group group.txt] [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt -node node6]");
	$opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id,optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");
	$opt->add_opt("node:s"=>\$node, help_text=>"specify a node to run htseq-count, default not specified node");

	$opt->add_opt("gtf:s"=>\$gtf, group=>"expression", type_tip=>"file",help_text=>"reference.gtf");
	$opt->add_opt("Annotation:s"=>\$anno, group=>"expression", type_tip=>"file",help_text=>"Annotation file");
	$opt->add_opt("expression"=>\$expression, group=>"expression", help_text=>"use this option to run htseq-count and calculate fpkm");
	$opt->add_opt("s:s"=>\$s, default=>"no",  group=>"expression", type_tip=>"str",help_text=>"specify htseq-count strand specific parameter, first strand use 'reverse', second strand use 'yes', no strand specific use 'no'");

	$opt->add_opt("fpkm:s"=>\$fpkm, group=>["boxplot","density","correlation","PCA"], type_tip=>"file",help_text=>"fpkm file");
	$opt->add_opt("boxplot"=>\$boxplot, group=>"boxplot", help_text=>"use this option to plot boxplot of fpkm");
	$opt->add_opt("density"=>\$density, group=>"density", help_text=>"use this option to plot density of fpkm");
	$opt->add_opt("correlation"=>\$correlation, group=>"correlation", help_text=>"use this option to plot correlation of fpkm");
	$opt->add_opt("PCA"=>\$PCA, group=>"PCA", help_text=>"use this option to plot PCA of fpkm");
	$opt->add_opt("group:s"=>\$group, group=>"PCA", type_tip=>"file", help_text=>"group.txt");
	
	$opt->set_argv(name =>"bam file",help_text=>"bam file of samples, separated by space");
	$opt->add_depend("expression"=>["bam file", "gtf", "Annotation"]);
	$opt->add_depend_alt(["boxplot", "density", "correlation", "PCA"]=>["expression", "fpkm"]);
	$opt->add_depend("PCA" => "group");
	$opt->accept_opt();
}
