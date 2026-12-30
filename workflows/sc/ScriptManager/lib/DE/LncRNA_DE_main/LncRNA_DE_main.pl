#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;
use PerlPackage::Run_DESeq::Run_DESeq;
my $BEGIN_TIME=time();

my ($read_count,$group,$contrast,$fpkm,$lnc,$log2FC,$Pval);
my ($DESeq,$V_MA,$heatmap,$venn);
my ($item_id,$out_dir,$command_file,$log);
&getopt;
my @DE_result=@ARGV if @ARGV;

mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

if($DESeq){
	INFO("DESeq begins.");
	@DE_result=run_DESeq($read_count,$group,$out_dir,$contrast,$log);
	my $command="perl $SCRIPT_PATH->{'DE-abstract_DE_lncRNA'} -lnc $lnc -o $out_dir/DESeq ".join(" ",@DE_result);
	exec_command($command);

	@DE_result=map { s/DESeq.DE_results/lncRNA.DE_results/;$_ } @DE_result;
	my @commands;
	map { my ($pair)=$_=~/\w+\.(\S+_vs_\S+).lncRNA.DE_results/;
		push @commands,"perl $SCRIPT_PATH->{'Tools-write_excel'} -i $_ -o $out_dir/DESeq/$pair.lncRNA.DE_results.xlsx -deseq"} @DE_result;
	exec_command(\@commands);

        $command="perl $SCRIPT_PATH->{'DE-DEG_stat'} -o $out_dir/DEG_stat.txt -log2FC $log2FC -Pval $Pval ".join(" ",@DE_result);
        exec_command($command);
        INFO("DESeq done.\n\n");
}

if($V_MA){
	INFO("heatmap begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
	unless(-f "$out_dir/picture/files"){
		open FILES,">$out_dir/picture/files";
		map {my ($contrast)=$_=~/transcript_count\.(\S+_vs_\S+)\.\w+\.DE_results/;
			print FILES $contrast."\t".$_,"\n"} @DE_result;
		close FILES;
	}
	my $command ="Rscript $SCRIPT_PATH->{'DE-volcano_MA'} $out_dir/picture/files $out_dir/picture $Pval ".(2**$log2FC);
	exec_command($command);
	INFO("heatmap done.\n\n");
}

if($heatmap) {
	INFO("heatmap begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="cat @DE_result | awk '{if((\$6 > $log2FC || \$6 < -$log2FC )&& \$7 < $Pval ){print \$1}}' | sort | uniq > $out_dir/picture/list && Rscript $SCRIPT_PATH->{'DE-heatmap'} -l $out_dir/picture/list -i $fpkm -s $group -o $out_dir/picture";
	exec_command($command);
	INFO("heatmap done.\n\n");
}

if($venn) {
	INFO("venn begins.");
	mkdir "$out_dir/picture" unless ( -d "$out_dir/picture");
        my $command ="perl $SCRIPT_PATH->{'DE-diff_gene_venn'} @DE_result -o $out_dir/picture -log2FC $log2FC -Pval $Pval";
	exec_command($command);
	INFO("venn done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO("Done. Total elapsed time : ".(time()-$BEGIN_TIME)."s\n");

################################################
##USAGE
################################################
sub getopt{
        my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 [-read_count read_count -group group.txt -contrast contrast.txt -lnc lncRNA.gtf -DESeq | -fpkm fpkm -heatmap | -venn | transcript_count.A_vs_B.lncRNA.DE_results transcript_count.B_vs_C.lncRNA.DE_results] [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt -log2FC 1 -Pval 0.05]");
        $opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id,optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");
	$opt->add_opt("log2FC:f"=>\$log2FC, default=>"1", type_tip=>"float",help_text=>"threthold of log2foldchange, postive number");
	$opt->add_opt("Pval:f"=>\$Pval, default=>"0.05", type_tip=>"float",help_text=>"threthold of pvalue");

        $opt->add_opt("DESeq"=>\$DESeq, group => "DESeq", help_text=>"use this option to run DESeq");
        $opt->add_opt("read_count:s"=>\$read_count, group => "DESeq", type_tip=>"file", help_text=>"read_count file");
        $opt->add_opt("group:s"=>\$group, group => ["DESeq", "V_MA", "heatmap"], type_tip=>"file", help_text=>"group file");
        $opt->add_opt("contrast:s"=>\$contrast, group => "DESeq", type_tip=>"file", help_text=>"contrast file, if not given, all groups will be used");
	$opt->add_opt("lnc:s"=>\$lnc, group => "DESeq", type_tip=>"file", help_text=>"lncRNA.gtf");

	$opt->add_opt("V_MA"=>\$V_MA, group => "V_MA", help_text=>"use this option to plot volcano and MA picture");
        $opt->add_opt("heatmap"=>\$heatmap, group => "heatmap", help_text=>"use this option to plot heatmap");
        $opt->add_opt("fpkm:s"=>\$fpkm, group => "heatmap", type_tip=>"file", help_text=>"fpkm file");

        $opt->add_opt("venn"=>\$venn, group => "venn", help_text=>"use this option to plot venn");

        $opt->set_argv(name =>"DESeq result",help_text=>"DESeq result files, separated by space");
        $opt->add_depend("DESeq"=>["read_count", "group", "lnc"]);
        $opt->add_depend_alt(["heatmap", "venn", "V_MA"]=>["DESeq", "DESeq result"]);
        $opt->add_depend("heatmap"=>["fpkm", "group"]);
	$opt->add_depend("V_MA"=>"group");
        $opt->accept_opt();
}
