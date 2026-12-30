#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;

my $BEGIN_TIME=time();

my ($lnc,$ref,$target_cis_result);
my ($target_cis,$find_DE_lncRNA_target);
my ($item_id,$out_dir,$log,$command_file);
&getopt;
my @DE_result=@ARGV if @ARGV;

mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

if($target_cis){
	INFO("find lncRNA cis target begins.");
        my $command="perl $SCRIPT_PATH->{'LncRNA-find_neighborgene'} -lnc $lnc -i $ref -o $out_dir/target_cis.xls && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/target_cis.xls -o $out_dir/target_cis.xlsx";
        exec_command($command);
	$target_cis_result="$out_dir/target_cis.xls";
        INFO("find lncRNA cis target done.\n\n");
}

if($find_DE_lncRNA_target){
        INFO("find_DE_lncRNA_target begins.");
        my $command="perl $SCRIPT_PATH->{'LncRNA-find_DE_lncRNA_targetgene'} -i $target_cis_result -g $lnc -o $out_dir/DE_lncRNA_target_id @DE_result";
        exec_command($command);
        INFO("find lncRNA cis target done.\n\n");
}

################################################
## USAGE
################################################
sub getopt{
        my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 [-lnc lncRNA.gtf -ref reference.gtf -target_cis | -target_cis_result target_cis.xls -find_DE_lncRNA_target transcript_count.A_vs_B.lncRNA.DE_results transcript_count.B_vs_C.lncRNA.DE_results] [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt]");
        $opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id,optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");

        $opt->add_opt("target_cis"=>\$target_cis, group => "target_cis", help_text=>"use this option to find cis-target gene of lncRNA");
        $opt->add_opt("lnc:s"=>\$lnc, group => ["find_DE_lncRNA_target","target_cis"], type_tip=>"file", help_text=>"lncRNA.gtf");
        $opt->add_opt("ref:s"=>\$ref, group => "target_cis", type_tip=>"file", help_text=>"reference.gtf");

        $opt->add_opt("find_DE_lncRNA_target"=>\$find_DE_lncRNA_target, group => "find_DE_lncRNA_target", help_text=>"use this option to plot find DE lncRNA target gene");
	$opt->add_opt("target_cis_result:s"=>\$target_cis_result, group => "find_DE_lncRNA_target", type_tip=>"file", help_text=>"target_cis.xls");

        $opt->set_argv(name =>"DESeq result",help_text=>"DESeq result files, separated by space");
        $opt->add_depend("target_cis"=>["lnc", "ref"]);
        $opt->add_depend_alt(["find_DE_lncRNA_target"]=>["target_cis", "target_cis_result"]);
        $opt->add_depend("find_DE_lncRNA_target"=>["lnc","DESeq result"]);
        $opt->accept_opt();
}
