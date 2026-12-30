#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;
my $BEGIN_TIME=time();

my ($gtf,$dna);
my ($find_potential,$potential_fa,$potential_gtf);
my ($cpc,$cpc_result);
my ($CNCI,$CNCI_result);
my ($pfam,$pfam_result);
my ($obtain_novel);
my ($out_dir,$item_id,$command_file,$log,$node);
&getopt;

mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

if($find_potential){
	INFO("find potential lncRNA begins.");
	my $command ="perl $SCRIPT_PATH->{'LncRNA-find_potential_lncRNA'} -gtf $gtf -dna $dna -o $out_dir ".join(" ",@ARGV);
	exec_command($command,sh_name=>$item_id.".potential_lncRNA",node=>$node);
	INFO("find potential lncRNA done.\n\n");
	$potential_fa="$out_dir/potential_lncRNA.fasta";
	$potential_gtf="$out_dir/potential_lncRNA.gtf";
}

if($cpc or $CNCI or $pfam) {
	INFO("coding potential prediction begins");
        mkdir $out_dir."/cpc" if($cpc && !-d $out_dir."/cpc");
        my @commands;
	push @commands,"$PATH_IN_ENV->{'cpc_sh'} $potential_fa $out_dir/cpc/cpc.txt $out_dir/cpc && sed -i '1 i\\Transcript ID\\tLength\\tIndex\\tScore' $out_dir/cpc/cpc.txt && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/cpc/cpc.txt -o $out_dir/cpc/cpc.xlsx -desc cpc" if $cpc;
	push @commands,"perl $SCRIPT_PATH->{'LncRNA-run_CNCI'} -i $potential_fa -o $out_dir/CNCI && sed -i '1 i\\Transcript ID\\tIndex\\tScore\\tStart\\tEnd\\tLength' $out_dir/CNCI/CNCI.txt && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/CNCI/CNCI.txt -o $out_dir/CNCI/CNCI.xlsx -desc CNCI" if $CNCI;
	push @commands,"perl $SCRIPT_PATH->{'LncRNA-prepare_pfam_orf'} -i $potential_fa -o $out_dir/pfam && perl $PATH_IN_ENV->{'pfam_scan'} -fasta $out_dir/pfam/orf.result -dir $PATH_IN_ENV->{'PfamScan_data_dir'} -outfile $out_dir/pfam/pfam.txt && grep -v \"^#\" $out_dir/pfam/pfam.txt | grep -v \"^\$\" | sed 's/[ ][ ]*/\\t/g' | sed '1 i\\seq id\\talignment start\\talignment end\\tenvelope start\\tenvelope end\\thmm acc\\thmm name\\ttype\\thmm start\\thmm end\\thmm length\\tbit score\\tE-value\\tsignificance\\tclan' > $out_dir/pfam/pfam.c.txt && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/pfam/pfam.c.txt -o $out_dir/pfam/pfam.xlsx -desc pfam" if $pfam;
	exec_command(\@commands,sh_name=>$item_id.".codingpotential",node=>$node);
        INFO("coding potential prediction done.\n\n");
	$cpc_result="$out_dir/cpc/cpc.txt" if $cpc;
	$CNCI_result="$out_dir/CNCI/CNCI.txt" if $CNCI;
	$pfam_result="$out_dir/pfam/pfam.txt" if $pfam;
}

if($obtain_novel) {
        INFO("obtain novel lncRNA begins.");
	my $command="perl $SCRIPT_PATH->{'LncRNA-obtain_novel_lncRNA_by_codingpotential'} -cnci $CNCI_result -cpc $cpc_result -pfam $pfam_result -o $out_dir -gtf $potential_gtf && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/coding_potential.summary.txt -o $out_dir/coding_potential.summary.xlsx";
        exec_command($command);
        INFO("obtain novel lncRNA done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO( "---------------------------------------------------------------\n");
INFO("Done. Total elapsed time : ",time()-$BEGIN_TIME,"s\n");

################################################
##USAGE
################################################
sub getopt{
        my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt] [ sampleA.gtf:07_Structure/Transcript/sampleA.gtf sampleB.gtf:07_Structure/Transcript/sampleB.gtf ... -dna reference.fa -gtf reference.gtf -find_potential | -potential_fa potential_lncRNA.fasta -cpc -CNCI -pfam | -cpc_result cpc.txt -CNCI_result CNCI.txt -pfam_result pfam.txt -potential_gtf potential_lncRNA.gtf -obtain_novel -node node6]");
        $opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
        $opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id, optional, default submit time");
        $opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");
	$opt->add_opt("node:s"=>\$node, help_text=>"specify a node to run find_potential or cpc or CNCI or pfam,note that all qsub script will be submited to the specified node, default not specified node");

        $opt->add_opt("gtf:s"=>\$gtf, group=>"find_potential", type_tip=>"file",help_text=>"reference.gtf");
        $opt->add_opt("dna:s"=>\$dna, group=>"find_potential", type_tip=>"file",help_text=>"reference.fa");
        $opt->add_opt("find_potential"=>\$find_potential, group=>"find_potential", help_text=>"use this option to find potential lncRNA");

        $opt->add_opt("potential_fa:s"=>\$potential_fa, group=>["cpc","CNCI","pfam"], type_tip=>"file",help_text=>"potential_lncRNA.fasta");
        $opt->add_opt("cpc"=>\$cpc, group=>"cpc", help_text=>"use this option to run cpc");
        $opt->add_opt("CNCI"=>\$CNCI, group=>"CNCI", help_text=>"use this option to run CNCI");
        $opt->add_opt("pfam"=>\$pfam, group=>"pfam", help_text=>"use this option to run pfam");

        $opt->add_opt("cpc_result:s"=>\$cpc_result, group=>"obtain_novel", type_tip=>"file", help_text=>"cpc.txt");
        $opt->add_opt("CNCI_result:s"=>\$CNCI_result, group=>"obtain_novel", type_tip=>"file", help_text=>"CNCI.txt");
	$opt->add_opt("pfam_result:s"=>\$pfam_result, group=>"obtain_novel", type_tip=>"file", help_text=>"pfam.txt");
	$opt->add_opt("potential_gtf:s"=>\$potential_gtf, group=>"obtain_novel", type_tip=>"file",help_text=>"potential_lncRNA.gtf");
	$opt->add_opt("obtain_novel"=>\$obtain_novel, group=>"obtain_novel", help_text=>"use this option to obtain novel lncRNA from coding potential result");

        $opt->set_argv(name =>"sample gtf",help_text=>"gtf file of samples from stringtie, separated by space");
        $opt->add_depend("find_potential"=>["sample gtf", "gtf", "dna"]);
	$opt->add_depend_alt(["cpc","CNCI","pfam"]=>["find_potential", "potential_fa"]);
        $opt->add_depend("obtain_novel"=>[["cpc","cpc_result"], ["CNCI","CNCI_result"], ["pfam","pfam_result"]]);
        $opt->add_depend("obtain_novel" => "potential_gtf");
        $opt->accept_opt();
}
