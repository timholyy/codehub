#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;
my $BEGIN_TIME=time();

my ($bed,$gtf);
my ($geneBodyCoverage,$readDistribution,$saturation,$mapStat,$mappedReadsDepth);
my ($out_dir,$item_id,$log,$command_file,$node);
&getopt;
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

my $samtools = $PATH_IN_ENV->{"samtools"};

my %samples;
my @samples;
foreach my $argv (@ARGV){
	my ($sample,$bam)=split /:/,$argv;
	$samples{$sample}=abs_path($bam);
	push @samples,$sample;
}

if($geneBodyCoverage){
	INFO("geneBody coverage begins.");
	mkdir "$out_dir/geneBody_coverage" unless (-d "$out_dir/geneBody_coverage");
	my @commands;
	my $no_index;
	foreach my $sample (@samples){
		my $command;
		unless (-f "$samples{$sample}.bai"){
			$no_index.=" $samples{$sample}.bai";
			$command="$samtools index $samples{$sample} && ";
		}
		$command .="$PATH_IN_ENV->{'geneBody_coverage.py'} -r $bed -i $samples{$sample} -o $out_dir/geneBody_coverage/$sample && cp $out_dir/geneBody_coverage/$sample.geneBodyCoverage.r $out_dir/geneBody_coverage/$sample.geneBodyCoverage.png.r && sed -i 's/pdf/png/g' $out_dir/geneBody_coverage/$sample.geneBodyCoverage.png.r && Rscript $out_dir/geneBody_coverage/$sample.geneBodyCoverage.png.r";
		push @commands,$command;
	}
	INFO("Cannot find $no_index, samtools index will run first for geneBody coverage.") if $no_index;
	exec_command(\@commands,sh_name=>$item_id.".coverage",node=>$node);
	INFO("geneBody coverage done.\n\n");
}

if($readDistribution) {
	INFO("readDistribution begins");
        mkdir $out_dir."/read_distribution" unless(-d $out_dir."/read_distribution");
	my @commands;
        foreach my$sample(@samples){
                my $command="$PATH_IN_ENV->{'read_distribution.py'} -r $bed -i $samples{$sample} > $out_dir/read_distribution/$sample.read_distribution && Rscript $SCRIPT_PATH->{'MapQC-ReadDistributionPlot'} $out_dir/read_distribution/$sample.read_distribution";
		push @commands,$command;
        }
	exec_command(\@commands,sh_name=>$item_id.".readdistribution",node=>$node);
        INFO("readDistribution done.\n\n");
}

if($saturation) {
	INFO("Saturation begins.");
        mkdir $out_dir."/RPKM_saturation" unless(-d $out_dir."/RPKM_saturation");
	my @commands;
        foreach my$sample(@samples){
                my $command="$PATH_IN_ENV->{'RPKM_saturation.py'} -r $bed -d '1+-,1-+,2++,2--' -i $samples{$sample} -o $out_dir/RPKM_saturation/$sample && cp $out_dir/RPKM_saturation/$sample.saturation.r $out_dir/RPKM_saturation/$sample.saturation.png.r && sed -i 's/pdf/png/g' $out_dir/RPKM_saturation/$sample.saturation.png.r && Rscript $out_dir/RPKM_saturation/$sample.saturation.png.r";
		push @commands,$command;
        }
	exec_command(\@commands,sh_name=>$item_id.".saturation",node=>$node);
	INFO("Saturation done.\n\n");
}

if($mapStat) {
        INFO("mapStat begins.");
        mkdir $out_dir."/map_stat" unless(-d $out_dir."/map_stat");
        my @commands;
	my %result;
        foreach my$sample(@samples){
                my $command="perl $SCRIPT_PATH->{'MapQC-tophat_map_stat'} -sam $samples{$sample} -gtf $gtf -o $out_dir/map_stat/$sample.map_stat -sample $sample";
		$result{"$out_dir/map_stat/$sample.map_stat"}=$command;
                push @commands,$command;
        }
        exec_command(\@commands,sh_name=>$item_id.".mapStat",node=>$node);

	my $command="cat ".join(" ", map { "$out_dir/map_stat/$_.map_stat"} @samples)." | awk '{if(count==0){print;count++}else if(!/Total_Mapped/){print }}' > $out_dir/map_stat/map_stat.txt";
	if(check_result(\%result)){
                exec_command($command);
                INFO("mapStat done.\n\n");
        }else{
                WARN("Then use '$command' to get merged mapStat.");
        }
}

if($mappedReadsDepth) {
        INFO("mappedReadsDepth begins.");
        mkdir $out_dir."/mappedReadsDepth" unless(-d $out_dir."/mappedReadsDepth");
        my @commands;
        foreach my$sample(@samples){                
		my $command="perl $SCRIPT_PATH->{'MapQC-mappedReadsDepthOnChr'} -sam $samples{$sample} -o $out_dir/mappedReadsDepth -sample $sample";
                push @commands,$command;
        }
        exec_command(\@commands,sh_name=>$item_id.".mappedReadsDepth",node=>$node);
        INFO("mappedReadsDepth done.\n\n");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO( "---------------------------------------------------------------\n");
INFO("\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n");

################################################
##USAGE
################################################
sub getopt{
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 sampleA:sampleA/accepted_hits.bam sampleB:sampleB/accepted_hits.bam ... [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt -node node6] [-bed GTF.bed -geneBodyCoverage -readDistribution -saturation | -gtf reference.gtf -mapStat | -mappedReadsDepth ]");
	$opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
	$opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id, optional, default submit time");
	$opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");
	$opt->add_opt("node:s"=>\$node, help_text=>"specify a node to run submodules,note that all qsub script will be submited to the specified node, default not specified node");

	$opt->add_opt("bed:s"=>\$bed, type_tip=>"file",help_text=>"GTF.bed", group =>["geneBodyCoverage","readDistribution","saturation"]);
	$opt->add_opt("gtf:s"=>\$gtf, type_tip=>"file",help_text=>"reference.gtf", group=>"mapStat");
	$opt->add_opt("geneBodyCoverage"=>\$geneBodyCoverage, help_text=>"use this option to plot gene body coverage curve",group => "geneBodyCoverage");
	$opt->add_opt("readDistribution"=>\$readDistribution, help_text=>"use this option to plot read distribution",group => "readDistribution");
	$opt->add_opt("saturation"=>\$saturation, help_text=>"use this option to plot RPKM saturation",group =>"saturation");
	$opt->add_opt("mapStat"=>\$mapStat, help_text=>"use this option to summarize mapped reads", group=>"mapStat");
	$opt->add_opt("mappedReadsDepth"=>\$mappedReadsDepth, help_text=>"use this option to plot mapped reads depth on chromosome", group=>"mappedReadsDepth");

	$opt->set_argv(name =>"bam file", min_limit=>1, help_text=>"bam file of samples, separated by space");
	$opt->add_depend(["geneBodyCoverage", "readDistribution","saturation"] => "bed");
	$opt->add_depend("mapStat" => "gtf");
	$opt->accept_opt();
}
