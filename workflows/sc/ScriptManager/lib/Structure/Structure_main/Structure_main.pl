#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
use PerlPackage::Command_or_log::Command_or_log;
use PerlPackage::optparse::optparse;

my $BEGIN_TIME=time();

my ($gtf,$hrds,$dna,$loci,$track,$combined_gtf,$stats);
my ($Transcript,$UTR,$AS,$AS_cfg,$SNP);
my ($item_id,$out_dir,$log,$command_file,$p,$node);
&getopt;
mkdir $out_dir unless (-d $out_dir);
$out_dir=abs_path($out_dir);
$gtf=abs_path($gtf);
init_all(logfile => \$log, sh_dir => $out_dir."/LOG", command_file => \$command_file);

my %samples;
my @samples;
foreach my $argv (@ARGV){
	my ($sample,$bam)=split /:/,$argv;
	$samples{$sample}=abs_path($bam);
	push @samples,$sample;
}

if($SNP){
	&run_SNP(\%samples,\@samples,$dna,$gtf,$out_dir."/SNP",$item_id);
}

if($AS){
	my %gtf;
	my %tmap;
	if($AS_cfg && -f $AS_cfg){
		open CFG,$AS_cfg or die $!;
                my @lines=<CFG>;
                map{ chomp; my @c=split /\t/;
                        $gtf{$c[0]}=abs_path($c[1]);
                        $tmap{$c[0]}=abs_path($c[2]) } @lines;
                @samples = sort keys %gtf;
                close CFG;
	}else{
		my $samples_gtf_ref=&run_stringtie(\%samples,\@samples,
						$gtf, $out_dir."/Transcript", $item_id);
		my $samples_tmap_ref;
		($samples_tmap_ref, $loci, $track, $combined_gtf, $stats)=&run_gffcmp($samples_gtf_ref, \@samples,
						$gtf, $out_dir."/Transcript");
		%gtf=%{$samples_gtf_ref};
		%tmap=%{$samples_tmap_ref};
	}

	&run_AS(\%gtf, \%tmap, \@samples,
			$gtf, $hrds, $out_dir."/AS", $item_id);
}

if($UTR){
	unless($loci){
		my $samples_gtf_ref=&run_stringtie(\%samples,\@samples,
					$gtf,$out_dir."/Transcript",$item_id);
                (undef,$loci,$track,$combined_gtf,$stats)=&run_gffcmp($samples_gtf_ref,\@samples,
					$gtf,$out_dir."/Transcript");
	}
	&run_UTR($loci,$gtf,$out_dir."/UTR");
}

if($Transcript){
        unless($track and $combined_gtf and $stats){
		my $samples_gtf_ref=&run_stringtie(\%samples, \@samples,
					$gtf, $out_dir."/Transcript", $item_id);
                (undef, $loci, $track, $combined_gtf, $stats)=&run_gffcmp($samples_gtf_ref, \@samples,
					$gtf, $out_dir."/Transcript");
	}
	&run_Transcript($track, $combined_gtf, 
			$stats, $out_dir."/Transcript");
}

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
INFO("Done. Total elapsed time : ".(time()-$BEGIN_TIME)."s\n");
################################################
##USAGE
################################################
sub getopt{
	my $opt=PerlPackage::optparse::optparse->new(usage=>"perl $0 -gtf reference.gtf sampleA:sampleA/accepted_hits.bam sampleB:sampleB/accepted_hits.bam ... [-UTR -loci gffcmp.loci | -Transcript -track gffcmp.tracking -combined_gtf gffcmp.combined.gtf -stats gffcmp.stats | -AS -hrds hrds.txt -AS_cfg AS_cfg | -SNP -dna reference.fa] [-o outputdir -log log.txt -item_id R2017XXXX -command_file commands.txt -p 16 -node node6]");
	$opt->add_opt("log:s"=>\$log, type_tip=>"file",help_text=>"print log to a log file");
	$opt->add_opt("item_id:s"=>\$item_id, default=> GetTime(), type_tip=>"str",context=>"specify item id for pbs job id,optional, default submit time");
	$opt->add_opt("o:s"=>\$out_dir,default=>".", type_tip=>"dir",help_text=>"output directory");
	$opt->add_opt("command_file:s"=>\$command_file, type_tip=>"file",help_text=>"specify a file to print command without any commands executed");
	$opt->add_opt("p:i"=>\$p, help_text=>"specify cpu number to run stringtie",default=>16);
	$opt->add_opt("node:s"=>\$node, help_text=>"specify a node to run submodules,note that all qsub script will be submited to the specified node, default not specified node");

	$opt->add_opt("gtf:s"=>\$gtf, group=>["SNP","Transcript","AS","UTR"], type_tip=>"file",help_text=>"reference.gtf");
	$opt->add_opt("hrds:s"=>\$hrds, group=>"AS", type_tip=>"file",help_text=>"hrds file");
	$opt->add_opt("dna:s"=>\$dna, group=>"SNP", type_tip=>"file",help_text=>"reference.fa");
	$opt->add_opt("loci:s"=>\$loci, group=>"UTR", type_tip=>"file",help_text=>"gffcmp.loci");
	$opt->add_opt("track:s"=>\$track, group=>"Transcript", type_tip=>"file",help_text=>"gffcmp.tracking");
	$opt->add_opt("combined_gtf:s"=>\$combined_gtf, group=>"Transcript", type_tip=>"file",help_text=>"gffcmp.combined.gtf");
	$opt->add_opt("stats:s"=>\$stats, group=>"Transcript", type_tip=>"file",help_text=>"gffcmp.stats");
	$opt->add_opt("Transcript"=>\$Transcript, group=>"Transcript", help_text=>"use this option to stat new transcripts");
	$opt->add_opt("UTR"=>\$UTR, group=>"UTR", help_text=>"use this option to find UTR area");
	$opt->add_opt("AS"=>\$AS, group=>"AS", help_text=>"use this option to find and summarize AS");
	$opt->add_opt("AS_cfg:s"=>\$AS_cfg, group=>"AS", type_tip=>"file",help_text=>"AS config, 3 rows, each for 'sample','sample.gtf path','gffcmp.sample.gtf.tmap path'");
	$opt->add_opt("SNP"=>\$SNP, group=>"SNP", help_text=>"use this option to find and stat SNP");

	$opt->set_argv(name =>"bam file",help_text=>"bam file of samples, separated by space");
	$opt->add_depend(["SNP", "UTR","AS"] => "gtf");
	$opt->add_depend("AS"=> ["hrds",["bam file","AS_cfg"]]);
	$opt->add_depend("SNP"=>["dna", "bam file"]);
	$opt->add_depend_alt("UTR"=>["bam file", "loci"]);
	$opt->add_depend_alt("Transcript" =>["bam file",["track","combined_gtf","stats"]]);
	$opt->accept_opt();
}

################################################
## sub 
################################################
sub run_SNP{
	my %samples=%{$_[0]};
	my @samples=@{$_[1]};
	my $dna=$_[2];
	my $gtf=$_[3];
	my $out_dir=$_[4];
	my $item_id=$_[5];

        INFO("SNP begins.");
        mkdir $out_dir unless (-d $out_dir);
        open LIST,">$out_dir/sample_list";
        map{print LIST $_."\n" } @samples;
        close LIST;
        my $command ="$PATH_IN_ENV->{'samtools'} mpileup -f $dna ".join(" ",map {$samples{$_}} @samples)." | java -jar $PATH_IN_ENV->{'VarScan'} mpileup2cns --p-value 0.01 --min-avg-qual 20 --variants --vcf-sample-list $out_dir/sample_list --output-vcf > $out_dir/variants.vcf";
	exec_command($command,sh_name=>$item_id.".SNP",node=>$node);

	my $result={"$out_dir/variants.vcf"=>$command};
        ERROR("Fail to run SNP!") unless(check_result($result,$item_id.".SNP"));

	$command="perl $SCRIPT_PATH->{'Structure-Vcf_stat'} -gtf $gtf -i $out_dir/variants.vcf -o $out_dir && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/indel.xls -o $out_dir/indel.xlsx -desc INDEL && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/snp.xls -o $out_dir/snp.xlsx -desc SNP && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/result.stat.txt -o $out_dir/result.stat.xlsx";
        exec_command($command);
        INFO("SNP done.\n\n");
}

sub run_stringtie {
	my %samples=%{$_[0]};
	my @samples=@{$_[1]};
	my $gtf=$_[2];
        my $out_dir=$_[3];
        my $item_id=$_[4];

        mkdir $out_dir unless (-d $out_dir);
	my @commands;
	my %result;
	foreach my $sample (@samples){
		if(!-f "$out_dir/$sample.gtf"){
			my $command="$PATH_IN_ENV->{'stringtie'} $samples{$sample} -o $out_dir/$sample.gtf -p $p -G $gtf";
			push @commands,$command;
			$result{"$out_dir/$sample.gtf"}=$command;
		}
	}
	exec_command(\@commands,sh_name=>$item_id.".stringtie",p=>$p,node=>$node) if @commands;

        if(check_result_warn(\%result)){
                INFO("stringtie results are ready for AS,Transcript,UTR!");
		my %gtf;
		map { $gtf{$_}="$out_dir/$_.gtf" } @samples;
		return \%gtf;
        }else{
                ERROR("Fail to prepare stringtie result for AS,Transcript,UTR!");
        }

}

sub run_gffcmp{
	my %gtf=%{$_[0]};
	my @samples=@{$_[1]};
	my $gtf=$_[2];
	my $out_dir=$_[3];

	my $command="$PATH_IN_ENV->{'gffcompare'} -r $gtf -o $out_dir/gffcmp ".join(" ",map {$gtf{$_}} @samples);
	exec_command($command);

        my $result={"$out_dir/gffcmp.loci" =>$command};
        if(check_result($result)){
                INFO("gffcompare results are ready for AS,Transcript,UTR!");
		my %tmap;
		map { $tmap{$_}="$out_dir/gffcmp.$_.gtf.tmap" } @samples;
                return (\%tmap,"$out_dir/gffcmp.loci","$out_dir/gffcmp.tracking","$out_dir/gffcmp.combined.gtf","$out_dir/gffcmp.stats");
        }else{
                ERROR("Fail to prepare gffcompare result for AS,Transcript,UTR!");
        }
}

sub run_AS{
	my %gtf=%{$_[0]};
	my %tmap=%{$_[1]};
	my @samples=@{$_[2]};
	my $ref=$_[3];
	my $hrds=$_[4];
	my $out_dir=$_[5];
	my $item_id=$_[6];
	
	INFO("AS begins.");
        mkdir $out_dir unless (-d $out_dir);
        my @commands;
        my %result;
        for my $sample(@samples){
                if(!-f "$out_dir/$sample.as.nr" or (-f "$out_dir/$sample.as.nr" && -z "$out_dir/$sample.as.nr")){
                        my $command="$PATH_IN_ENV->{'extract-as'} $gtf{$sample} $hrds -r $tmap{$sample} $ref > $out_dir/$sample.raw_as && $PATH_IN_ENV->{'summarize_as.pl'} $gtf{$sample} $out_dir/$sample.raw_as -p $out_dir/$sample && perl $SCRIPT_PATH->{'Structure-add_refgene_id_to_ASprofile_result'} -gtf $gtf{$sample} -AS $out_dir/$sample.as.nr -o $out_dir/$sample.as.txt && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/$sample.as.txt -o $out_dir/$sample.as.xlsx -desc AS";
                        $result{"$out_dir/$sample.as.nr"}=$command;
                        push @commands,$command;
                }
        }
        exec_command(\@commands,sh_name=>$item_id.".AS",node=>$node);

        if(check_result_warn(\%result)){
                my $command="perl $SCRIPT_PATH->{'Structure-stat_ASprofile'} ".join(" ",map { "$out_dir/$_.as.nr"} @samples)." -o $out_dir && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/AS.summary -o $out_dir/AS.summary.xlsx";
                exec_command($command);
                INFO("AS done.\n\n");
        }
}

sub run_UTR{
	my $loci=$_[0];
	my $gtf=$_[1];
	my $out_dir=$_[2];
        
	INFO("UTR begins.");
        mkdir $out_dir unless (-d $out_dir);
        my $command="perl $SCRIPT_PATH->{'Structure-UTR_search'} -loci $loci -gtf $gtf -o $out_dir/UTR_result && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/UTR_result -o $out_dir/UTR_result.xlsx -desc UTR";
        exec_command($command);
        INFO("UTR done.\n\n");
}

sub run_Transcript{
	my $track=$_[0];
	my $combined_gtf=$_[1];
	my $stats=$_[2];
	my $out_dir=$_[3];

	INFO("Transcript begins.");
        my $command="perl $SCRIPT_PATH->{'Structure-new_transcript_stat'} -track $track -gtf $combined_gtf -stats $stats -o $out_dir && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $out_dir/NewTranscript.txt -o $out_dir/NewTranscript.xlsx -desc Transcript";
        exec_command($command);
        INFO("Transcript done.\n\n");
}

