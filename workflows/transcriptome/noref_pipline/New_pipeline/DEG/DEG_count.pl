#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my %config=&Command_option();
my $out_dir=$config{"out_dir"};
mkdir $out_dir unless(-d $out_dir);
$out_dir=&ABSOLUTE_DIR($out_dir);
my @deseq_files;
if (-d $config{"deseq"}) {
	@deseq_files=glob($config{"deseq"}."/*");
}elsif (-f $config{"deseq"}) {
	push @deseq_files,$config{"deseq"};
}
open OUT,">$out_dir/DEG_stat.xls";
print OUT join("\t","Control","Treat","Up Number","Down Number","DEG Number"),"\n";
foreach my $file (@deseq_files) {
	my $deseq=basename($file);
	my ($S1,$S2)=$deseq=~/reads_count.(.+)_vs_(.+).DESeq.DE_results/;
	my ($up,$down)=&Get_DEG($file,$config{"log2fc"},$config{"pvalue"});
	my $up_num=scalar(keys %$up);
	my $down_num=scalar(keys %$down);
	print OUT join("\t",$S1,$S2,$up_num,$down_num,$up_num+$down_num),"\n"; 
}
close OUT;

`Rscript $Bin/DEG_stat.r $out_dir/DEG_stat.xls $out_dir/ `;



#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
=head2  Command_option
 Title   : Command_option
 Usage   : my %config = &Command_option();
 Function: Get options from command line,return the input file and directory for output
 Return  : Hash contain all command option
 Args    : Null
=cut
sub Command_option{
	my ($input,$dOut,$anno,$sly,$p_cut,$fc_cut);
	GetOptions(
				"help|?" =>\&Command_option,
				"out_dir:s"=>\$dOut,
				"input:s"=>\$input,
				"pvalue:s"=>\$p_cut,
				"log2fc:s"=>\$fc_cut,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2016.05.11
       Usage:
		Options:
		-input		<file||directory>		DESeq Result ;forced
		-out_dir		<directory>	output directory,forced
		-pvalue			<float>		max P value for DEG
		-log2fc			<num>	min fold change for DEG
		-cpu			<string>	number of cpu to use when go enrich
		-h		help
USAGE
	unless ( $input &&  $dOut ){
		print $usage;
		exit;
	}
	$p_cut||=0.05;$fc_cut||=1;
	my %command=(
		"deseq" => $input,
		"out_dir" => $dOut,
		"slim_type" => $sly,
		"pvalue" => $p_cut,
		"log2fc" => $fc_cut
	);
	return %command;
}

sub Get_DEG{
	my ($file,$fc,$pva)=@_;
	my %up;
	my %down;
	open DEG,$file or die $!;
	while (<DEG>) {
		chomp $_;
		next if(/^$/ || /baseMean/);
		my @lines=split /\s+/,$_;
		next if($lines[6] eq 'NA');
		next if($lines[6] > $pva);
		next if($lines[5]!~/Inf/ && abs($lines[5]) < $fc );
		$up{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] < $lines[3]);
		$down{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] > $lines[3]);
	}
	close DEG;
	return (\%up,\%down);
}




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


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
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
 Description:	
       Usage:
		Options:
		-i <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
sub get_num{
	my ($x)=$_[0]=~/(\d+)/;
	return $x;
}
