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
my %annotation=&Get_Annotation($config{"annotation"});
if (-d $config{"deseq"}) {
	
	my @files=glob($config{"deseq"}."/*");
	foreach my $file (@files) {
		next unless($file=~/DESeq.DE_results$/);
		system "perl $0 -input $file -Annotation $config{annotation} -out_dir $out_dir -pvalue $config{pvalue} -log2fc $config{log2fc}";
	}
}elsif (-f $config{"deseq"}) {
	my $deseq=basename($config{"deseq"});
	my ($S1,$S2)=$deseq=~/\.(.+)_vs_(.+).DESeq.DE_results/;
	$deseq=$S1."_vs_".$S2;
	mkdir "$out_dir/$deseq" unless(-d "$out_dir/$deseq");
#	`cp $config{"deseq"} $out_dir/$deseq/DESeq.$S1\_vs_$S2.xls`;
#	`sed -i \'s/baseMeanA\t/baseMean$S1\t/\' $out_dir/$deseq/DESeq.$S1\_vs_$S2.xls && sed -i \'s/baseMeanB\t/baseMean$S2\t/\' $out_dir/$deseq/DESeq.$S1\_vs_$S2.xls`;
#	`sed -i \'s/foldChange/foldChange\\($S2\\/$S1\\)/\' $out_dir/$deseq/DESeq.$S1\_vs_$S2.xls`;
	open DES,$config{"deseq"} or die $!;
	open PDES,">$out_dir/$deseq/DESeq.$S1\_vs_$S2.xls";
	while (<DES>) {
		chomp $_;
		next unless(/\S/);
		my @lines=split "\t",$_;
		if ($.==1) {
			$_=~s/foldChange/foldChange\($S2\/$S1\)/;
			$_=~s/baseMeanA/baseMean$S1/;
			$_=~s/baseMeanB/baseMean$S2/;
			print PDES $_,"\t",join("\t",@{$annotation{"head"}}),"\n";
			next;
		}
		print PDES $_,"\t",join("\t",map{my $xx=$annotation{$_}{$lines[0]}||"-";$xx}@{$annotation{"head"}}),"\n";

	}
	close PDES;close DES;
	open LOG,">$out_dir/$deseq/log";
	print LOG "Now  do  the enrichment of  ",$config{"deseq"}," \n";
	my ($up,$down)=&Get_DEG($config{"deseq"},$config{"log2fc"},$config{"pvalue"});
#	my $sum_deg=scalar(keys %{$up})+scalar(keys %{$down});
#	print $sum_deg,"\n";
	open UP,">$out_dir/$deseq/$S1\_vs_$S2.Up.xls" ;
	print UP join("\t","ID","baseMean",$S1,$S2,"foldchange($S2/$S1)","log2FoldChange","pvalue","padj",@{$annotation{"head"}}),"\n";
	foreach my $key (sort {&get_num($a) <=> &get_num($b)} keys %{$up}) {
		print UP join("\t",$key,$$up{$key},map{my $xx=$annotation{$_}{$key}||"-";$xx}@{$annotation{"head"}}),"\n";
	}
	close UP;
	open DOWN,">$out_dir/$deseq/$S1\_vs_$S2.Down.xls" ;
	print DOWN join("\t","ID","baseMean",$S1,$S2,"foldchange($S2/$S1)","log2FoldChange","pvalue","padj",@{$annotation{"head"}}),"\n";
	foreach my $key (sort {&get_num($a) <=> &get_num($b)} keys %{$down}) {
		print DOWN join("\t",$key,$$down{$key},map{my $xx=$annotation{$_}{$key}||"-";$xx}@{$annotation{"head"}}),"\n";
	}
	close DOWN;
#####MA_Volcano
	open TMP,">$out_dir/$deseq/file" or die $!;
	print TMP $deseq,"\t",$config{"deseq"},"\n";
	system("Rscript  $Bin/V_MA.r "."$out_dir/$deseq/file"."  $out_dir/$deseq/  $config{pvalue} $config{log2fc}");
	print "Rscript  $Bin/V_MA.r "."$out_dir/$deseq/file"."  $out_dir/$deseq/  $config{pvalue} $config{log2fc}\n";



}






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
				"Annotation:s"=>\$anno,
				"pvalue:s"=>\$p_cut,
				"log2fc:s"=>\$fc_cut,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2016.05.11
       Usage:
		Options:
		-input		<file||directory>		DESeq Result ;if not exist , do single sample analysis
		-out_dir		<directory>	output directory,forced
		-Annotation			<file>		unigene annotation file ,with 8 columns
		-pvalue			<float>		max P value for DEG
		-log2fc			<num>	min fold change for DEG
		-cpu			<string>	number of cpu to use when go enrich
		-h		help
USAGE
	unless (   $dOut ){
		print $usage;
		exit;
	}
	$p_cut||=0.05;$fc_cut||=1;
	my %command=(
		"deseq" => $input,
		"annotation" => $anno,
		"out_dir" => $dOut,
		"slim_type" => $sly,
		"pvalue" => $p_cut,
		"log2fc" => $fc_cut
	);
	return %command;
}

sub Get_Annotation{
	my $infile=shift @_;
	my %hash;
	open ANNO,$infile or die $!;
	my $head=<ANNO>;
	chomp $head;
	my @heads=split "\t",$head;
	foreach my $i (0..$#heads){
		if($heads[$i] eq "KO"){
			$heads[$i]="KEGG";
		}
	}
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		for (my $i=1;$i < @heads ;$i++) {
			$hash{$heads[$i]}{$lines[0]}=$lines[$i] unless($lines[$i] eq '-');
		}
	}
	close ANNO;
	shift @heads;
	$hash{"head"}=\@heads;
	return %hash;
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
		$up{$lines[0]}=join("\t",@lines[1,2,3,4,5,6,7]) if($lines[2] < $lines[3]);
		$down{$lines[0]}=join("\t",@lines[1,2,3,4,5,6,7]) if($lines[2] > $lines[3]);
	}
	close DEG;
	return \%up,\%down;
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
