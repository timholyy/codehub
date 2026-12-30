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
my ($obo,$fOut,$term_P,$term_F,$term_C);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"obo:s"=>\$obo,
				"P:s"=>\$term_P,
				"F:s"=>\$term_F,
				"C:s"=>\$term_C,
				) or &USAGE;
&USAGE unless ($obo and $fOut);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------

my ($BP,$MF,$CC)=("GO:0008150","GO:0003674","GO:0005575");

my %bp = &child($BP,$obo,"P",$term_P);
my %mf = &child($MF,$obo,"F",$term_F);
my %cc = &child($CC,$obo,"C",$term_C);

open OUT,">$fOut";
print OUT "Catergory\tGO\tDescription\tNumber\tGene\n";
foreach my $key (sort keys %bp) {
	print OUT join("\t","biological_process",$key,$bp{$key}{"name"},$bp{$key}{"sum"},$bp{$key}{"Gene"}||'-'),"\n";
}
foreach my $key (sort keys %cc) {
	print OUT join("\t","cellular_component",$key,$cc{$key}{"name"},$cc{$key}{"sum"},$cc{$key}{"Gene"}||'-'),"\n";
}
foreach my $key (sort keys %mf) {
	print OUT join("\t","molecular_function",$key,$mf{$key}{"name"},$mf{$key}{"sum"},$mf{$key}{"Gene"}||'-'),"\n";
}






sub child{
	my ($GO,$obo,$type,$table)=@_;
	my $tmp=`perl $Bin/children.pl $GO $obo $type`;
	my @children=split "\n",$tmp;shift @children;shift @children;shift @children;
	print "$type\t",scalar(@children),"\n";
	my %hash;
	map {my @xx=$_=~/(GO:\d+)\s+(.+)/;$hash{$xx[0]}{"name"}=$xx[1];$hash{$xx[0]}{"sum"}=0}@children;
	open IN,"$table";
	<IN>;
	while (<IN>) {
		chomp $_;
		my @lines=split "\t",$_;
		my ($GO)=$lines[0]=~/(GO:\d+)/;
		next unless (exists $hash{$GO});
		my ($sum)=$lines[2]=~/(\d+)/;
		$hash{$GO}{"sum"}=$sum;
		$hash{$GO}{"Gene"}=$lines[4];
	}

	return  %hash;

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
		-obo <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-P

		-C

		-F
		
		-h		help

USAGE
	print $usage;
	exit;
}
