#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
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
my ($gaf,$dOut,$obo);

GetOptions(
				"help|?" =>\&USAGE,
				"gaf:s"=>\$gaf,
				"o:s"=>\$dOut,
				"obo:s"=>\$obo,
				) or &USAGE;
&USAGE unless ($gaf and $dOut and $obo);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless (-d $dOut);
&GOTermFinder($gaf,$obo,$dOut);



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
sub GOTermFinder{
	my ($gaf,$obo,$out_dir)=@_;
	mkdir $out_dir unless(-d $out_dir);
	my $command="cut -f 2 $gaf |sort|uniq > $out_dir/list";
	`$command`;
	my $filename=basename("$out_dir/list");
	foreach my $type ("P","C","F") {
		my $term_out=$out_dir."/term_$type/";
		mkdir $term_out unless(-d $term_out);
		open CONF,"$Bin/GoView.conf";
		open TERM,">$term_out/GoView.conf";
		while (<CONF>) {
			chomp $_;
			print TERM $_;
			print TERM $gaf if($_=~/^annotationFile/);
			print TERM $obo if($_=~/^ontologyFile/);
			print TERM $term_out if($_=~/^outDir/);
			print TERM $type if($_=~/^aspect/);
			print TERM "\n";
		}
		close TERM;
		$command.="\nperl $Bin/batchGOView.pl $term_out/GoView.conf $out_dir/list\nperl $Bin/gotermfinder_html2table.pl -i $term_out/$filename.html\n",
		`perl $Bin/batchGOView.pl $term_out/GoView.conf $out_dir/list`;
		`perl $Bin/gotermfinder_html2table.pl -i $term_out/$filename.html `;
	}
	$command.="perl $Bin/Get_level2.pl -obo $obo -P $out_dir/term_P/$filename.txt -F $out_dir/term_F/$filename.txt -C $out_dir/term_C/$filename.txt -o $out_dir/GO_level2.xls\n";
	$command.="Rscript $Bin/go_barplot_level2.r $out_dir/GO_level2.xls $out_dir/GO_level2.pdf\n";
	`perl $Bin/Get_level2.pl -obo $obo -P $out_dir/term_P/$filename.txt -F $out_dir/term_F/$filename.txt -C $out_dir/term_C/$filename.txt -o $out_dir/GO_level2.xls `;
	`Rscript $Bin/go_barplot_level2.r $out_dir/GO_level2.xls $out_dir/GO_level2.pdf`;
	return $command;
}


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
		-gaf <file>	gaf file,forced
		-obo <file>	obo file,forced
		-o <dir>	output directory,forced

		-h		help

USAGE
	print $usage;
	exit;
}
