#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use LWP::UserAgent;  
use LWP::Simple;  
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($bg,$dOut,$up,$down,$ko,$map)=("") x 6;

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"bg:s"=>\$bg,
				"up:s"=>\$up,
				"down:s"=>\$down,
				"ko:s"=>\$ko,
				"map:s"=>\$map,
				) or &USAGE;
&USAGE unless ( $ko and $dOut and ($bg or $up or $down));
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$map||="n";
mkdir $dOut unless(-d $dOut);

my %DEG;
my %BG;
foreach my $KO (split ",",$up) {
	next if($KO eq "-");
	$DEG{$KO}="red";
	$BG{$KO}="%23FFFFFF";
}

foreach my $KO (split ",",$down) {
	next if($KO eq "-");
	if (exists $DEG{$KO}) {
		$DEG{$KO}="purple";
	}else{
		$DEG{$KO}="green";
	}
	$BG{$KO}="%23FFFFFF";
}
foreach my $KO (split ",",$bg) {
	$BG{$KO}="%23BFBFFF";
}

$ko=~s/ko/map/;
my $url="http://www.kegg.jp/kegg-bin/show_pathway?map=".$ko."&multi_query=";
foreach my $KO (keys %BG) {
	$DEG{$KO}||="";
	$url.=$KO."+".$BG{$KO}.",".$DEG{$KO}."%0d%0a";
}
#print $url,"\n";
print $url,"\n";
exit if ($map eq "n");
my $content;
while (!$content) {
	$content=get $url;

}
  
foreach (split("\n",$content)) {
	next unless($_=~/pathwayimage/);
	my ($image)=$_=~/src=\"([^\"]+)\"/;
	$image="http://www.kegg.jp/".$image;
	my $file=get($image);
	my $png;
	my ($name)=(split "/",$image)[-1];
	open $png,">$dOut/$name";
	binmode $png;
	print $png $file;
	close $png;
}




#######################################################################################
#print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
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

		-o <file>	output file,optional

		-bg <string> KO list

		-up <string> KO list

		-down <string> KO list

		-ko <string> pathway map id

		-h		help

USAGE
	print $usage;
	exit;
}
