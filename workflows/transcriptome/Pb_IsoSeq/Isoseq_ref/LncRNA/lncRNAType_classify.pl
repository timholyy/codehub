#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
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
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--lncrnalist', '-l', required => 1, type => "Scalar", help => "input file,list of lncRNA transcriptID");
$arguments -> add_arg('--out', '-o', required => 1, type => "Scalar", help => "output file or directory ");
$arguments -> add_arg('--feelnc', '-f', required => 1, type => "Scalar", help => "feelnc result");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################
my $input=$opt->lncrnalist;
my $out=$opt->out;
my $feelnc=$opt->feelnc;

my %classification;
open FEE,$feelnc or die $!;

while (<FEE>) {
	chomp $_;
	next if $_=~/^$/||$.==1;

	my @lines=split "\t",$_;
	next unless($lines[0] == 1);
	$classification{$lines[2]}=&classify_lnc(@lines);
	print "warning:$lines[2] unclassified\n" if !defined $classification{$lines[2]};
}
close FEE;

open LIST,$input or die $!;
open OUT,">$out";
print OUT "lncRNA\tType\n";
while (<LIST>) {
	chomp $_;
	next if $_=~/^$/;
	my @lines=split "\t",$_;
	print OUT $lines[0],"\t",$classification{$lines[0]}||"intergenic","\n";
}

close OUT;




sub classify_lnc{
	my ($direction,$type,$distance,$subtype,$location)=@_[5..9];
	if ($type eq "intergenic") {
		return "intergenic"
	}elsif ($direction eq "antisense") {
		return "antisense";
	}elsif ($subtype eq "nested" and $location eq "intronic") {
		return "intronic"
	}else{
		return "sense";
	}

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
