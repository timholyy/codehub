#!/usr/bin/perl -w
use strict;
use warnings;
use POSIX;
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
my ($contig , $trans , $unigene , $dOut);
GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$dOut,
				"c:s"=>\$contig,
				"t:s"=>\$trans,
				"u:s"=>\$unigene,
				) or &USAGE;
&USAGE unless ( $trans and $unigene and $dOut);
# ------------------------------------------------------------------
#					Main
# ------------------------------------------------------------------

my %stat;
my %files=("contig" => $contig, "transcript" => $trans , "unigene" => $unigene,);
foreach my $type (keys %files) {
        unless(defined $files{$type} && -f $files{$type}){
                print "unused file for $type : ",$files{$type},"\n";next ;
        }
	open FA,$files{$type} or die $!;
	$/=">";
	my @len;
	my $gc;
	while (<FA>) {
		chomp;
		next if (/^$/);
		my @lines=split /\n/,$_;
		my $seqname=shift @lines;
		my $seq=join('',@lines);
		$stat{"Total Length (bp)"}{$type}+=length($seq);
		push @len,length($seq);
		$gc+=()=$seq=~/g|c/gi;
		if (floor(length($seq)/100) > 50) {
			$stat{"Dis"}{$type}{">5000"}++;
		}else{
			$stat{"Dis"}{$type}{floor(length($seq)/100)}++;
		}
	}
	($stat{"N50 (bp)"}{$type},$stat{"N50 Sequence No."}{$type},$stat{"Max. Length (bp)"}{$type})=&N50($stat{"Total Length (bp)"}{$type},@len);
	($stat{"N90 (bp)"}{$type},$stat{"N90 Sequence No."}{$type})=&N90($stat{"Total Length (bp)"}{$type},@len);
	$stat{"GC%"}{$type}=sprintf("%.2f",$gc*100/$stat{"Total Length (bp)"}{$type});
	$stat{"Mean Length (bp)"}{$type}=sprintf("%.2f",$stat{"Total Length (bp)"}{$type}/scalar(@len));
	$stat{"Sequence Number"}{$type}=scalar(@len);
	close FA;
}
mkdir $dOut unless(-d $dOut);
open STAT,">$dOut/summary.xls";
print STAT "\tContig\tTranscript\tUnigene\n";
foreach my $base ("Total Length (bp)","Sequence Number","Max. Length (bp)","Mean Length (bp)","N50 (bp)","N50 Sequence No.","N90 (bp)","N90 Sequence No.","GC%") {
	print STAT join("\t",$base,$stat{$base}{"contig"},$stat{$base}{"transcript"},$stat{$base}{"unigene"}),"\n";
}
close STAT;
open DIS,">$dOut/Length.Distribution.xls";
print DIS "Length\tContig\tTranscript\tUnigene\n";
for (my $i=1;$i < 50; $i++) {
	print DIS $i*100,":",$i*100+99,"\t",$stat{"Dis"}{"contig"}{$i}||0,"\t",$stat{"Dis"}{"transcript"}{$i}||0,"\t",$stat{"Dis"}{"unigene"}{$i}||0,"\n";
}
print DIS ">5000\t",$stat{"Dis"}{"contig"}{">5000"}||0,"\t",$stat{"Dis"}{"transcript"}{">5000"}||0,"\t",$stat{"Dis"}{"unigene"}{">5000"}||0,"\n";
close DIS;

`Rscript  $Bin/length.r $dOut/Length.Distribution.xls $dOut`;


######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub N50{     #&N50(\@len,$total_len)
	my @len=sort{$b<=>$a}@_[1..$#_];
	my $len_t;
	for (my $i=0;$i<@len ;$i++) {
		$len_t+=$len[$i];
		if ($len_t > $_[0]*0.5 ) {
			return ($len[$i],$i,$len[0]);
		}
	}
}
sub N90{     #&N50(\@len,$total_len)
	my @len=sort{$b<=>$a}@_[1..$#_];
	my $len_t;
	for (my $i=0;$i<@len ;$i++) {
		$len_t+=$len[$i];
		if ($len_t > $_[0]*0.9) {
			return ($len[$i],$i);
			
		}
	}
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
		-c <file>	contig file,fasta format,forced
		-t <file>	transcript file,fasta format,forced
		-u <file>	unigene file,fasta format,forced
		-o <file>	output directory,optional

		-h		help

USAGE
	print $usage;
	exit;
}
