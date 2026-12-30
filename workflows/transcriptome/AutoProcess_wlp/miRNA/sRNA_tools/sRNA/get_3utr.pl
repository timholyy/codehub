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
my ($fIn,$fOut,$gtf,$utr3_tag);
GetOptions(
				"help|?" =>\&USAGE,
				"dna:s"=>\$fIn,
				"o:s"=>\$fOut,
				"gtf:s"=>\$gtf,
				"3utr_tag:s"=>\$utr3_tag,
				) or &USAGE;
&USAGE unless ($fIn and $fOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$utr3_tag||="three_prime_utr";
my %utr;
open GTF,$gtf or die $!;
while (<GTF>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\t",$_;
	next unless($lines[2] eq $utr3_tag);
	my ($gene)=$_=~/gene_id \"(\S+)\"/;
	my ($trans)=$_=~/transcript_id \"(\S+)\"/;
	if (defined $utr{$lines[0]}{$gene."|".$trans}) {
		if ($lines[6] ne $utr{$lines[0]}{$gene."|".$trans}{"strand"}) {
			print "transcript $trans has muti 3utr and has different strand\n";
			$utr{$lines[0]}{$gene."|".$trans}{"pos"}={};
			$utr{$lines[0]}{$gene."|".$trans}{"strand"}=0;
			next;
		}
	}
	$utr{$lines[0]}{$gene."|".$trans}{"pos"}{$lines[3]}=$lines[4];
	$utr{$lines[0]}{$gene."|".$trans}{"strand"}=$lines[6];

}

$/=">";

open OUT,">$fOut";
open FA,$fIn or die $!;
while (<FA>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\n",$_;
	my $name=shift @lines;
	$name=~s/\s.*//;
	my $seq=join("",@lines);
	foreach my $utr_name (sort keys %{$utr{$name}}) {
		my $old=0;
		my $utr_seq="";
		foreach my $start (sort {$a<=>$b}keys %{$utr{$name}{$utr_name}{"pos"}}) {
			my $end=$utr{$name}{$utr_name}{"pos"}{$start};
			if ($start < $old ) {
				print "$utr_name has muti 3utr and is cross\n";
				last;
			}
			$utr_seq.=substr($seq,$start-1,$end-$start+1);
			$old=$end;
		}
		$utr_seq=&revcom($utr_seq) if($utr{$name}{$utr_name}{"strand"} eq "-");
		print OUT ">",$utr_name,"\n",$utr_seq,"\n";
	}
}
close OUT;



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
		-dna <file>	
		-o	 <file>	
		-gtf <file>	
		-3utr_tag  <string>	
		-h		help

USAGE
	print $usage;
	exit;
}
