#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Bio::Seq;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($nr,$dOut,$swiss,$unigene);

GetOptions(
				"help|?" =>\&USAGE,
				"nr:s"=>\$nr,
				"swissprot:s"=>\$swiss,
				"u:s"=>\$unigene,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($nr and $dOut and $swiss and $unigene);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless (-d $dOut);
my %nr_blast;
my %swiss_blast;
open NR,"$nr" or die $!;
while (<NR>) {
	chomp $_;
	my @lines=split "\t",$_;
	$lines[0]=~s/(\S+).*/$1/;
	next if(/^$/ || exists $nr_blast{$lines[0]});
	%{$nr_blast{$lines[0]}}=("frame",$lines[11],"start",$lines[12],"end",$lines[13],"discription",$lines[6]);
}
close NR;
open SW,"$swiss" or die $!;
while (<SW>) {
	chomp $_;
	my @lines=split "\t",$_;
	next if(/^$/ || exists $swiss_blast{$lines[0]});
	%{$swiss_blast{$lines[0]}}=("frame",$lines[11],"start",$lines[12],"end",$lines[13],"discription",$lines[6]);
}
close SW;


open CDS,">$dOut/unigene.cds.blast.fa" ;
open PRO,">$dOut/unigene.protein.blast.fa" ;
open FA,">$dOut/unigene.noblast.fa" ;

open UN,$unigene or die $!;
$/=">";
while (<UN>) {
	chomp $_;
	next if(/^$/);
	my @lines=split "\n",$_;
	my $name=shift @lines;
	my $seq=join("",@lines);
	if (exists $nr_blast{$name}) {
		my $cds_seq=substr($seq,$nr_blast{$name}{"start"}-1,$nr_blast{$name}{"end"}-$nr_blast{$name}{"start"}+1);
		$cds_seq=&revcom($cds_seq) if ($nr_blast{$name}{"frame"} < 0) ;
		my $pro_seq=&TranslateDNASeq($cds_seq);
		$cds_seq=&foldseq($cds_seq);
		$pro_seq=&foldseq($pro_seq);
		print CDS ">",$name," orf length:",$nr_blast{$name}{"end"}-$nr_blast{$name}{"start"}+1," frame:",$nr_blast{$name}{"frame"}," start:",$nr_blast{$name}{"start"}," end:",$nr_blast{$name}{"end"}," ",$nr_blast{$name}{"discription"},"\n";
		print CDS $cds_seq;
		print PRO ">",$name," orf length:",$nr_blast{$name}{"end"}-$nr_blast{$name}{"start"}+1," frame:",$nr_blast{$name}{"frame"}," start:",$nr_blast{$name}{"start"}," end:",$nr_blast{$name}{"end"}," ",$nr_blast{$name}{"discription"},"\n";
		print PRO $pro_seq;
	}elsif (exists $swiss_blast{$name}) {
		my $cds_seq=substr($seq,$swiss_blast{$name}{"start"}-1,$swiss_blast{$name}{"end"}-$swiss_blast{$name}{"start"}+1);
		$cds_seq=&revcom($cds_seq) if ($swiss_blast{$name}{"frame"} < 0) ;
		my $pro_seq=&TranslateDNASeq($cds_seq);
		$cds_seq=&foldseq($cds_seq);
		$pro_seq=&foldseq($pro_seq);
		print CDS ">",$name," orf length:",$swiss_blast{$name}{"end"}-$swiss_blast{$name}{"start"}+1," frame:",$swiss_blast{$name}{"frame"}," start:",$swiss_blast{$name}{"start"}," end:",$swiss_blast{$name}{"end"}," ",$swiss_blast{$name}{"discription"},"\n";
		print CDS $cds_seq;
		print PRO ">",$name," orf length:",$swiss_blast{$name}{"end"}-$swiss_blast{$name}{"start"}+1," frame:",$swiss_blast{$name}{"frame"}," start:",$swiss_blast{$name}{"start"}," end:",$swiss_blast{$name}{"end"}," ",$swiss_blast{$name}{"discription"},"\n";
		print PRO $pro_seq;
	}else{
		print FA ">",$_;
	}
}























#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub TranslateDNASeq()
{
    (my $dna)=@_;

    my $seqobj=Bio::Seq->new(-seq =>$dna, -alphabet =>'dna');

    return $seqobj->translate()->seq();

}

 
sub foldseq{
	my $seq=shift @_;
	$seq=~s/\n//mg;
	my $fold;
	for (my $i=0;$i>-1 ;$i++) {
		last if($i*60 + 1 > length($seq));
		my $subseq=substr($seq,$i*60,60);
		$fold.=$subseq."\n";
		
	}
	return $fold;

	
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
		-nr <file>	read 1 file,fastq format,forced

		-swiss <file>	read 2 file,fastq format,forced

		-u <file>	read 1 file,fastq format,forced

		-o <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
