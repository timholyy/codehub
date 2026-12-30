#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($mrna,$rrna,$trna,$outfile);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"r:s"=>\$rrna,
				"t:s"=>\$trna,
				"o:s"=>\$outfile,
#				"i:s"=>\$indir,
#				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($rrna);
#######################################################################################
#Main
#######################################################################################
my @gff;
my %hash;

##rrna gff
if ($rrna) {

	open (my $r,$rrna) or die $!;
	while (<$r>) {
		chomp;
		next if (/^#/);
		my @list=split/\t/;
		my ($gene_id)=(pop @list)=~/Name=(.*?);/;
		$hash{$gene_id}++;
		my $gene_str=join("\t",@list[0..1],"gene",@list[3..7])."\tID=$gene_id\_$hash{$gene_id}";
		my $rrna_str=join("\t",@list[0..1],"rRNA",@list[3..7])."\tID=$gene_id\_$hash{$gene_id}.rrn;Parent=$gene_id\_$hash{$gene_id}";
		push @gff,$gene_str,$rrna_str;
	}

	##rrna feature
#	<$r>;
#	my $rid;
#	while (<$r>) {
#		chomp;
#		next if (/^#/);
#		$rid++;
#		my @list=split/\t/;
#
#		my $gene_str=join("\t",$list[0],".","gene",@list[1..2],".",$list[3],".","ID=rRNA$rid");
#		my $rrna_str=join("\t",$list[0],".","rRNA",@list[1..2],".",$list[3],".","ID=rRNA$rid.t1;Parent=rRNA$rid;product=$list[-1]");
#		push @gff,$gene_str,$rrna_str;
#	}
}

##trna gff
if ($trna) {

	open (my $t,$trna) or die $!;
	while (<$t>) {
		chomp;
		next if (/^#/);
		my @list=split/\t/;
		my ($gene_id)=$list[8]=~/gene=(.*?);/;
		pop @list;
		pop @list;
	
		my $gene_str=join("\t",@list[0..1],"gene",@list[3..7])."\tID=$gene_id";
		my $trna_str=join("\t",@list[0..1],"tRNA",@list[3..7])."\tID=$gene_id.trn;Parent=$gene_id";
		push @gff,$gene_str,$trna_str;
	}

	##trna feature
#	<$t>;
#	my $tid;
#	while (<$t>) {
#		chomp;
#		next if (/^#/);
#		$tid++;
#		my @list=split/\t/;
#
#		my $gene_str=join("\t",$list[0],".","gene",@list[1..2],".",$list[3],".","ID=tRNA$tid");
#		my $trna_str=join("\t",$list[0],".","tRNA",@list[1..2],".",$list[3],".","ID=tRNA$tid.t1;Parent=tRNA$tid;product=$list[-1]");
#		push @gff,$gene_str,$trna_str;
#	}
}

open (OUT,">$outfile") or die $!;
for my $feature (@gff) {
	print OUT "$feature\n";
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
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input file,
		-o <output>	output file,
		-h		help

USAGE
	print $usage;
	exit;
}
