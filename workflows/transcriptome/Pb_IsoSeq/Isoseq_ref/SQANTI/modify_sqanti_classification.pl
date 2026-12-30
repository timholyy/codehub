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
my ($fIn,$fOut,$loci,$gff,$gtf);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"i:s"=>\$fIn,
				"loci:s"=>\$loci,
				"gtf:s"=>\$gtf,
				"gff:s"=>\$gff,
				) or &USAGE;
&USAGE unless ($fIn and $fOut and $loci);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
my %gene_type;
my %title=("isoform"=>1,"chrom"=>1,"strand"=>1,"length"=>1,"exons"=>1,"structural_category"=>1,
			"associated_gene"=>1,"associated_transcript"=>1,"ref_length"=>1,"ref_exons"=>1,
			"diff_to_TSS"=>1,"diff_to_TTS"=>1,"diff_to_gene_TSS"=>1,"diff_to_gene_TTS"=>1,"FSM_class"=>1,
			"subcategory"=>1,"RTS_stage"=>1,"all_canonical"=>1,"min_sample_cov"=>1,"min_cov"=>1,
			"min_cov_pos"=>1,"sd_cov"=>1,"FL"=>1,"n_indels"=>1,"n_indels_junc"=>1,"bite"=>1,"perc_A_downstream_TTS"=>1);
my @colum=();

my %trans_loci;
open GMP,$loci or die $!;
while (<GMP>) {
	chomp $_;
	next if ($_=~/^$/);
	my @lines=split "\t",$_;
	my @trans=split ",",$lines[3];
	map{$trans_loci{$_}=$lines[0]}@trans;
}



open IN,$fIn or die $!;
my $field=tell IN;
while (<IN>) {
	chomp $_;
	my @lines=split "\t",$_;
	if ($.==1){
		map {
			if (exists $title{$lines[$_]} || $lines[$_]=~/^FL/) {
#				push @colum,$_;
				
			}
		}(0..$#lines);
		@colum=(0..$#lines);
		next;
	}
	$lines[0]=~s/\.\d+$//;
	next if $lines[6]=~/novelGene_\d+$/;
	$gene_type{$lines[0]}=$lines[6] if(!exists $gene_type{$lines[0]});
}

seek(IN,$field,0);

my %tran_id;

my $tune=1;
open OUT,">$fOut";
while (<IN>) {
	chomp $_;
	my @lines=split "\t",$_;
	if ($.==1) {
		print OUT join("\t",map{$lines[$_]}@colum),"\n";
		next;
	}
	my $gene_id=$lines[0];
	$gene_id=~s/\.\d+$//;
	$gene_type{$trans_loci{$lines[0]}}="novelGene_".$tune++ if(!exists $gene_type{$gene_id} && !exists $gene_type{$trans_loci{$lines[0]}} );
	if (defined $gene_type{$gene_id}) {
		if ($lines[6]=~/novelGene_\d+$/) {
			$lines[6]=$gene_type{$gene_id};
		}
	}elsif (defined $gene_type{$trans_loci{$lines[0]}}) {
		if ($lines[6]=~/novelGene_\d+$/) {
			$lines[6]=$gene_type{$trans_loci{$lines[0]}};
		}
	}

	print OUT join("\t",map{$lines[$_]}@colum),"\n";
	$tran_id{$lines[0]}=$lines[6];

}
print join("\t",@colum),"\n";

close OUT;


my $dOut=dirname($fOut);

if (defined $gff) {
	open GFF,$gff or die $!;
	open OUT,">map.collapsed.filtered_corrected.gtf.cds.gff";
	while (<GFF>) {
		chomp $_;
		my ($transcript)=$_=~/transcript_id \"(\S+)\"/;
		my $gene=$tran_id{$transcript};
		$_=~s/gene_id \"(\S+)\"/gene_id \"$gene\"/;
		print OUT $_,"\n";
	}
	close OUT;
}

if (defined $gtf) {
	open GFF,$gtf or die $!;
	open OUT,">map.collapsed.filtered_corrected.gtf";
	while (<GFF>) {
		chomp $_;
		my ($transcript)=$_=~/transcript_id \"(\S+)\"/;
		my $gene=$tran_id{$transcript};
		$_=~s/gene_id \"(\S+)\"/gene_id \"$gene\"/;
		print OUT $_,"\n";
	}
	close OUT;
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

sub max{#&max(lists or arry);
	my $max=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$max=$max>$temp?$max:$temp;
	}
	return $max;
}

################################################################################################################

sub min{#&min(lists or arry);
	my $min=shift;
	my $temp;
	while (@_) {
		$temp=shift;
		$min=$min<$temp?$min:$temp;
	}
	return $min;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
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
      Modify:	
 Description:	This program is used to ......
       Usage:
		Options:
		-i <file>	sqanti classification txt,forced

		-o <file>	output file,forced

		-loci <file>	gffcompare output *.loci file,forced

		-gtf <file>	*.chained_corrected.gtf

		-gff <file>	*.chained_corrected.gtf.cds.gff

		-h		help

USAGE
	print $usage;
	exit;
}
