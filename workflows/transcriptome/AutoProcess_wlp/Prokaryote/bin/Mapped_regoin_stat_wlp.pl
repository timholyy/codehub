#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;


my $usage=<<"USAGE";
	Usage:
		perl $0 <GTF/GFF> <SAM|BAM> <OUT>
		<GTF/GFF> column 8 must caintain "gene_biotype"
		<SAM/BAM>: sam or bam file
		<OUT> output file

USAGE
if((@ARGV==0)||($ARGV[0] eq "-h")){
	print $usage;
	exit;
}
my $gtf=$ARGV[0];
my $bam=$ARGV[1];
my $out=$ARGV[2];


print ">>>Program starts at ",`date`;
my ($sam,$total_reads)=&Loadig_MappingResult($bam);
my ($type_info)=&Processing_geneinfo($sam,$gtf);
my $output=&Out_put($type_info,$total_reads,$out);
print "   Program done at ",`date`;

sub Loadig_MappingResult{
	my $sam=shift @_;
	print '   loding samfile ,start at ',`date`;
	my %sam;
	my $total_reads=0;
	if($sam=~/bam/){open SAM,"samtools view $sam|"}elsif($sam=~/sam/){open SAM,$sam}else{die $!};
	while (<SAM>) {
			$_ =~ s/[\r\n]+//g;
			if($_ =~ /^@/){next;}  #skip hearder   sth looklike @HD     VN:1.0  SO:unsorted
			my @mid = split(/\t/, $_);
            if($mid[2]  eq "*" || $mid[5] eq "*"){next;}  #skip the unmatched  mapping events
			$mid[2] =~ s/^chr//gi;  
			my $k = $mid[5];
			$k =~ s/\d+I//g;
			my @CIGAR = split(/[MND]/, $k);
			$k = $mid[3];   #statsite
			for my $i(0 .. $#CIGAR){
					$k += $CIGAR[$i];
			}
			$k --;
			$sam{$mid[2]}{$mid[3]}.=$mid[0]."\t".$total_reads."\n";
			$sam{$mid[2]}{$k}.=$mid[0]."\t".$total_reads."\n";		
			for(my $i=$mid[3]+50;$i<$k;$i+=50){
				$sam{$mid[2]}{$i}.=$mid[0]."\t".$total_reads."\n";
			}
			$total_reads++;
	}
	close SAM;
	print '   Done loading, end at ',`date`;
	return (\%sam,$total_reads);
}
sub Processing_geneinfo{
	print "   Traverse the gff file,start at ",`date`;
	my %sam=%{$_[0]};
	my $gff=$_[1];
	my %type_info;

	open(GFF,$gff) or die $!;
	while (<GFF>) {
		if($_ !~ /^#/){
			$_ =~ s/[\r\n]+//g;
			my @mid = split(/\t/, $_);
			$mid[0] =~ s/^chr//gi;

			if($mid[2] eq "gene" ){
				$mid[8] =~ s/.*gene_biotype//g;
				$mid[8] =~ s/^=//g;
				$mid[8] =~ s/^\s//g;
				$mid[8] =~ s/;.*//g;
				$mid[8] =~ s/\"//g;
				my $type=$mid[8];
				for my $i($mid[3] .. $mid[4]){
					if(defined $sam{$mid[0]}{$i}){
						my @a=split "\n",$sam{$mid[0]}{$i};
						map {$type_info{$type}{$_}=1} @a;
						map{$type_info{"gene"}{$_}=1} @a;
					}
				}
			}
			#--------------------------exon-------------------------------------
			if($mid[2] eq "exon" && $mid[8] =~ /protein_coding/){
				for my $i($mid[3] .. $mid[4]){
					if(defined $sam{$mid[0]}{$i}){
						my @a=split "\n",$sam{$mid[0]}{$i};
						map {$type_info{"exon"}{$_}=1} @a;
					}
				}
			}
		}
	}
	print "   Traverse done at ",`date`;
	return (\%type_info);
}
sub Out_put{
	my %type_info=%{$_[0]};
	my $total_reads=$_[1];
	my $out=$_[2];
	open OUT,">$out";
	my $gene_count=scalar(keys %{$type_info{"gene"}});
	my $exon_count=scalar(keys %{$type_info{"exon"}});
	my $inner_count=$total_reads-$gene_count;
	my $mRNA_count=scalar(keys %{$type_info{"protein_coding"}});
	my $rRNA_count=scalar(keys %{$type_info{"rRNA"}});
	my $tRNA_count=scalar(keys %{$type_info{"tRNA"}});
	my $sRNA_count=scalar(keys %{$type_info{"tmRNA"}})+scalar(keys %{$type_info{"sRNA"}})+scalar(keys %{$type_info{"SRP_RNA"}});
	my $ncRNA_count=scalar(keys %{$type_info{"ncRNA"}});
	my $other_RNA_Read_No=$gene_count-$mRNA_count-$rRNA_count-$tRNA_count-$sRNA_count-$ncRNA_count;
	print OUT "Gene_Read_No.\t",$gene_count,"\n";
	print OUT "Exon_Read_No.\t",$exon_count,"\n";
	print OUT "Inter_Read_No.\t",$inner_count,"\n";
	print OUT "mRNA_Read_No.\t",$mRNA_count,"\n";
	print OUT "rRNA_Read_No.\t",$rRNA_count,"\n";
	print OUT "tRNA_Read_No.\t",$tRNA_count,"\n";
	print OUT "sRNA_Read_No.\t",$sRNA_count,"\n";
	print OUT "ncRNA_Read_No.\t",$ncRNA_count,"\n";
	#print OUT "other_RNA_Read_No.\t",$other_RNA_Read_No,"\n";

#	foreach my $term (keys %{$type_info{"gene"}}) {
#		print OUT "$term\n";
#	}
#	print OUT "Total	$total_reads\n";
#	foreach my $type (keys %type_info) {
#		my $count=scalar(keys %{$type_info{$type}});
#		print OUT "$type	$count\n";
#	}	
print ">>>Result output in $out,\n";
}
