#!/usr/bin/perl
use strict;
use FindBin qw($Bin $Script);
use warnings;

my $usage=<<"USAGE";
	Usage:
	perl $0 <allFA> <ncRNA> <outdir>
	
USAGE
die $usage if(@ARGV==0);
my ($allFA,$file,$outdir)=@ARGV;


my %info;
open F,$allFA;
my ($id,$seq);
while (<F>){
	next unless(/\S/);
	next if(/^\#/);
	chomp;
	$id=$1 if(/>(.*)$/);
	if(/^([A-Za-z]+)$/){
		$seq=$1;
		my $sample=$1 if($id=~/^(.+)_\d+_x\d+/);
		$info{$id}{unknown}=1;
	}
}
close F;

my %type;
$type{"unknown"}=1;
open F,$file;
while (<F>){
	next unless(/\S/);
	next if(/^\#/);
	chomp;
	my ($type,$tmp_file)=split("\t",$_);
	$type="known miRNA" if($type eq "miRNA");
	$type="novo miRNA" if($type eq "novo");
	next unless(-e $tmp_file);
	$type{$type}=1;
	open FF,"$tmp_file";
	while (<FF>){
		next unless(/\S/);
		next if(/^\#/);
		chomp;
		my ($mid)=$_;
		my $sample=$1 if($mid=~/^(.+)_\d+_x\d+/);
		$info{$mid}{$type}=1;
		delete $info{$mid}{unknown};
	}
	close FF;
}
close F;

# miRNA > piRNA > ncRNA( rRNA > tRNA > snRNA > snoRNA) > repeat > exon > intron > novel miRNA
my ($known_flag,$piRNA_flag,$rRNA_flag,$tRNA_flag,$snRNA_flag,$snoRNA_flag,$repeat_flag,$exon_flag,$intron_flag,$novo_flag,$unknown_flag)=(0,0,0,0,0,0,0,0,0,0,0);
my %out;
#my ($known_uniq,$piRNA_uniq,$rRNA_uniq,$tRNA_uniq,$snRNA_uniq,$snoRNA_uniq,$repeat_uniq,$exon_uniq,$intron_uniq,$novo_uniq,$unknown_uniq)=(0,0,0,0,0,0,0,0,0,0,0);
#my ($known_total,$piRNA_total,$rRNA_total,$tRNA_total,$snRNA_total,$snoRNA_total,$repeat_total,$exon_total,$intron_total,$novo_total,$unknown_total)=(0,0,0,0,0,0,0,0,0,0,0);
open R,">$outdir/all_annotation.txt";

foreach my $mid(sort(keys %info)){
	my $type;
	my ($sample,$count)=($1,$2) if($mid=~/^(.+)_\d+_x(\d+)$/);
	if(exists $info{$mid}{"known miRNA"}){
		$type="known miRNA";
		$known_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"piRNA"}){
		$type="piRNA";
		$piRNA_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"rRNA"}){
		$type="rRNA";
		$rRNA_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"tRNA"}){
		$type="tRNA";
		$tRNA_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"snRNA"}){
		$type="snRNA";
		$snRNA_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"snoRNA"}){
		$type="snoRNA";
		$snoRNA_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"repeat"}){
		$type="repeat";
		$repeat_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"exon"}){
		$type="exon";
		$exon_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"intron"}){
		$type="intron";
		$intron_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"novo miRNA"}){
		$type="novo miRNA";
		$novo_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}elsif(exists $info{$mid}{"unknown"}){
		$type="unknown";
		$unknown_flag=1;
		$out{$sample}{$type}{uniq}++;
		$out{$sample}{$type}{total}+=$count;
	}
	print R "$mid	$type\n";

}
close R;

my ($known_uniq,$piRNA_uniq,$rRNA_uniq,$tRNA_uniq,$snRNA_uniq,$snoRNA_uniq,$repeat_uniq,$exon_uniq,$intron_uniq,$novo_uniq,$unknown_uniq)=(0,0,0,0,0,0,0,0,0,0,0);
my ($known_total,$piRNA_total,$rRNA_total,$tRNA_total,$snRNA_total,$snoRNA_total,$repeat_total,$exon_total,$intron_total,$novo_total,$unknown_total)=(0,0,0,0,0,0,0,0,0,0,0);
my @head=("Type");
push @head,"known miRNA" if(exists $type{"known miRNA"});
push @head,"piRNA" if(exists $type{"piRNA"});
push @head,"rRNA" if(exists $type{"rRNA"});
push @head,"tRNA" if(exists $type{"tRNA"});
push @head,"snRNA" if(exists $type{"snRNA"});
push @head,"snoRNA" if(exists $type{"snoRNA"});
push @head,"repeat" if(exists $type{"repeat"});
push @head,"exon" if(exists $type{"exon"});
push @head,"intron" if(exists $type{"intron"});
push @head,"novo miRNA" if(exists $type{"novo miRNA"});
push @head,"unknown" if(exists $type{"unknown"});
my $head=join("\t",@head);

open RT,">$outdir/all_annotation_total_summary";
open RU,">$outdir/all_annotation_uniq_summary";
print RT "$head\n";
print RU "$head\n";

foreach my $sample(sort(keys %out)){
	my @total=($sample);
	my @uniq=($sample);
	push @uniq,$out{$sample}{"known miRNA"}{uniq}||0 if(exists $type{"known miRNA"});
	push @uniq,$out{$sample}{"piRNA"}{uniq}||0 if(exists $type{"piRNA"});
	push @uniq,$out{$sample}{"rRNA"}{uniq}||0 if(exists $type{"rRNA"});
	push @uniq,$out{$sample}{"tRNA"}{uniq}||0 if(exists $type{"tRNA"});
	push @uniq,$out{$sample}{"snRNA"}{uniq}||0 if(exists $type{"snRNA"});
	push @uniq,$out{$sample}{"snoRNA"}{uniq}||0 if(exists $type{"snoRNA"});
	push @uniq,$out{$sample}{"repeat"}{uniq}||0 if(exists $type{"repeat"});
	push @uniq,$out{$sample}{"exon"}{uniq}||0 if(exists $type{"exon"});
	push @uniq,$out{$sample}{"intron"}{uniq}||0 if(exists $type{"intron"});
	push @uniq,$out{$sample}{"novo miRNA"}{uniq}||0 if(exists $type{"novo miRNA"});
	push @uniq,$out{$sample}{"unknown"}{uniq}||0 if(exists $type{"unknown"});

	push @total,$out{$sample}{"known miRNA"}{total}||0 if(exists $type{"known miRNA"});
	push @total,$out{$sample}{"piRNA"}{total}||0 if(exists $type{"piRNA"});
	push @total,$out{$sample}{"rRNA"}{total}||0 if(exists $type{"rRNA"});
	push @total,$out{$sample}{"tRNA"}{total}||0 if(exists $type{"tRNA"});
	push @total,$out{$sample}{"snRNA"}{total}||0 if(exists $type{"snRNA"});
	push @total,$out{$sample}{"snoRNA"}{total}||0 if(exists $type{"snoRNA"});
	push @total,$out{$sample}{"repeat"}{total}||0 if(exists $type{"repeat"});
	push @total,$out{$sample}{"exon"}{total}||0 if(exists $type{"exon"});
	push @total,$out{$sample}{"intron"}{total}||0 if(exists $type{"intron"});
	push @total,$out{$sample}{"novo miRNA"}{total}||0 if(exists $type{"novo miRNA"});
	push @total,$out{$sample}{"unknown"}{total}||0 if(exists $type{"unknown"});
	
	my $total=join("\t",@total);
	my $uniq=join("\t",@uniq);
	print RT "$total\n";
	print RU "$uniq\n";
	
}
close R;
close RT;
close RU;
my $tmp="Rscript $Bin/sRNA_plot_all_annotation_result.R  $outdir/all_annotation_total_summary $outdir/composition_total\n\n";
$tmp.="Rscript $Bin/sRNA_plot_all_annotation_result.R  $outdir/all_annotation_uniq_summary $outdir/composition_uniq\n\n";
print "$tmp\n";
system($tmp);

