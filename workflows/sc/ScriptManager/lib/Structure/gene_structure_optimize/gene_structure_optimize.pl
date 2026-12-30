#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use File::Basename qw(basename);
use Getopt::Long;
use Cwd qw(abs_path);
my $BEGIN_TIME=time();

my ($out);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out,
);
&USAGE unless (@ARGV && $out);

my %opt;
foreach my $argv (@ARGV){
	open INFO,"$argv" or die $!;
	while(<INFO>){
		chomp;
		my @c=split /\t/;
		next if $c[0] eq "Isoform";
		next if $c[-1]==0;
		my ($chr,$istrand,$istart,$iend)=$c[1]=~/(\S+)\[([+-])\](\d+)-(\d+)/;
		my ($gstrand,$gstart,$gend)=$c[4]=~/\[([+-])\](\d+)-(\d+)/;
		if($istrand eq $gstrand){
			$opt{$c[2]}{"s_ext"}=$istart if( !$opt{$c[2]}{"s_ext"} && $istart < $gstart ) || ($opt{$c[2]}{"s_ext"} && $istart < $opt{$c[2]}{"s_ext"} );
			$opt{$c[2]}{"e_ext"}=$iend if (!$opt{$c[2]}{"e_ext"} && $iend > $gend ) || ($opt{$c[2]}{"e_ext"} && $iend > $opt{$c[2]}{"e_ext"} );
			$opt{$c[2]}{"name"}=$c[3];
			$opt{$c[2]}{"chr"}=$chr;
                	$opt{$c[2]}{"start"}=$gstart;
                	$opt{$c[2]}{"end"}=$gend;
                	$opt{$c[2]}{"strand"}=$gstrand;
		}
	}
	close INFO;
}

my %summary;
open OUT,">$out";
print OUT join("\t","GeneID","GeneName","Chr","Position","Strand","5'Extension","3'Extension"),"\n";
my @genes=sort { if($opt{$a}->{"chr"} =~/[A-Z]/ and $opt{$b}->{"chr"} =~/[A-Z]/){
			return ($opt{$a}->{"chr"} cmp $opt{$b}->{"chr"}
                            or $opt{$a}->{"start"} <=> $opt{$b}->{"start"}
                            or $opt{$a}->{"end"} <=> $opt{$b}->{"end"});
                 }elsif($opt{$a}->{"chr"} =~/[A-Z]/ and $opt{$b}->{"chr"} !~/[A-Z]/){
                        return (1
                            or $opt{$a}->{"start"} <=> $opt{$b}->{"start"}
                            or $opt{$a}->{"end"} <=> $opt{$b}->{"end"});
                 }elsif($opt{$a}->{"chr"} !~ /[A-Z]/ and $opt{$b}->{"chr"} =~/[A-Z]/){
                        return (-1
                            or $opt{$a}->{"start"} <=> $opt{$b}->{"start"}
                            or $opt{$a}->{"end"} <=> $opt{$b}->{"end"});
                 }else{  return ($opt{$a}->{"chr"} <=>  $opt{$b}->{"chr"}
			    or $opt{$a}->{"start"} <=> $opt{$b}->{"start"}
                	    or $opt{$a}->{"end"} <=> $opt{$b}->{"end"});
                        }} keys %opt;
foreach my $gene (@genes) {
	next unless $opt{$gene}{"s_ext"} or $opt{$gene}{"e_ext"};
	my $ext5;
	my $ext3;
	if($opt{$gene}{"strand"} eq "+"){
		$summary{$opt{$gene}{"chr"}}{"5'ext"}++ if $opt{$gene}{"s_ext"};
	        $summary{$opt{$gene}{"chr"}}{"3'ext"}++ if $opt{$gene}{"e_ext"};
		$ext5=$opt{$gene}{"s_ext"}?$opt{$gene}{"start"}."~".$opt{$gene}{"s_ext"}:"-";
		$ext3=$opt{$gene}{"e_ext"}?$opt{$gene}{"end"}."~".$opt{$gene}{"e_ext"}:"-";
	}elsif($opt{$gene}{"strand"} eq "-"){
		$summary{$opt{$gene}{"chr"}}{"5'ext"}++ if $opt{$gene}{"e_ext"};
                $summary{$opt{$gene}{"chr"}}{"3'ext"}++ if $opt{$gene}{"s_ext"};
		$ext5=$opt{$gene}{"e_ext"}?$opt{$gene}{"end"}."~".$opt{$gene}{"e_ext"}:"-";
		$ext3=$opt{$gene}{"s_ext"}?$opt{$gene}{"s_ext"}."~".$opt{$gene}{"start"}:"-";
	}
	print OUT join("\t",$gene,$opt{$gene}{"name"},
			$opt{$gene}{"chr"},$opt{$gene}{"start"}."~".$opt{$gene}{"end"},
			$opt{$gene}{"strand"},$ext5,$ext3),"\n";
}
close OUT;

open OUT1,">$out.summary";
print OUT1 "chr\t5'extesion\t3'extesion\n";
my ($total5,$total3);
foreach my $chr (sort keys %summary){
	$summary{$chr}{"5'ext"}=0 unless $summary{$chr}{"5'ext"};
	$summary{$chr}{"3'ext"}=0 unless $summary{$chr}{"3'ext"};
	$total5+=$summary{$chr}{"5'ext"};
	$total3+=$summary{$chr}{"3'ext"};
	print OUT1 $chr."\t".$summary{$chr}{"5'ext"}."\t".$summary{$chr}{"3'ext"},"\n";
}
print OUT1 "total\t$total5\t$total3\n";
close OUT1;

##########################################
# sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -o optimized.result sampleA/matchAnnot_result sampleB/matchAnnot_result
Description:Optimize gene scale
Options:
        -o <file>                outfile, forced
        -h|help help
USAGE
        print$usage;
        exit;
}
