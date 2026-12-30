#!/usr/bin/perl-w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
my $BEGIN_TIME=time();

my ($out_dir,$in,$matchAnnot,$discard,$clstr);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "i:s"=>\$in,
	"matchAnnot:s"=>\$matchAnnot,
	"discard:s"=>\$discard,
	"clstr:s"=>\$clstr,
        );
&USAGE unless ($in && $matchAnnot && $discard && $clstr);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

open MA,$matchAnnot or die $!;
my %gene;
my %id;
my $g_num=0;
while(<MA>){
	chomp;
	next if /^Isoform/;
	my @c=split /\t/;
	if(! $gene{$c[2]}{"g_num"}){
		$g_num++;
		$gene{$c[2]}{"t_num"}=0;
	}
	$gene{$c[2]}{"g_num"} ||=$g_num;
	$gene{$c[2]}{"t_num"}++;
	$id{$c[0]}="c1_g".$gene{$c[2]}{"g_num"}."_i".$gene{$c[2]}{"t_num"}." ref_id=$c[2]";
}

open IN,$in or die $!;
open TR,">$out_dir/Trinity.fasta";
local $/=">";
my %unigene;
while(<IN>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	my ($name,$tama_id,undef)=split /\s+/,$id;
	my $seq=join "\n",@seq;
	if($id{$name}){
		my ($new_id,$ref_id)=split /\s/,$id{$name};
		print TR ">$new_id origin_id=$name $ref_id\n".join("\n",@seq),"\n";
		my ($g_id)=$new_id=~/(c\d+_g\d+)/;
		if(!$unigene{$g_id}{"seq"} || length $seq > length $unigene{$g_id}{"seq"}){
			$unigene{$g_id}{"seq"}=$seq;
			$unigene{$g_id}{"origin_id"}=$name;
		}
	}else{
		my ($g_id,$t_id)=split /\./,$tama_id;
	        if(! $gene{$g_id}{"g_num"}){
	                $g_num++;
	                $gene{$g_id}{"t_num"}=0;
	        }
	        $gene{$g_id}{"g_num"} ||=$g_num;
	        $gene{$g_id}{"t_num"}++;
		print TR ">c1_g".$gene{$g_id}{"g_num"}."\_i".$gene{$g_id}{"t_num"}." origin_id=$name tama_id=$tama_id\n".join("\n",@seq),"\n";
		my $unigene_id="c1_g".$gene{$g_id}{"g_num"};
		if(!$unigene{$unigene_id}{"seq"} || length $seq > length $unigene{$unigene_id}{"seq"}){
			$unigene{$unigene_id}{"seq"}=$seq;
			$unigene{$unigene_id}{"origin_id"}=$name;
		}
	}
}
close IN;

local $/=">Cluster";
open CLSTR,$clstr or die $!;
while(<CLSTR>){
        chomp;
	next if /^$/;
	my @lines=split /\n/;
	shift @lines;
	my ($rep_line)=grep /\*$/,@lines;
	my ($gene)=$rep_line=~/>(\w+)\//;
	if(! $gene{$gene}{"g_num"}){
        	$g_num++;
        	$gene{$gene}{"t_num"}=0;
        }
	$gene{$gene}{"g_num"} ||=$g_num;
	foreach my $line (@lines){
		my ($isoform)=$line=~/>(\w+)\//;
		#print $line."\t".$isoform."\n";
		$gene{$gene}{"t_num"}++;
		$id{$isoform}="c1_g".$gene{$gene}{"g_num"}."_i".$gene{$gene}{"t_num"};
	}
}
close CLSTR;

local $/=">";
open DISCARD,$discard or die $!;
while(<DISCARD>){
	chomp;
	next if /^$/;
	my ($id,@seq)=split /\n/;
	my $name=(split /\//,$id)[0];
	print TR ">".$id{$name}." origin_id=$id\n".join("\n",@seq),"\n";
	if($gene{$name}){
		my ($g_id)=$id{$name}=~/(c\d+_g\d+)/;
	        $unigene{$g_id}{"seq"}=join "\n",@seq;
	        $unigene{$g_id}{"origin_id"}=$id;
	}
}
close DISCARD;
close TR;

open UN,">$out_dir/Unigene.fa";
foreach my $unigene (sort keys %unigene) {
         print UN ">$unigene origin_id=".$unigene{$unigene}{"origin_id"}."\n".$unigene{$unigene}{"seq"},"\n";
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i in.fasta -matchAnnot matchAnnot_result -clstr discarded_unigene.fasta.clstr -discard discarded_unigene.fasta [-o outputdir]
Options:
        -i <file>	in.fasta
	-matchAnnot <file>	matchAnnot_result
	-clstr <file>	discarded_unigene.fasta.clstr
	-discard <file>	discarded_unigene.fasta
        -o <dir>        output directory, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}
