#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use POSIX;
use FindBin qw($Bin);
my $BEGIN_TIME=time();

my ($outdir,$ref_fa,$chr_length,$gtf,$prefix,$length);
GetOptions(
    "help|?" =>\&USAGE,
    "i:s"=>\$ref_fa,
	"chr:s"=>\$chr_length,
    "p:s"=>\$prefix,
    "len:s"=>\$length,
    "o:s"=>\$outdir,
    "gtf:s"=>\$gtf,
);

$length||=300000000;
$outdir ||=".";
$prefix ||="reference";
mkdir $outdir unless (-d $outdir);
&USAGE unless ( $chr_length and  $ref_fa and $gtf);

my $new_gtf = "$outdir/$prefix.split.gtf";
my $new_fa = "$outdir/$prefix.split.fa";

# 确定新染色体坐标；避免将基因拆在两条染色体
my %split_chr;

print "Start at ".localtime()."\n";
print "Step1: read file $chr_length and Generate new coordinates...\n";
open OUT,">$outdir/new_chr.bed" || die $!;
open IN,$chr_length || die $!;
while(<IN>){
    chomp;
    next if /^\s*$/;
    my ($chr,$length_total)= (split /\t/)[0,1];
    # 小于拆分长度的不需要拆分
    if($length_total <= $length){
    	print OUT join("\t",$chr,0,$length_total,$chr,0,$length_total)."\n";
        next;
    }
    # 大于拆分的判断拆分位点是否位于基因区；如果在基因区；则将区间扩大直至位点在基因间区；
    my $n=1;
    while(1){
        if($n==1){
            $split_chr{$chr}{$n}{"start"}=($n-1)*$length+1;
        }
        my $nor_end=$n*$length;
        my $check=`awk 'BEGIN{FS=OFS="\t"}\$1=="$chr"&&\$3=="gene"{if(\$4<=$nor_end && \$5>=$nor_end)print \$5}' $gtf |sort -nr | head -1`;        
        if($check ne ""){
            $nor_end=$check+1
        }
        if($nor_end>$length_total){
            $split_chr{$chr}{$n}{"end"}=$length_total;
            last if($nor_end>$length_total);
        }else{
            $split_chr{$chr}{$n}{"end"}=$nor_end;
            $split_chr{$chr}{$n+1}{"start"}=$nor_end+1;
        }
        $n+=1;
    }  
}
close IN;

# 生成新染色体bed

foreach my $c (sort { $a cmp $b } keys %split_chr){
    foreach my $i(sort {$a <=> $b} keys %{$split_chr{$c}}){
       	print OUT join("\t",$c,$split_chr{$c}{$i}{"start"}-1,$split_chr{$c}{$i}{"end"},"$c.$i",0,$split_chr{$c}{$i}{"end"}-$split_chr{$c}{$i}{"start"}+1)."\n";
	}
}
close OUT;



# 调用bedtools提取新染色体序列
print "Step2: bedtools getfasta -fi $ref_fa -bed $outdir/new_chr.bed -name |sed '/^>/s/::/ /'|fold -w 80 > $new_fa\n";
`bedtools getfasta -fi $ref_fa -bed $outdir/new_chr.bed -name |sed '/^>/s/::/ /'|fold -w 80 > $new_fa `;

# 修改gtf为新染色体的坐标
print "Step3: Generate new coordinates of gff or gtf file \n";
open IN,$gtf || die $!;
open OUT,">$new_gtf" || die $!;
while(<IN>){
    chomp;
    next if(/^\s*$/ || /^#/);
    my @line=split/\t/;
    my ($chr,$start,$end)=@line[0,3,4];
    if(! $split_chr{$chr}){
        print OUT "$_\n";
        next;
    }
    my $n=floor($start/$length)+1;
    my ($new_start,$new_end,$new_chr);
    if($start >= $split_chr{$chr}{$n}{"start"}){
        $new_start=$start-$split_chr{$chr}{$n}{"start"}+1;
        $new_end=$end-$split_chr{$chr}{$n}{"start"}+1;
        $new_chr="$chr.$n";    
    }else{
        $new_start=$start-$split_chr{$chr}{$n-1}{"start"}+1;
        $new_end=$end-$split_chr{$chr}{$n-1}{"start"}+1;
		$n-=1;
        $new_chr="$chr.$n";
    }
    print OUT join("\t",$new_chr,@line[1,2],$new_start,$new_end,@line[5..8])."\n";
}
close IN;
close OUT;

print "\n[Done] at ".localtime()."\n";

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0  -i ref.fa -o outdir -len 500000000 -gtf ref.gtf -p prefix  
Description:split long chr genome
Options:
    -i <file>   reference fasta file, forced
    -chr <file> length of chr, forced
    -o <dir>    output dir, optional, default ./
    -len <string>	split chr length default 300000000
    -gtf <file> reference gtf file, forced
    -p <file> output file prefix , default reference
    -h|help help

USAGE
        print$usage;
        exit;
}




