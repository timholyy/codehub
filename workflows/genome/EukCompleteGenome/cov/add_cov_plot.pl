#!/usr/bin/perl
use strict;
use warnings;

if( $#ARGV <2){
	print "perl ~/Script/add_cov_plot.pl ref.fa r1.fq r2.fq\n";
	exit;
}
open(FA,$ARGV[0]);

my %hash;
my $id;
my @array;
while (<FA>) {
	chomp;
	if (/^>/){
		($id)=$_=~/^>(\S+)/;
		push(@array,$id);
		$hash{$id}{seq}="";
	} else {
        $_=~tr/atcgn/ATCGN/;
		$hash{$id}{seq}.=$_;
	}
}
close(FA);
my $R1=get_realpath($ARGV[1]);
my $R2=get_realpath($ARGV[2]);
my $name=$ARGV[3];
#my ($name)=$ARGV[0]=~/(\S+)\.f[^\.]+/;

#mapping-Depth
if( !(-e "depth_${name}" ) ){
	`bwa index $ARGV[0]`;
	`bwa mem -t 10 $ARGV[0] $R1 $R2 | samtools view -Sbu - | samtools sort - -T ${name}.sort  -@ 10 -o ${name}.RawSorted.bam`;
	`samtools depth -a -d 0 ${name}.RawSorted.bam >depth_${name}`;
}


#count depth and split depthfile by contig
my %depth;
my $key="XXXXXX";
open(DEPTH,"depth_${name}");
open(OUT,">depth_stat");
open(OUT_FA,">${name}_cov.fasta");
`mkdir -p covplot_${name}`;
while(<DEPTH>){
	chomp;
	my @array2=split(/\t/,$_);
	$depth{$array2[0]}{"count"}++;
	$depth{$array2[0]}{"sum"}+=$array2[2];
	if($array2[0] ne $key){
		open(OUT_DEPTH,">covplot_${name}/depth_$array2[0]");
		print OUT_DEPTH "$array2[1]\t$array2[2]\n";
	}else{
		print OUT_DEPTH "$array2[1]\t$array2[2]\n";
	}
	$key=$array2[0];
}

foreach my $x (sort{ length($hash{$b}{seq}) <=> length($hash{$a}{seq}) }keys %hash){
	my $len=length($hash{$x}{seq});
	my $covdep=$depth{$x}{"sum"}/$len;
	print OUT_FA ">${x}_Len:${len}_Cov:$covdep\n";
	print OUT_FA "$hash{$x}{seq}\n";
	print OUT "${x}_Len:${len}_Cov:$covdep\t$len\t$covdep\n";
}

#plot
chdir "covplot_${name}";
foreach my $x (@array){
	print "#Rscript /PERSONALBIO/Work/Genome/G08/Script/R/coverage.r depth_${x} ${x}\n";
	`Rscript /PERSONALBIO/work/genome/g00/Script_project/OnlyAnalyze/coverage.r depth_${x} ${x}`;
}


#------------------SUB--------------------
sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}

