#!/usr/bin/perl -w
use strict;
use Cwd;
#use FindBin qw/$Bin/;
my $input;
my @a;
my %hash;
my $inpu;
my $script_name = $0;
my $Bin="/PERSONALBIO/work/genome/g01/database/Fungi/CAZY";
my $rsc=$Bin;

my $arg;
my $in;
my $out;
my $eva1 = 1e-5;
my $eva2 = 1e-3;
my $cov = 0.3;
my $cpu = 6;

while($arg = shift){
    if    ($arg eq "-h" ) { usage(); }
    elsif ($arg eq "-i" ) { $in = shift; }
    elsif ($arg eq "-o" ) { $out = shift; }
    elsif ($arg eq "-e1") { $eva1 = shift; }
    elsif ($arg eq "-e2") { $eva2 = shift; }
    elsif ($arg eq "-c") { $cov = shift; }
    elsif ($arg eq "-a") { $cpu = shift; }
}

($in and $out) || usage();

unless($out=~/^\//){
    my $outdir = getcwd;
    $out = "$outdir/$out";
}

my $hmmout = $out . ".dbCAN.hmmscan.out";
my $db = "$rsc/db/dbCAN-fam-HMMs.txt.v6";
print STDERR "\nHmmscan $in against dbCAN ...\n\n";
system("/PERSONALBIO/work/genome/g00/software/biosoftware/hmmer/hmmer-3.3.2/src/hmmscan --cpu $cpu -o $hmmout $db $in");

print STDERR "Parsing annotation result ...\n\n";

open IN,"$rsc/class_definition.txt" or die "read $rsc/class_definition.txt: $!\n";
<IN>;
my (@clas,%def);
while(<IN>){
    chomp;
    my @list=split /\t/;
    $def{$list[0]}=$list[1];
    push @clas,$list[0];
}
close IN;

open IN,"$rsc/all.hmm.ps.len" or die "read $rsc/all.hmm.ps.len: $!\n";
my %len;
while(<IN>){
    chomp;
    my @list=split /\t/;
    $len{$list[0]}=$list[1];
}
close IN;

open O1,">$out.cazy.parse.out" or die "write $out.cazy.parse.out: $!\n";
open O2,">$out.cazy.parse.anno.xls" or die "write $out.cazy.parse.anno.xls: $!\n";
print O1 "Gene\tFamily\tFamily_start\tFamily_end\tGene_start\tGene_end\tEvalue\tCovered_fraction\n";
print O2 "Gene\tFamily\tEvalue\tCovered_fraction\tClass\tClass_definition\n";
open IN,$hmmout or die "read $hmmout: $!\n";
my (@blo,%evalue,%li1,%li2);
while(<IN>){
    if(/^\/\//){
	my $x=join("",@blo);
	my ($q)=($x=~/^Query:\s+(\S+)/m);
	while($x=~/^>> (\S+.*?\n\n)/msg){
	    my $a=$&;
	    my @c=split(/\n+/,$a);
	    $c[0]=~s/>> //;
	    $c[0]=~s/\s+$//;
	    for(my $i=3;$i<=$#c;$i++){
		my @d=split(/\s+/,$c[$i]);
		if(!exists $len{$c[0]}){
		    print STDERR "Error: not exists the length of $c[0] in file $rsc/all.hmm.ps.len\n";
		    exit;
		}
		my $covf=($d[8]-$d[7])/$len{$c[0]};
		my $alen=$d[11]-$d[10];
		my $fam=$c[0];
		$fam=~s/\.hmm$//;
		if($fam ne "dockerin" and $fam ne "cohesin" and $fam ne "SLH" and (($alen > 80 and $d[6] < $eva1 and $covf > $cov) or ($alen <= 80 and $d[6] < $eva2 and $covf > $cov))){
		    my $class=(split /\d/,$fam)[0];
		    if((!exists $evalue{$q}) or $d[6] < $evalue{$q}){
			$evalue{$q}=$d[6];
			$li1{$q}="$q\t$fam\t$d[7]\t$d[8]\t$d[10]\t$d[11]\t$d[6]\t$covf\n";
			if(!exists $def{$class}){
			    print STDERR "Error: not exists the definition of $class in file $rsc/class_definition.txt\n";
			    exit;
			}
			$li2{$q}="$q\t$fam\t$d[6]\t$covf\t$class\t$def{$class}\n";
		    }
		}else{
		    next;
		}
	    }
	}
	@blo=();
    }else{
	push(@blo,$_);
    }
}
foreach(sort keys %li1){
    print O1 $li1{$_};
}
my (%fc,%fl,%cc,%cl);
foreach(sort keys %li2){
    print O2 $li2{$_};
    chomp($li2{$_});
    my @list=split /\t/,$li2{$_};
    $fc{$list[1]}++;
    $fl{$list[1]}.="$list[0],";
    $cc{$list[4]}++;
    $cl{$list[4]}.="$list[0],";
}
close O1;
close O2;
close IN;
open Fam,"$Bin/FamInfo.txt" or die "$!\n";
open O2,"$out.cazy.parse.anno.xls" or die "$!\n";
open O3,">$out.cazy.parse.anno.1.xls" or die "write $out.cazy.parse.anno.1.xls: $!\n";
while ($input=<Fam>){
chomp $input;
@a=split(/\t+/,$input);
$hash{$a[0]}=$a[-1];
}
while ($inpu=<O2>){
chomp $inpu;
@a=split (/\t+/,$inpu);
print O3"$a[0]\t$a[1]\t$a[2]\t$a[3]\t$a[4]\t$a[5]\t$hash{$a[1]}\n";
}
close Fam;
close O2;
close O3;
`rm $out.cazy.parse.anno.xls`;
`mv $out.cazy.parse.anno.1.xls $out.cazy.parse.anno.xls`;

open O1,">$out.cazy.family.stat.xls" or die "write $out.cazy.family.stat.xls: $!\n";
open O2,">$out.cazy.class.stat.xls" or die "write $out.cazy.class.stat.xls: $!\n";
print O1 "Family\tGenes_Count\tGenes_List\tClass\tClass_Definition\n";
print O2 "Class\tGenes_Count\tGenes_List\tClass_Definition\n";
foreach(sort keys %fc){
    my $class=(split /\d/,$_)[0];
    $fl{$_}=~s/,$//;
    print O1 "$_\t$fc{$_}\t$fl{$_}\t$class\t$def{$class}\n";
}
foreach(@clas){
    if(!exists $cc{$_}){
	$cc{$_}=0;
	$cl{$_}="-";
    }
    $cl{$_}=~s/,$//;
    print O2 "$_\t$cc{$_}\t$cl{$_}\t$def{$_}\n";
}
close O1;
close O2;

print STDERR "Finished\n\n";
system "python /PERSONALBIO/work/genome/g01/database/Fungi/CAZY/CAZy_plot.py";
system "Rscript /PERSONALBIO/work/genome/g01/database/Fungi/CAZY/CAZy_plot.R cazy_draw";

sub usage
{
    print <<EOD;
Usage: perl $script_name options
    -i input file (protein fasta), required
    -o output prefix, required
    -e1 use evalue < this value when alignment length > 80aa, default $eva1
    -e2 use evalue < this value when alignment length <= 80aa, default $eva2
    -c use covered fraction of CAZy Family > this value, default $cov
    -a number of processors to use, default $cpu
    -h print this help

EOD
exit;
}
