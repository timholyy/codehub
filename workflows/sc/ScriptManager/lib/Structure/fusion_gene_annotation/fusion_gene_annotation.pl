#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename;
use FindBin qw($Bin $Script);
my ($gtf, $fa,$bam, $hrds, $out_dir);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "gtf:s"=>\$gtf,
	"fa:s"=>\$fa,
	"hrds:s"=>\$hrds,
	"bam:s"=>\$bam,
);
&USAGE unless ($gtf && $fa && $bam && $hrds);
$out_dir||=".";
mkdir $out_dir unless(-d $out_dir);

my ($bamName, $path, $suffix)=fileparse($bam, (".bam"));
`$PATH_IN_ENV->{'samtools'} view -h $bam > $path/$bamName.sam && $PATH_IN_ENV->{'fusion_finder.py'} --input $fa -s $path/$bamName.sam -o $out_dir/fusion`;

open FA,"$out_dir/fusion.rep.fa" or die $!;
my %ids;
while(<FA>){
        next if !/^>/;
        chomp;
        my ($pos,$id)=(split /\|/)[1,2];
	$id =~s/\s+.+//;
        $ids{$id}=$pos;
	
}
close FA;

open SAM,"$path/$bamName.sam" or die $!;
open OUT,">$out_dir/fusion.sam";
while(<SAM>){
        print OUT if /^@/;
        next if /^@/;
        my $sam_id=(split /\t/)[0];
        print OUT if $ids{$sam_id};
}
close SAM;
close OUT;

### run matchAnnot ###
`sort -k 3,3 -k 4,4n $out_dir/fusion.sam | $PATH_IN_ENV->{'matchAnnot'} --gtf $gtf --out $out_dir`;

### choose best hit and summary ###
open RESULT,"$out_dir/matchAnnot_result";
my %fusion;
while(<RESULT>){
	chomp;
	next if (/^$/);
	next if /Isoform/;
	my @c = split /\t/;
	my $id=$c[0];
	my ($chr,$strand,$start,$end)=$c[1]=~/(\S+)\[([+-])\](\d+)-(\d+)/;
	my ($gstart)=$c[4]=~/\S+\[[+-]\](\d+)-\d+/;

	my ($fusion1_chr,$fusion1_start,$fusion1_end,$fusion2_chr,$fusion2_start,$fusion2_end)=$ids{$id}=~/(\S+):(\d+)-(\d+)\(.\)\+(\S+):(\d+)-(\d+)\(.\)/;
	my $fusion_part;
	if($fusion1_chr eq $chr && $fusion1_start==$start-1 && $fusion1_end==$end){
		$fusion_part=1;
	}elsif($fusion2_chr eq $chr && $fusion2_start==$start-1 && $fusion2_end==$end){
                $fusion_part=2;
	}
	$fusion{$id}{$fusion_part}{"trans_id"}=$c[5];
	$fusion{$id}{$fusion_part}{"trans_name"}=$c[6];
	$fusion{$id}{$fusion_part}{"score"}=$c[7];
	$fusion{$id}{"pos"}=$ids{$id};
	$fusion{$id}{$fusion_part}{"chr"}=$chr;
	$fusion{$id}{$fusion_part}{"gstart"}=$gstart;
	$fusion{$id}{$fusion_part}{"gene"}=$c[2];
}
close RESULT;

my $fusion1=0;
my $fusion2=0;
my $fusionboth=0;
my $fusion0=0;
my $total=0;
open TABLE,">$out_dir/fusion_info.xls";
print TABLE join("\t","Isoform","Position","Part1_transid","Part1_transname","Part1_score","Part2_transid","Part2_transname","Part2_score"),"\n";
open PREP,">$out_dir/fusion_circos_prep";
print PREP join("\t","isoform","chr","start","gene","score"),"\n";
foreach my $id (sort {$a cmp $b}keys %fusion){
	if($fusion{$id}{"1"}{"trans_id"} and !$fusion{$id}{"2"}{"trans_id"}){
		$fusion1++;
	}elsif(!$fusion{$id}{"1"}{"trans_id"} and $fusion{$id}{"2"}{"trans_id"}){
                $fusion2++;
        }elsif(!$fusion{$id}{"1"}{"trans_id"} and !$fusion{$id}{"2"}{"trans_id"}){
                $fusion0++;
        }else{	$fusionboth++;}
	$total++;
	print TABLE join("\t",$id,
			$fusion{$id}{"pos"},
			$fusion{$id}{"1"}{"trans_id"} || "-",
			$fusion{$id}{"1"}{"trans_name"} || "-",
			(exists $fusion{$id}{"1"}{"score"})?$fusion{$id}{"1"}{"score"}:"-",
			$fusion{$id}{"2"}{"trans_id"} || "-",
			$fusion{$id}{"2"}{"trans_name"} || "-",
			(exists $fusion{$id}{"2"}{"score"})?$fusion{$id}{"2"}{"score"}:"-"),"\n";

	$fusion{$id}{"1"}{"gene"} ||="-";
        $fusion{$id}{"2"}{"gene"} ||="-";
	if($fusion{$id}{"1"}{"gene"} ne "-" and $fusion{$id}{"2"}{"gene"} ne "-"){
                print PREP join("\t",$id,$fusion{$id}{"1"}{"chr"},$fusion{$id}{"1"}{"gstart"},$fusion{$id}{"1"}{"gene"},$fusion{$id}{"1"}{"score"}),"\n";
                print PREP join("\t",$id,$fusion{$id}{"2"}{"chr"},$fusion{$id}{"2"}{"gstart"},$fusion{$id}{"2"}{"gene"},$fusion{$id}{"2"}{"score"}),"\n";
        }
}
close TABLE;
close PREP;

open SUM,">$out_dir/fusion_summary.txt";
print SUM join("\t","part1 annotated","part2 annotated","both annotated","none annotated","total"),"\n";
print SUM join("\t",$fusion1,$fusion2,$fusionboth,$fusion0,$total),"\n";
close SUM;

`Rscript $Bin/fusion_circle.r $out_dir/fusion_circos_prep $hrds $out_dir`;
##########################################
## sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -fa fusion.rep.fa -gtf refgenome.gtf -bam bamfile -hrds hrds.txt [-o outdir]
Options:
        -gtf <file>     annotation gtf file of reference genome, forecd
	-fa <file>	fusion.rep.fa,result of fusion_finder.py,forecd
	-bam <file>	input bam file, forced
	-hrds <file>	hrds file, forced
	-o <dir>	outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
