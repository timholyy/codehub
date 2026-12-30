#!/usr/bin/perl
use strict;
use warnings;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use Getopt::Long;
use threads;
use Data::Dumper;
use ScriptManager;

my($dOut, $annoDB, $gtf, $vcf, $t);
GetOptions(
	"h|?" =>\&USAGE,
	"o:s"=>\$dOut,
	"annoDB:s"=>\$annoDB,
	"gtf:s"=>\$gtf,
	"vcf:s"=>\$vcf,
	"t:i" =>\$t,
) or &USAGE;
&USAGE unless ($annoDB && $gtf && $vcf);
$dOut ||=".";
$t ||= 10;

mkdir $dOut unless (-d $dOut);
mkdir "$dOut/annovar" unless ( -d "$dOut/annovar");
#mkdir "$dOut/annovar/annoDB" unless ( -d "$dOut/annovar/annoDB");

#get all samples from vcf
open(VCF,"$vcf") or die $!;
my @samples;
while(<VCF>){
	chomp;
	next if(/^##/);
	if (m/^#CHR/i) {
		my @field=split(/\t/,$_);
		@field >=8 or die "Error: invalid record found in VCF4 file (at least 8 tab-delimited fields expected): <$_>\n";
		@samples=@field[9..$#field];
		last;	
	}
}
close VCF;

# Get gene id and gene name from gtf,
# because annovar result only contains gene id
my %gtf;
open GTF,$gtf or die $!;
while(<GTF>){
	next if /^#/;
	chomp;
	my @c = split /\t/;
	next unless $c[2] eq "gene";
	my ($gene_id)=$c[8] =~/gene_id \"(\S+)\"/;
	my ($gene_name)=$c[8] =~/gene_name \"(\S+)\"/;
	$gtf{$gene_id} = $gene_name || "-";
}
close GTF;

#prepare db for annovar
#my $cmd ="gtfToGenePred -genePredExt $gtf $dOut/annovar/annoDB/Anno_refGene.txt\n";
#$cmd .="perl $Bin/annovar/retrieve_seq_from_fasta.pl --format refGene --seqfile $fa $dOut/annovar/annoDB/Anno_refGene.txt --out $dOut/annovar/annoDB/Anno_refGeneMrna.fa\n";

# convert vcf to a format that annovar accepts
# using --keepindelref will record the position of indel in annovar result as its position in vcf, otherwise it will be its position in vcf minus 1 or plus 1
`perl $PATH_IN_ENV->{'convert2annovar.pl'} --allsample --keepindelref -format vcf4  $vcf -outfile $dOut/annovar/variants`;

# run annovar in multi-threads for samples
my $i = 0;
my %threads;
my %funcElement;
my %mutation;
open STAT_2 ,">$dOut/Mutation.stat";
print STAT_2 "Sample\tframeshift substitution\tnonframeshift substitution\tsynonymous SNV\tnonsynonymous SNV\tstopgain\tstoploss\tunknown\n";
close STAT_2;
foreach my $sample ( @samples) { 
	$i++;
	$threads{$sample} = threads->create( {'context' => 'list'}, \&runAnnovar, $sample);			

	# when the number of threads reach $t, block the main process, 
	# until all threads in %threads done
	if($i == $t ){
		map { 
			my @return = $threads{$_}->join(); #
			%funcElement = (%funcElement, %{$return[0]});
			$mutation{$_} = $return[1];
		} keys %threads;
		$i = 0;
		%threads = ();	
	}
} 
map { 
	my @return = $threads{$_}->join();
	%funcElement = (%funcElement, %{$return[0]});
	$mutation{$_} = $return[1];
} keys %threads;


# stat function element number of all variant position
my %eleStat;
my $totalNum;
foreach my $pos (keys %funcElement){
	$eleStat{$funcElement{$pos}{"element"}}++;
	$totalNum++;
}
open ELE, ">$dOut/funcElement.stat";
print ELE "Type\tCount\tPercent(%)\n";
foreach my $ele (keys %eleStat){
	print ELE join("\t", $ele, $eleStat{$ele}, int($eleStat{$ele}/$totalNum*10000)/100),"\n";
}
print ELE "Sum\t$totalNum\t100\n";
close ELE;
`Rscript $Bin/position_bar_plot.r $dOut/funcElement.stat $dOut`;


my %stat;
open VCF, $vcf or die $!;
open SNP,">$dOut/snp.xls";
open INDEL,">$dOut/indel.xls";
print SNP join("\t", "Chr", "Pos", "Ref", "Alt", "GeneID", "GeneName", "Element", (map {"$_\_Bases\t$_\_ReadNum\t$_\_Mutation"} @samples)),"\n";
print INDEL join("\t","Chr", "Pos","Ref", "Alt", "GeneID", "GeneName", "Element", (map{"$_\_Bases\t$_\_ReadNum\t$_\_Mutation"}@samples)),"\n";
while (<VCF>) {
	chomp $_;
	next if(/^$/);
	next if /^\#/;
	my ($chr, $pos, undef, $ref, $alt, undef, undef, undef, undef, @samplesInfo) = split /\t/;
	my @alt = split /,/, $alt;
	my @allGT = ($ref, @alt);

	my %genoType;
	my %allele;
	foreach my $i (0.. $#samplesInfo){
		my $info = $samplesInfo[$i];
		my $sample = $samples[$i];

		# GT: Genotype, like "0/1", "0" stands for reference bases, "." stands for not being sequenced, "1" stands for variant 1, "2" stands for variant 2 
		# RD: Depth of reference-supporting bases (reads1)
		# AD: Depth of variant-supporting bases (reads2)
		my ($GT, $RD, $AD) = (split /:/, $info)[0,4,5]; 
		my @GT = split /\//, $GT;

		# stat the homozygous and heterozygous allele number for sample
		if(grep {$_ ne "0" && $_ ne "." } @GT ){
			$allele{$sample}= $GT[0] ne $GT[1] ? "Hete" : "Homo";
		}
		
		$RD||=0;
		$AD||=0;
		$genoType{$sample}{"depth"} = $RD."/".$AD;
		# get genotype bases for this sample. If its genotype is ".", "." will be put in the result invariably
		$genoType{$sample}{"base"} = join("/", map {  /\d+/ ? $allGT[$_] : $_  } (split /\//, $GT));
	}

	my $str =  join("\t", $chr, $pos, $ref, $alt,
			$funcElement{"$chr\_$pos"}{"geneID"} || "-",
			$funcElement{"$chr\_$pos"}{"geneName"} || "-", 
			$funcElement{"$chr\_$pos"}{"element"} || "-",
			map { join("\t", $genoType{$_}{"base"}, $genoType{$_}{"depth"}, $mutation{$_}{"$chr\_$pos"} || "-") } @samples,
	)."\n";

	# if length of either reference bases or variant bases is over than 2, it is classified to indel, otherwise snp
	if(grep { length($_)>1 } ($ref, split /,/, $alt) ){
		print INDEL $str;
		map { $stat{"indel"}{$_}{$allele{$_}}++ if $allele{$_} } @samples;
	}else{
		print SNP $str;
		map { $stat{"snp"}{$_}{$allele{$_}}++ if $allele{$_} } @samples;
		map { $stat{"ts_tv"}{ join("/", sort($ref, $_) ) }++ } @alt; #stat the Ts/Tv of SNP
	}

}
close VCF;
close SNP;
close INDEL;

# print stat for snp and indel
open STAT,">$dOut/result.stat.txt";
print STAT "Snp:\nSample\tHomo\tHete\tTotal\n";
foreach my $sample (@samples) {
	$stat{"snp"}{$sample}{"Homo"} ||= 0;
	$stat{"snp"}{$sample}{"Hete"} ||=0;
	print STAT join("\t", $sample, $stat{"snp"}{$sample}{"Homo"}, $stat{"snp"}{$sample}{"Hete"}, $stat{"snp"}{$sample}{"Homo"}+$stat{"snp"}{$sample}{"Hete"}),"\n";
}

print STAT "\nIndel:\nSample\tHomo\tHete\tTotal\n";
foreach my $sample (@samples) {
	$stat{"indel"}{$sample}{"Homo"} ||= 0;
	$stat{"indel"}{$sample}{"Hete"} ||=0;
	print STAT join("\t", $sample, $stat{"indel"}{$sample}{"Homo"}, $stat{"indel"}{$sample}{"Hete"}, $stat{"indel"}{$sample}{"Homo"}+$stat{"indel"}{$sample}{"Hete"}),"\n";
}

# print stat for Ts/Tv
print STAT "\nTs/Tv:\nGenetype\tNumber\n";
foreach my $type (sort keys %{$stat{"ts_tv"}}) {
	print STAT $type, "\t", $stat{"ts_tv"}{$type}, "\n";
}
my $ts = (  $stat{"ts_tv"}{"C/T"} +  $stat{"ts_tv"}{"A/G"} ) || 0;
my $tv = (  $stat{"ts_tv"}{"A/T"} +  $stat{"ts_tv"}{"C/G"} +  $stat{"ts_tv"}{"A/C"} +  $stat{"ts_tv"}{"G/T"} ) || 0;
print STAT "Transition (Ts)\t", $ts, "\n";
print STAT "Transversion (Tv)\t", $tv, "\n";
print STAT "Ts/Tv ratio\t", $ts/$tv, "\n";

# snp, indel, Ts/Tv barplot
`Rscript $Bin/vcf_stat.r $dOut/result.stat.txt $dOut`;


#######################################
sub runAnnovar{ 
	my $sample = $_[0];

	# use annovar to annotate variants for sample
	`perl $PATH_IN_ENV->{'annotate_variation.pl'} -geneanno -buildver Anno $dOut/annovar/variants.$sample.avinput $annoDB --outfile $dOut/annovar/$sample`;

	# get function elements containing variants of this sample
	my %funcElemen;
	open IN,"$dOut/annovar/$sample.variant_function";
	my $lineNo;
	while(<IN>){
		chomp;
		$lineNo++;
		my($element, $genes, $chr, $start)=(split /\t/,$_)[0,1,2,3];

		my @genesInEle = split /;/, $genes;
		my @geneName;
		foreach my $geneInEle (@genesInEle){
			$geneInEle =~ s/\([^\(\)]+\)//g ;
			my @geneID = grep { $_ ne "NONE" } (split /,/, $geneInEle); # The gene id of intergenic may be NONE
			push @geneName, join(",", map { $gtf{$_} } @geneID );
		}
		$genes =~s/\([^\(\)]+\)//g if $genes !~ /\(dist=/; #remove (info) except (dist=num)
		$genes =~s/NONE\(dist=NONE\),//; # The gene id of intergenic may be NONE, it should be removed
		$genes =~s/,NONE\(dist=NONE\)//; # The gene id of intergenic may be NONE, it should be removed
		$funcElement{"$chr\_$start"}{"element"} = $element;
		$funcElement{"$chr\_$start"}{"geneID"} = $genes;
		$funcElement{"$chr\_$start"}{"geneName"} = join(";", @geneName);
	}
	close IN;
	#`sed -i '1i\\Genome_Region\tGeneID\tChr\tStart_Position\tEnd_Position\tRef\tAlt\tAllele\tQual\tDepth' $dOut/annovar/$sample.variant_function`;

	# get function mutations induced by variants of this sample
	my (%mutation, %stat);
	my $total=0;
	open(IN,"$dOut/annovar/$sample\.exonic\_variant_function");
	while(<IN>){
		chomp;
		my($mutation, $chr, $start)=(split /\t/,$_)[1,3,4];
		$mutation{"$chr\_$start"} = $mutation;
		$stat{$mutation}++;
		$total++;
	}
	close IN;
	#`sed -i '1i\\Row_Num\tFunction_Mutation\tVariant_Type\tChr\tStart_Position\tEnd_Position\tRef\tAlt\tAllele\tQual\tDepth' $dOut/annovar/$sample\.exonic\_variant_function`;


	my @mutationType = ("frameshift substitution", "nonframeshift substitution", "synonymous SNV", "nonsynonymous SNV", "stopgain", "stoploss", "unknown");
	# stat mutation for sample and plot
	open STAT,">$dOut/$sample.mutation.stat";
	open STAT_2,">>$dOut/Mutation.stat";
	print STAT_2 "$sample";
	print STAT "Type\tCount\tPercent(%)\n";
	$total||=1;
	foreach my $type (@mutationType){
		print STAT join("\t", $type, $stat{$type} || 0, int( ($stat{$type} || 0)/$total*10000 )/100 ),"\n";
		$stat{$type} ||= 0;
		print STAT_2 "\t$stat{$type}";
	}
	print STAT_2 "\n";
	close STAT_2;
	print STAT "Sum\t$total\t100\n";
	close STAT;	
	`Rscript $Bin/mutation_bar_plot.r $dOut/$sample.mutation.stat $dOut/$sample`;

	return \%funcElement, \%mutation;
}

sub USAGE {
	my $usage=<<"USAGE";
Usage:perl $0 -annoDB annoDB  -gtf reference.gtf -vcf file.vcf -o out_dir
Options:
	-annoDB <dir>	database directory of annovar, containing Anno_refGene.txt and Anno_refGeneMrna.fa, forced
	-gtf <file>	reference gtf file, forced
	-vcf <file>     vcf file,forced
	-o <dir>        output dir,forced
	-h      help

USAGE
		print $usage;
		exit;
}


