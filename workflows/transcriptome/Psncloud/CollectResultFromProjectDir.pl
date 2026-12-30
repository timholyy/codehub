#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use IniHash;
use lib $Bin.'/src';

use ParseDirTree;

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--input', '-i', required => 1, type => "Scalar", help => "input file or directory");
$arguments -> add_arg('--output', '-o', required => 1, type => "Scalar", help => "output file or directory ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################

my $directory_structure="$Bin/src/refmRNA/upload.dir.tree.txt";

my $indir=$opt->input;
my $out_dir=$opt->output;
my $origin_dir="$out_dir/results_origin";


my %hash=&ParseDirTree::TreeToHash($directory_structure);

my @paths=&ParseDirTree::joinPath(\%hash,$out_dir);

&ParseDirTree::makedir(@paths);

my $conf_dir=$out_dir."/conf";
mkdir $conf_dir unless -d $conf_dir;

#read project conf

my $ref_ini=$indir."/config/refCfg.ini";
my $project_ini=$indir."/config/config.ini";


my $cfg=read_ini($project_ini);
my $ref=read_ini($ref_ini);
$ref=$ref->{""};


my @samples=scalar2array( $cfg->{'Global'}{'samples'} );
my @contrasts=scalar2array( $cfg->{'Global'}{'mRNAContrast'} );


#copy file to out_dir/

#2.1_mapSummary
`cp $indir/04_MapQC/map_stat/map_stat.txt $origin_dir/2_mapStat/2.1_mapSummary/mapSummary.xls`;


#3.1_geneBodyCoverage
my $infileString=join(' ', map {"$indir/04_MapQC/geneBody_coverage/$_.geneBodyCoverage.r"} @samples);
`python $Bin/src/refmRNA/zhangxq/3.1_geneBodyCoverage_analysis.py $origin_dir/3_mapQC/3.1_geneBodyCoverage/data.json $infileString`;

#3.2_saturation
map {`cp $indir/04_MapQC/RPKM_saturation/$_.saturation.png $origin_dir/3_mapQC/3.2_saturation/`;
	 `cp $indir/04_MapQC/RPKM_saturation/$_.saturation.pdf $origin_dir/3_mapQC/3.2_saturation/`
} @samples;

#3.3_readDistribution
$infileString=join(' ', map {"$indir/04_MapQC/read_distribution/$_.read_distribution"} @samples);
`python $Bin/src/refmRNA/zhangxq/3.3_readDistribution_analysis.py $origin_dir/3_mapQC/3.3_readDistribution/data.json $infileString`;
map {`cp $indir/04_MapQC/mappedReadsDepth/$_.mapped_reads_depth.pdf $origin_dir/3_mapQC/3.3_readDistribution/`} @samples;


#4.4

`Rscript $Bin/src/refmRNA/luoyj/4_expression/4.4_fpkmDensity/density2json.r -i $indir/05_Expression/fpkm -o $origin_dir/4_expression/4.4_fpkmDensity/`;

#5.9 
`cp $indir/06_DEG/exonDEXSeq/all.exonDEXSeq.tar.gz $origin_dir/5_diffExp/5.9_exonDEXSeq/all.exonDEXSeq.tar.gz `;

#7.1
`cp $indir/08_Structure/Transcript/all.gtf.gz $origin_dir/7_structure/7.1_transcript/ && cp 08_Structure/Transcript/all.gtf.gz $origin_dir/7_structure/7.1_transcript/`;

#7.2
`Rscript $Bin/src/refmRNA/luoyj/7_structure/7.2_newTranscript/newtrans2json.r -n $indir/08_Structure/newTranscriptAnnotation/newTranscript.stat.txt -s $indir/08_Structure/newTranscriptAnnotation/annotation.summary.xls -o $origin_dir/7_structure/7.2_newTranscript/`;



# run copy script
`sh $Bin/src/refmRNA/copyfile.sh $indir $origin_dir  $conf_dir `;
`cp $indir/config/map.tsv $out_dir/input `;

#make tmp dir to stone conf


#4.6_PCA
open (OUT,">$conf_dir/4.6_PCA_plot_default.conf") or die $!;
print OUT PCA();
close OUT;


#5.2
`perl $Bin/src/refmRNA/config.pl -c diffStats -indir $origin_dir/5_diffExp/5.1_diffExp/ -Annotation $ref->{Annotation} -outdir $origin_dir/5_diffExp/5.2_diffStats/  -O $conf_dir`;

#5.3
`perl $Bin/src/refmRNA/config.pl -c V_MA -indir $origin_dir/5_diffExp/5.2_diffStats/  -outdir $origin_dir/5_diffExp/5.3_volcano/  -O $conf_dir`;

#5.7
`perl $Bin/src/refmRNA/config.pl -c circos -cytoBand $ref->{cytoBand} -indir $origin_dir/5_diffExp/5.2_diffStats/ -outdir $origin_dir/5_diffExp/5.7_genomeCircos -O $conf_dir`;

#5.6_venn
open (OUT,">$conf_dir/5.6_venn_analysis_default.conf") or die $!;
print OUT VENN();
close OUT;

#

&create_conf($indir,$origin_dir,$conf_dir);

##run cloud script 

#5.8
`python $Bin/src/refmRNA/luoyj/5_diffExp/5.8_PPI/5.8_PPI_analysis.py $conf_dir/5.8_PPI_analysis_default.conf`;


#7.4
`python $Bin/src/refmRNA/luoyj/7_structure/7.4_diffAS/diffASTojson.py -i $origin_dir/7_structure/7.4_diffAS -o $origin_dir/7_structure/7.4_diffAS`;





###############################################################################
sub read_ini{
	return ReadINI($_[0], {allowmultiple=>1,case=>"sensitive"});
}

sub scalar2array{
	my @array;
	if(ref($_[0]) eq "ARRAY"){
		@array=@{$_[0]};
	}elsif($_[0] && !ref($_[0])){
		push @array,$_[0];
	}
	return @array;
}


sub create_conf{
	my ($indir,$outdir,$tmpdir)=@_;
	my $conf="";
####4.1 expression
	$conf=<<"CONF";
{
    \"input\" : \"$indir/05_Expression/picture/matrix\",
    \"map\" : \"$indir/config/map.tsv\", 
    \"output\" : \"$outdir/4_expression/4.1_expression/\" 
}
CONF
	&writeToFile($conf,"$tmpdir/4.1_expression_plot.conf");
	
####4.2_fpkmDistribution
	$conf=<<"CONF";
{
	\"input\" : \"$indir/05_Expression/picture/expression.rangecount.txt\",
	\"output\" : \"$outdir/4_expression/4.1_expression/\"
}
CONF
	&writeToFile($conf,"$tmpdir/4.2_fpkmDistribution_plot.conf");

####5.5_trend
	$conf=<<"CONF";
DE_dir <- \"$indir/06_DEG/DESeq_Results/\"
outdir <- \"$outdir/5_diffExp/5.5_trend/\"
fpkm <- \"$indir/05_Expression/fpkm\"
map <- \"$indir/config/map.tsv\"
# params
## scale
### c("none", "log10", "row")
scale <- \"row\"
## data_processing
### c("T", "F", )
data_processing <- \"F\"
## subcluster
### ~[2, 20] & integer
subcluster <- 9
## clustering_distance
### c("euclidean",  "manhattan")
clustering_distance <- \"euclidean\"
## clustering_method
### c("complete", "average", "single",)
clustering_method <- \"complete\"

CONF
	&writeToFile($conf,"$tmpdir/5.5_trend_analysis.conf");


####5.8_PPI
	$conf=<<"CONF";
{
    \"indir\":\"$outdir/5_diffExp/5.2_diffStats\",
    \"ppi\":\"$ref->{ppi}\",
    \"score\":\"0.95\",
    \"outdir\":\"$outdir/5_diffExp/5.8_PPI\"
}
CONF
	&writeToFile($conf,"$tmpdir/5.8_PPI_analysis_default.conf");



####8.1_SNP
	$conf=<<"CONF";
{
	\"snp\" : \"$indir/08_Structure/SNP/snp.stat.txt\",
	\"mutation\":\"$indir/08_Structure/SNP/Mutation.stat\",
	\"output\" : \"$outdir/8_variantions/8.1_SNP/\"
}
CONF
	&writeToFile($conf,"$tmpdir/8.1_SNP_plot.conf");

####8.2_InDel
	$conf=<<"CONF";
{
	\"input\"  : \"$indir/08_Structure/SNP/indel.stat.txt\",
	\"output\" : \"$outdir/8_variantions/8.2_InDel/\"
}
CONF
	&writeToFile($conf,"$tmpdir/8.2_InDel_plot.conf");

####8.3_annova
	$conf=<<"CONF";
{
	\"input\" : \"$indir/08_Structure/SNP/funcElement.stat\",
	\"output\" : \"$outdir/8_variantions/8.3_annovar/\"
}
CONF
	&writeToFile($conf,"$tmpdir/8.3_annovar_plot.conf");
####8.4_variantionStat
	$conf=<<"CONF";
{
	\"input\" : \"$indir/08_Structure/SNP/variantionStat.xls\",
	\"output\" : \"$outdir/8_variantions/8.4_variantionStat/\"
}
CONF
	&writeToFile($conf,"$tmpdir/8.4_variantionStat_plot.conf");


}

sub writeToFile{
	my ($string,$file)=@_;
	print $file,"\n";
	open OUT,">".$file or die $!;
	print OUT $string,"\n";
	close OUT;
}

sub PCA {
	my $PCA=<<"CONF";
## I/O
map <- "example/input/map.tsv"
input <- "example/input/fpkm.xls"
output <- "example/output"

##number of genes for estimate pc values
topN <- "500"

# ellipse参数 (一组内大于3个点才能做出ellipse)
## The type of ellipse. 
## The default "t" assumes a multivariate t-distribution, 
## and "norm" assumes a multivariate normal distribution. 
## "euclid" draws a circle with the radius equal to level, 
## representing the euclidean distance from the center.
### c("t", "norm", "euclid")
type <- "t";

## The confidence level at which to draw an ellipse
### ~(0, 1)
c_level <- 0.95;

## The number of segments to be used in drawing the ellipse
### ~(3, inf)
CONF
	return $PCA;
}

sub VENN {
	my $pair;
	my $deseqString=join(',', map {$pair=$_; $pair=~s/,/_vs_/; "\"example/input/$pair.DESeq.xls\""} @contrasts);
	my $VENN=<<"CONF";
input <- c($deseqString)
output <- "example/output"

CONF
	return $VENN;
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

sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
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
