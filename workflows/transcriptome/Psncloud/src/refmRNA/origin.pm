package refmRNA::origin;
use Exporter 'import';
use Data::Dumper;
use Carp;
#use FindBin qw($Bin $Script);
use IPC::Run qw( start pump finish );
use utf8;
use Encode;

our @ISA = qw(Exporter);
our @EXPORT = qw( );

our $package_path=$INC{"refmRNA/origin.pm" };

$package_path=~s/origin.pm$//;

our @process=(
	{
		"1.1_rawSummary"=>sub {   #1.2_cleanSummary is conbind in this capture
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				print "sh $refmRNA::origin::package_path/1_rawDataQC/Capter1_pre.sh $cfg->{project}/ $orginDir $confDir \n";	
				`sh $refmRNA::origin::package_path/1_rawDataQC/Capter1_pre.sh $cfg->{project}/ $orginDir $confDir `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"1.3_perBaseQuality"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`python $refmRNA::origin::package_path/1_rawDataQC/per_base_quality.py $inputDir/group.tsv  $confDir $orginDir/1_rawDataQC/1.3_perBaseQuality/data.json `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"1.4_perBaseSeqContent"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`python $refmRNA::origin::package_path/1_rawDataQC/per_base_sequence_content.py $inputDir/group.tsv  $confDir $orginDir/1_rawDataQC/1.4_perBaseSeqContent/data.json `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"1.5_perSeqQuality"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`python $refmRNA::origin::package_path/1_rawDataQC/per_sequence_quality_scores.py $inputDir/group.tsv  $confDir $orginDir/1_rawDataQC/1.5_perSeqQuality/data.json `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"2.1_mapSummary"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @samples=@{ $cfg->{'Global'}{'samples'} };
			my $infileString=join(" ", map {"$cfg->{project}/02_Filter/Clean_cutData/$_.summary"} @samples);

			eval{
				`perl $refmRNA::origin::package_path/2_mapStat/2.1_mapSummary.analysis.pl -m $cfg->{project}/04_MapQC/map_stat/map_stat.txt -o $orginDir/2_mapStat/2.1_mapSummary/mapSummary.xls $infileString`;
#				`cp $cfg->{project}/04_MapQC/map_stat/map_stat.txt $orginDir/2_mapStat/2.1_mapSummary/mapSummary.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"3.1_geneBodyCoverage"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @samples=@{ $cfg->{'Global'}{'samples'} };
			my $infileString=join(' ', map {"$cfg->{project}/04_MapQC/geneBody_coverage/$_.geneBodyCoverage.r"} @samples);

			eval{
				`python $refmRNA::origin::package_path/3_mapQC/3.1_geneBodyCoverage_analysis.py $orginDir/3_mapQC/3.1_geneBodyCoverage/data.json $infileString `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"3.2_saturation"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @samples=@{ $cfg->{'Global'}{'samples'} };
			eval{
				map {`cp $cfg->{project}/04_MapQC/RPKM_saturation/$_.saturation.png $orginDir/3_mapQC/3.2_saturation/`;
					 `cp $cfg->{project}/04_MapQC/RPKM_saturation/$_.saturation.pdf $orginDir/3_mapQC/3.2_saturation/`
				} @samples;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"3.3_readDistribution"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @samples=@{ $cfg->{'Global'}{'samples'} };
			$infileString=join(' ', map {"$cfg->{project}/04_MapQC/read_distribution/$_.read_distribution"} @samples);

			eval{
				`python $refmRNA::origin::package_path/3_mapQC/3.3_readDistribution_analysis.py $orginDir/3_mapQC/3.3_readDistribution/data.json $infileString`;
#				map {`cp $cfg->{project}/04_MapQC/mappedReadsDepth/$_.mapped_reads_depth.pdf $orginDir/3_mapQC/3.3_readDistribution/`} @samples;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

	{
		"4.1_expression"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`cp $cfg->{project}/05_Expression/Expression_with_annotation.xls $orginDir/4_expression/4.1_expression/expression.xls `;
			};
			if ($@) {
				print "error message:$@\n";
			}

			my $conf="";
####4.1 expression
			$conf=<<"CONF";
{
    \"input\" : \"$inputDir/4_expression/4.1_expression/matrix.txt\",
    \"map\" : \"$inputDir/group.tsv\", 
    \"output\" : \"$orginDir/4_expression/4.1_expression/\" 
}
CONF
			
			&writeToFile($conf,"$confDir/4.1_expression_plot.conf");

		}
	},

	{
		"4.2_fpkmDistribution"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
{
	\"input\" : \"$cfg->{project}/05_Expression/picture/expression.rangecount.txt\",
	\"output\" : \"$orginDir/4_expression/4.2_fpkmDistribution/\"
}
CONF
			
			&writeToFile($conf,"$confDir/4.2_fpkmDistribution_plot.conf");
		}
	},

	{
		"4.3_geneBiotypeStat"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`sh $refmRNA::origin::package_path/4_expression/4.3_geneBiotypeStat.sh $cfg->{project}/ $orginDir $confDir `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"4.4_fpkmDensity"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				print "Rscript $refmRNA::origin::package_path/4_expression/density2json.r -i $cfg->{project}/05_Expression/fpkm -o $orginDir/4_expression/4.4_fpkmDensity/";
				`Rscript $refmRNA::origin::package_path/4_expression/density2json.r -i $cfg->{project}/05_Expression/fpkm -o $orginDir/4_expression/4.4_fpkmDensity/`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"4.5_correlation"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
indir <- \"$inputDir/fpkm/\"
outdir <- \"$orginDir/4_expression/4.5_correlation/\"
exp <- \"$inputDir/fpkm/fpkm.xls\"
map <- \"$inputDir/group.tsv\"
# params
## scale
### c("none", "log10")
scale <- "none"

## clustering_distance
### c("euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski")
clustering_distance <- "euclidean"

## clustering_method
### c("ward.D", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid", "none")
clustering_method <- "complete"

##cor_method
###c("pearson","kendall","spearman")
cor_method <- "pearson"
CONF
			
			&writeToFile($conf,"$confDir/4.5_correlation_default_conf");
		}
	},
	{
		"4.6_PCA"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
## I/O
map <- \"$inputDir/group.tsv\"
input <- \"$inputDir/fpkm/read_count.xls\"
output <- \"$orginDir/4_expression/4.6_PCA/\"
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
segments = 101;
CONF
			
			&writeToFile(encode_utf8($conf),"$confDir/4.6_PCA_plot_default.conf");
		}
	},
	{
		"5.1_diffExp"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`sh $refmRNA::origin::package_path/5_diffExp/5.1_diffExp.sh $cfg->{project}/ $orginDir $confDir`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.2_diffStats"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`perl $refmRNA::origin::package_path/5_diffExp/mengyu.conf.pl -c diffStats -indir $orginDir/5_diffExp/5.1_diffExp/ -Annotation $ref->{Annotation} -outdir $orginDir/5_diffExp/5.2_diffStats/  -O $confDir `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.3_volcano"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @contrasts;
			if (ref $cfg->{'Global'}{'mRNAContrast'} eq "ARRAY") {
				@contrasts=@{$cfg->{'Global'}{'mRNAContrast'}};
			}else{
				push @contrasts,$cfg->{'Global'}{'mRNAContrast'};
			} ;
			my $deseqString=join(',', map {$pair=$_; $pair=~s/,/_vs_/; "$orginDir/5_diffExp/5.2_diffStats/$pair.DESeq.xls"} @contrasts);
			$conf=<<"CONF";
{
    \"input\":\"$deseqString\",
    \"sigMethod\":\"pvalue\",
    \"sigLevel\":0.05,
    \"FC\":2,
    \"outdir\":\"$orginDir/5_diffExp/5.3_volcano\"
}
CONF
			
			&writeToFile($conf,"$confDir/5.3_volcano_analysis.conf");
		}
	},
	{
		"5.4_heatmap"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
indir <- \"$inputDir/fpkm/\"
outdir <- \"$orginDir/5_diffExp/5.4_heatmap/\"
exp <- \"$inputDir/fpkm/fpkm.xls\"
map <- \"$inputDir/group.tsv\"
dIn <- \"$orginDir/5_diffExp/5.2_diffStats/\"
scale <- \"row\"
group <- \"F\"
clustering_distance_rows <- \"euclidean\"
clustering_distance_cols <- \"euclidean\"
clustering_method_rows <- \"average\"
clustering_method_cols <- \"average\"
CONF
			
			&writeToFile($conf,"$confDir/5.4_heatmap_analysis.conf");
		}
	},
	{
		"5.4_heatmap_r"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
indir <- \"$inputDir/fpkm/\"
dOut <- \"$orginDir/5_diffExp/5.4_heatmap/\"
exp <- \"$inputDir/fpkm/fpkm.xls\"
map <- \"$inputDir/group.tsv\"
dIn <- \"$orginDir/5_diffExp/5.2_diffStats/\"
scale <- "row"
group <- FALSE
clustering_distance <- "euclidean"
clustering_method <- "complete"
cluster_rows = TRUE
cluster_cols = TRUE
analysis = TRUE
fontsize = 10
heatmap_fil="bl2rd" 
show_annotation = TRUE
show_colnames= TRUE
fontsize_col = 10
angle_col = 270
show_rownames = FALSE
fontsize_row = 5
display_numbers = FALSE
fontsize_number = 3
legend = TRUE
annotation_legend = TRUE
treeheight_col = 50
treeheight_row = 50
main = \'\'
file_width=10
file_height=10
CONF

			$conf=~s/scale <- \"row\"/scale <- \"log10\"/m if scalar(@{$cfg->{'Global'}->{'samples'} }) < 3 ;
			
			&writeToFile($conf,"$confDir/5.4_heatmap_plot.conf");
		}
	},
	{
		"5.5_trend"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
DE_dir <- \"$orginDir/5_diffExp/5.2_diffStats/\"
outdir <- \"$orginDir/5_diffExp/5.5_trend/\"
fpkm <- \"$inputDir/fpkm/fpkm.xls\"
map <- \"$inputDir/group.tsv\"
# params
## scale
### c("none", "log10", "row")
scale <- \"row\"
## data_processing
### c("T", "F", )
data_processing <- 0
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
			
			&writeToFile($conf,"$confDir/5.5_trend_analysis.conf");
		}
	},
	{
		"5.6_venn"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @contrasts;
			if (ref $cfg->{'Global'}{'mRNAContrast'} eq "ARRAY") {
				@contrasts=@{$cfg->{'Global'}{'mRNAContrast'}};
			}else{
				push @contrasts,$cfg->{'Global'}{'mRNAContrast'};
			} ;
			my $deseqString=join(',', map {$pair=$_; $pair=~s/,/_vs_/; "\"$orginDir/5_diffExp/5.2_diffStats/$pair.DESeq.xls\""} @contrasts);
			my $conf="";
			$conf=<<"CONF";
input <- c($deseqString)
output <- "$orginDir/5_diffExp/5.6_venn"
CONF
			
			&writeToFile($conf,"$confDir/5.6_venn_analysis_default.conf");
		}
	},
	{
		"5.7_genomeCircos"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`perl $refmRNA::origin::package_path/5_diffExp/mengyu.conf.pl -c circos -cytoBand $ref->{cytoBand} -indir $orginDir/5_diffExp/5.2_diffStats/ -outdir $orginDir/5_diffExp/5.7_genomeCircos -O $confDir `;	
				` cp $cfg->{project}/06_DEG/genomeCircos/genomeCircos.png $orginDir/5_diffExp/5.7_genomeCircos `;
				` cp $cfg->{project}/06_DEG/genomeCircos/genomeCircos.pdf $orginDir/5_diffExp/5.7_genomeCircos `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.8_PPI"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
{
    \"indir\":\"$orginDir/5_diffExp/5.2_diffStats\",
    \"ppi\":\"$inputDir/5_diffExp/5.8_PPI/ppi.tsv\",
    \"score\":\"0.95\",
    \"outdir\":\"$orginDir/5_diffExp/5.8_PPI\"
}
CONF
			
			&writeToFile($conf,"$confDir/5.8_PPI_analysis_default.conf");
		}
	},
	{
		"5.9_exonDEXSeq"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				if (! -f "$cfg->{project}/06_DEG/exonDEXSeq/all.exonDEXSeq.tar.gz") {
					`cd $cfg->{project}/06_DEG/exonDEXSeq/ && ls |grep _vs_|xargs  tar -zcf all.exonDEXSeq.tar.gz `;
				}
				`cp $cfg->{project}/06_DEG/exonDEXSeq/all.exonDEXSeq.tar.gz $orginDir/5_diffExp/5.9_exonDEXSeq/all.exonDEXSeq.tar.gz`;	
				`cp $refmRNA::origin::package_path/5_diffExp/example.png $orginDir/5_diffExp/5.9_exonDEXSeq/`;	
				`cp $refmRNA::origin::package_path/5_diffExp/example.txt $orginDir/5_diffExp/5.9_exonDEXSeq/`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"6.1_goEnrichment"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
Annotation <- \"$inputDir/annotation/Annotation.xls\"
dIn <- \"$orginDir/5_diffExp/5.2_diffStats/\"
dOut <- \"$orginDir/6_enrichment/6.1_goEnrichment/\"
geneSet <- "DEG"
padjustMethod <- "BH"
topN <- 20
CONF
			
			&writeToFile($conf,"$confDir/6.1_goEnrichment.conf");
		}
	},
	{
		"6.2_keggEnrichment"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @pathway2gene=glob("$cfg->{project}/07_Enrichment/*/TMP/pathway2gene");
			my $conf="";
			$conf=<<"CONF";
pathway2gene <- \"$inputDir/path2gene/pathway2gene\"
dIn <- \"$orginDir/5_diffExp/5.2_diffStats/\"
dOut <- \"$orginDir/6_enrichment/6.2_keggEnrichment/\"
geneSet <- "DEG"
padjustMethod <- "BH"
topN <- 20
CONF
			
			&writeToFile($conf,"$confDir/6.2_keggEnrichment.conf");
		}
	},
	{
		"7.1_transcript"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				if (!-f "$cfg->{project}/08_Structure/Transcript/all.gtf.gz") {
					`cd $cfg->{project}/08_Structure/Transcript/ && ls *gtf | grep merged.gtf -v |xargs tar -zcf all.gtf.gz  `;
				}
				` cp $cfg->{project}/08_Structure/Transcript/all.gtf.gz $orginDir/7_structure/7.1_transcript/ `;
				` cp $refmRNA::origin::package_path/7_structure/example.gtf $orginDir/7_structure/7.1_transcript/ `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"7.2_newTranscript"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`cp $cfg->{project}/08_Structure/newTranscriptAnnotation/newTranscript.fasta  $orginDir/7_structure/7.2_newTranscript/ `;
				`cp $cfg->{project}/08_Structure/newTranscriptAnnotation/newTranscript.gtf   $orginDir/7_structure/7.2_newTranscript/ `;
				`cp $cfg->{project}/08_Structure/newTranscriptAnnotation/newTranscript.Annotation.xls   $orginDir/7_structure/7.2_newTranscript/ `;
				`cp $cfg->{project}/08_Structure/newTranscriptAnnotation/annotation.summary.xls  $orginDir/7_structure/7.2_newTranscript/ `;
				`Rscript $refmRNA::origin::package_path/7_structure/newtrans2json.r -n $cfg->{project}/08_Structure/newTranscriptAnnotation/newTranscript.stat.txt -s $cfg->{project}/08_Structure/newTranscriptAnnotation/annotation.summary.xls -o $orginDir/7_structure/7.2_newTranscript/`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

	{
		"7.3_UTR"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`cp $cfg->{project}/08_Structure/UTR/UTR_result $orginDir/7_structure/7.3_UTR/UTR_result.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

	{
		"7.4_diffAS"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`sh $refmRNA::origin::package_path/7_structure/7.4_diffAS.sh $cfg->{project} $orginDir/  $confDir `;	
				`python $refmRNA::origin::package_path/7_structure/diffASTojson.py -i $orginDir/7_structure/7.4_diffAS -o $orginDir/7_structure/7.4_diffAS`;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

	{
		"8.1_SNP"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			eval{
				`sh $refmRNA::origin::package_path/8_variantions/8.1_SNP.sh $cfg->{project} $orginDir/  $confDir `;	
#				`cp $cfg->{project}/08_Structure/SNP/Mutation.stat $confDir `;
			};
			if ($@) {
				print "error message:$@\n";
			}
			my $conf="";
			$conf=<<"CONF";
{   
	\"snp\" : \"$confDir/snp.stat.txt\",
	\"mutation\":\"$confDir/Mutation.stat\",
	\"output\" : \"$orginDir/8_variantions/8.1_SNP/\"
}
CONF
			
			&writeToFile($conf,"$confDir/8.1_SNP_plot.conf");
		}
	},
	{
		"8.2_InDel"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
{   
	\"input\" : \"$confDir/indel.stat.txt\",
	\"output\" : \"$orginDir/8_variantions/8.2_InDel/\"
}
CONF
			
			&writeToFile($conf,"$confDir/8.2_InDel_plot.conf");
		}
	},
	{
		"8.3_annovar"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			`cp $cfg->{project}/08_Structure/SNP/funcElement.stat $confDir `;
			my $conf="";
			$conf=<<"CONF";
{   
	\"input\" : \"$confDir/funcElement.stat\",
	\"output\" : \"$orginDir/8_variantions/8.3_annovar/\"
}
CONF
			
			&writeToFile($conf,"$confDir/8.3_annovar_plot.conf");
		}
	},
	{
		"8.4_variantionStat"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			$conf=<<"CONF";
{   
	\"input\" : \"$confDir/variantionStat.xls\",
	\"output\" : \"$orginDir/8_variantions/8.4_variantionStat/\"
}
CONF
			
			&writeToFile($conf,"$confDir/8.4_variantionStat_plot.conf");
		}
	},

	{
		"9.1_tfDistribution"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			print $cfg->{ModuleParam}->{kingdom}, "\n";
			if ($cfg->{ModuleParam}->{kingdom} eq "fungi") {
				open JSON,">$orginDir/9_tf/9.1_tfDistribution/data.json" or die "$orginDir/9_tf/9.1_tfDistribution/data.json";
				my $message=encode_utf8('"messages":"真菌类项目暂不提供转录因子分析，该章节无法分析"');
				print JSON "{$message}";
				close JSON;
				`cp $refmRNA::origin::package_path/9_tf/TF_table_head $orginDir/9_tf/9.1_tfDistribution/all.TF.xls`;
				return ;
			}
			eval{
				`sh $refmRNA::origin::package_path/9_tf/9.1_tf.sh $cfg->{project} $orginDir/  $confDir `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"9.2_diffExpTf"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $conf="";
			$conf=<<"CONF";
{   
    \"dIn\":\"$orginDir/5_diffExp/5.2_diffStats/\",
    \"dOut\":\"$orginDir/9_tf/9.2_diffExpTf/",
    \"allTF\":\"$orginDir/9_tf/9.1_tfDistribution/all.TF.xls\"
}
CONF
			
			&writeToFile($conf,"$confDir/9.2_diffExpTf.conf");
		}
	},

);

sub writeToFile{
	my ($string,$file)=@_;
	print $file,"\n";
	open OUT,">".$file or die $!;
	print OUT $string,"\n";
	close OUT;
}



1;


