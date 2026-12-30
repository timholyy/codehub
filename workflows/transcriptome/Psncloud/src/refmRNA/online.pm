package refmRNA::online;
use Exporter 'import';
use Data::Dumper;
use Carp;
#use FindBin qw($Bin $Script);
use IPC::Run qw( start pump finish );

our @ISA = qw(Exporter);
our @EXPORT = qw( );

our $package_path=$INC{"refmRNA/online.pm" };

$package_path=~s/online.pm$//;

our @process=(

	{
		"4.1_expression"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/4_expression/4.1_expression/example/4.1_expression_plot.py $confDir/4.1_expression_plot.conf";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

	{
		"4.2_fpkmDistribution"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/4_expression/4.2_fpkmDistribution/example/4.2_fpkmDistribution_plot.py $confDir/4.2_fpkmDistribution_plot.conf";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="python $onlinescriptDir/4_expression/4.5_correlation/example/4.5_correlation_analysis.py $confDir/4.5_correlation_default_conf $onlinescriptDir/4_expression/4.5_correlation/example/4.5_correlation_plot.R $orginDir/4_expression/4.5_correlation/data.json";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"4.6_PCA"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/4_expression/4.6_PCA/4.6_PCA_plot.py $confDir/4.6_PCA_plot_default.conf $onlinescriptDir/4_expression/4.6_PCA/4.6_PCA_plot.R $orginDir/4_expression/4.6_PCA/data.json";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="perl  $onlinescriptDir/5_diffExp/5.2_diffStats/5.2_diffStats_analysis.pl $confDir/5.2_diffStats_analysis.conf";
			print $onlinecmd,"\n";
			eval{
				`$onlinecmd`;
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
			my $onlinecmd="python  $onlinescriptDir/5_diffExp/5.3_volcano/5.3_volcano_analysis.py $confDir/5.3_volcano_analysis.conf";
			print $onlinecmd,"\n";
			eval{
				`$onlinecmd`;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.4_heatmap"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/5_diffExp/5.4_heatmap/example/5.4_heatmap_analysis.py $confDir/5.4_heatmap_analysis.conf $onlinescriptDir/5_diffExp/5.4_heatmap/example/5.4_heatmap_analysis.R $orginDir/5_diffExp/5.4_heatmap/data.json";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.4_heatmap"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="Rscript $onlinescriptDir/5_diffExp/5.4_heatmap/example/5.4_heatmap_plot.R $confDir/5.4_heatmap_plot.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.5_trend"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/5_diffExp/5.5_trend/example/5.5_trend_analysis.py $confDir/5.5_trend_analysis.conf $onlinescriptDir/5_diffExp/5.5_trend/example/5.5_trend_analysis.R $orginDir/5_diffExp/5.5_trend/data.json";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.6_venn"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python $onlinescriptDir/5_diffExp/5.6_venn/5.6_venn_analysis.py $confDir/5.6_venn_analysis_default.conf $onlinescriptDir/5_diffExp/5.6_venn/5.6_venn_analysis.R $orginDir/5_diffExp/5.6_venn/data.json $orginDir/5_diffExp/5.6_venn/data.xls";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="python $onlinescriptDir/5_diffExp/5.8_PPI/5.8_PPI_analysis.py $confDir/5.8_PPI_analysis_default.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="python $onlinescriptDir/6_enrichment/6.1_goEnrichment/6.1_goEnrichment_analysis.py $confDir/6.1_goEnrichment.conf $onlinescriptDir/6_enrichment/6.1_goEnrichment/6.1_goEnrichment_analysis.R $orginDir/6_enrichment/6.1_goEnrichment/data.json ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"6.2_keggEnrichment"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my @pathway2gene=glob("$cfg->{project}/07_Enrichment/*/TMP/pathway2gene");
			my $onlinecmd="python $onlinescriptDir/6_enrichment/6.2_keggEnrichment/6.2_keggEnrichment_analysis.py $confDir/6.2_keggEnrichment.conf $onlinescriptDir/6_enrichment/6.2_keggEnrichment/6.2_keggEnrichment_analysis.R $orginDir/6_enrichment/6.2_keggEnrichment/data.json ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="python  $onlinescriptDir/8_variantions/8.1_SNP/example/8.1_SNP_plot.py $confDir/8.1_SNP_plot.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"8.2_InDel"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python  $onlinescriptDir/8_variantions/8.2_InDel/example/8.2_InDel_plot.py $confDir/8.2_InDel_plot.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"8.3_annovar"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python  $onlinescriptDir/8_variantions/8.3_annovar/example/8.3_annovar_plot.py $confDir/8.3_annovar_plot.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"8.4_variantionStat"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg,$onlinescriptDir)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg","onlinescriptDir");
			my $onlinecmd="python  $onlinescriptDir/8_variantions/8.4_variantionStat/example/8.4_variantionStat_plot.py $confDir/8.4_variantionStat_plot.conf ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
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
			my $onlinecmd="python  $onlinescriptDir/9_tf/9.2_diffExpTf/9.2_diffExpTF_analysis.py $confDir/9.2_diffExpTf.conf $orginDir/9_tf/9.2_diffExpTf/data.json  ";
			print $onlinecmd,"\n";
			eval{
				` $onlinecmd `;
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},

);


1;


