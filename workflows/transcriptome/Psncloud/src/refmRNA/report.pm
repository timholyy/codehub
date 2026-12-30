package refmRNA::report;
use Exporter 'import';
use Data::Dumper;
use Carp;
#use FindBin qw($Bin $Script);
use IPC::Run qw( start pump finish );
use utf8;
use Encode;

our @ISA = qw(Exporter);
our @EXPORT = qw( );

our $package_path=$INC{"refmRNA/report.pm" };

$package_path=~s/report.pm$//;

our @process=(
	{
		"1.1_rawSummary"=>sub {   #1.2_cleanSummary is conbind in this capture
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/1_rawDataQC/1.1_rawSummary/rawdata_info.xls  $reportDir/1_rawDataQC/1.1_rawSummary`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"1.2_cleanSummary"=>sub {   #1.2_cleanSummary is conbind in this capture
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/1_rawDataQC/1.2_cleanSummary/cleandata_info.xls  $reportDir/1_rawDataQC/1.2_cleanSummary`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"2.1_mapSummary"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/2_mapStat/2.1_mapSummary/mapSummary.xls $reportDir/2_mapStat/2.1_mapSummary/mapSummary.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"3.2_saturation"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			my @sample=sort @{$cfg->{'Global'}{'samples'} };
			eval{
				`cp $orginDir/3_mapQC/3.2_saturation/$sample[0].saturation.png $reportDir/3_mapQC/3.2_saturation/origin\@$sample[0].saturation.png `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"4.1_expression"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/4_expression/4.1_expression/expression.xls $reportDir/4_expression/4.1_expression/expression.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"4.3_geneBiotypeStat"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/4_expression/4.3_geneBiotypeStat/geneBiotype.stat.xls $reportDir/4_expression/4.3_geneBiotypeStat/geneBiotype.stat.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.1_diffExp"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			my @example=sort glob("$orginDir/5_diffExp/5.1_diffExp/read_count.*.DESeq.DE_results.xls");
			eval{
				`cp $example[0] $reportDir/5_diffExp/5.1_diffExp/origin.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.4_heatmap"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			#my $result=encode_utf8('基因组圈图');
			eval{
				`cp $orginDir/5_diffExp/5_diffExp/5.4_heatmap/heatmap.png $reportDir/5_diffExp/5.4_heatmap/origin\@heatmap.png `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.7_genomeCircos"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			#my $result=encode_utf8('基因组圈图');
			eval{
				`cp $orginDir/5_diffExp/5.7_genomeCircos/genomeCircos.png $reportDir/5_diffExp/5.7_genomeCircos/origin\@genomeCircos.png `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"5.9_exonDEXSeq"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/5_diffExp/5.9_exonDEXSeq/example.png $reportDir/5_diffExp/5.9_exonDEXSeq/example.png `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"7.3_UTR"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/7_structure/7.3_UTR/UTR_result.xls $reportDir/7_structure/7.3_UTR/UTR_result.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"8.1_SNP"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			eval{
				`cp $orginDir/8_variantions/8.1_SNP/snp.xls $reportDir/8_variantions/8.1_SNP/origin.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"8.2_InDel"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");

			eval{
				`cp $orginDir/8_variantions/8.2_InDel/indel.xls $reportDir/8_variantions/8.2_InDel/origin.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
		}
	},
	{
		"9.1_tfDistribution"=>sub {   
			my %opt=@_;
			my ($orginDir,$confDir,$reportDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","reportDir","ref","cfg");
			my @samples=@{ $cfg->{'Global'}{'samples'} };
			my $infileString=join(' ', map {"$cfg->{project}/04_MapQC/geneBody_coverage/$_.geneBodyCoverage.r"} @samples);

			eval{
				`cp $orginDir/9_tf/9.1_tfDistribution/all.TF.xls $reportDir/9_tf/9.1_tfDistribution/origin.xls `;	
			};
			if ($@) {
				print "error message:$@\n";
			}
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


