package refmRNA::input;
use Exporter 'import';
use Data::Dumper;
use Carp;
use IPC::Run qw( start pump finish );
use Sort::Versions;

our @ISA = qw(Exporter);
our @EXPORT = qw(process );

our $package_path=$INC{"refmRNA/input.pm" };

$package_path=~s/input.pm$//;
our @process=(
	{
		"input"=>sub{
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg");
			eval{
				`cp $ref->{"RefDatabase_info"} $inputDir/genome.txt `;
				`cp $ref->{"Annotation"} $inputDir/annotation/Annotation.xls `;
				`cp $cfg->{project}/05_Expression/fpkm $inputDir/fpkm/fpkm.xls`;	
				`cp $cfg->{project}/05_Expression/read_count $inputDir/fpkm/read_count.xls`;	
			};
			if ($@) {
				print "error message:$@\n";
			}
			my @groups=sort { versioncmp($a, $b) } map{(split ":",$_)[0]}@{$cfg->{'Global'}->{'mRNAGroup'} };
			#my @groups = sort { versioncmp($a, $b) } @groups;
			print @group,"\n";
			my $compare="CompareName\tGroups\tCompareGroups\n";
			my @contrasts=sort { versioncmp($a, $b) }  ref $cfg->{'Global'}{'mRNAContrast'} eq "ARRAY" ? @{$cfg->{'Global'}{'mRNAContrast'}} : ($cfg->{'Global'}{'mRNAContrast'});
			#my @contrasts = sort { versioncmp($a, $b) } @contrasts;
			$compare.=join("\t","Default",join(",",@groups ) , join(",",map{my @comp=split ",",$_;$comp[0]."_vs_".$comp[1]}@contrasts))."\n";
			&writeToFile($compare,"$inputDir/compare.tsv");
			#
			my $group="SampleID\tSampleName\tDefault\n";
			foreach my $info (sort { versioncmp($a, $b) } @{$cfg->{'Global'}{'mRNAGroup'} }) {
				my ($g,$s)=$info=~/(.+):(.+)/;
				map{
					$group.=join("\t",$_,$_,$g)."\n"
				}split ",",$s;
			}
			#
			&writeToFile($group,"$inputDir/group.tsv");
			my $sampleinfo="SampleID\tSampleName\tR1\tR2\n";
			map{
				$sampleinfo.=join("\t",$_,$_,$_."_R1.fq.gz",$_."_R2.fq.gz")."\n";
			}sort { versioncmp($a, $b) } @{$cfg->{'Global'}->{'samples'} };
			&writeToFile($group,"$inputDir/sampleinfo.txt");
			#
			my @pathway2gene=glob("$cfg->{project}/07_Enrichment/*/TMP/pathway2gene");
			if ( @pathway2gene > 0) {

				`cp $pathway2gene[0] $inputDir/path2gene/pathway2gene`;
			}else{
				my $keggOrg=$cfg->{"ModuleParam"}->{"enrichmentOrg"}||"ko";
				use ScriptManager;
				my $scmpath=$INC{"ScriptManager.pm" };
				$scmpath=~s/ScriptManager.pm$//;
				my $keggDB="$scmpath/../lib/Enrichment/Gene_enrichment/PathwayDB/";
				print "perl $refmRNA::input::package_path/pathway2gene.pl --annotation $ref->{Annotation} --org $keggOrg --keggDB $keggDB --output $inputDir/path2gene/pathway2gene\n";
				`perl $refmRNA::input::package_path/pathway2gene.pl --annotation $ref->{"Annotation"} --org $keggOrg --keggDB $keggDB --output $inputDir/path2gene/pathway2gene `;
			}
			my $sampleNumber=scalar(@{$cfg->{'Global'}->{'samples'} });
			`cp $refmRNA::input::package_path/parameter.txt $inputDir/ && sed -i 's/sampleNumber/$sampleNumber/' $inputDir/parameter.txt && sed -i 's/species/algae/' $inputDir/parameter.txt  `;

		}
	},
	{
		"4.1_expression"=>sub {
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg");
			eval{
				`cp $cfg->{project}/05_Expression/Expression.xls $inputDir/4_expression/4.1_expression/expression.xls`;	
				`cp $cfg->{project}/05_Expression/picture/matrix $inputDir/4_expression/4.1_expression/matrix.txt`;	
			};
		}
	},
	{
		"5.1_diffExp"=>sub {
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg");
			eval{
				`cp $cfg->{project}/05_Expression/read_count $inputDir/5_diffExp/5.1_diffExp/read_count.xls`;	
			};
		}
	} ,
	{
		"5.7_genomeCircos"=>sub {
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg");
			eval{
				`cp $ref->{cytoBand}  $inputDir/5_diffExp/5.7_genomeCircos/cytoband.txt`;	
			};
		}
	},
	{
		"5.8_PPI"=>sub {
			my %opt=@_;
			my ($orginDir,$confDir,$inputDir,$ref,$cfg)=map{$opt{$_}||die "no $_ in %opt\n"}("orginDir","confDir","inputDir","ref","cfg");
			eval{
				`cp $ref->{ppi}  $inputDir/5_diffExp/5.8_PPI/ppi.tsv`;	
			};
		}
	}



);

sub writeToFile{
	my ($string,$file)=@_;
	print $file,"\n";
	open OUT,">".$file or die $!;
	print OUT $string;
	close OUT;
}



1;


