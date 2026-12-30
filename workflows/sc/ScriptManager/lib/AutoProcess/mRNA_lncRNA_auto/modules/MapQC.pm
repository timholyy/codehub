package modules::MapQC;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path);
use ScriptManager;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules);
our @EXPORT_OK = qw(modules);

=pod
	"innerDistance" => {
		name => "innerDistance",
		opts => {
			r=> {help_text => "GTF.bed", required=>1},
			i=> {help_text => "bam file", required=>1},
			o=> {help_text => "prefix", required=>1},
		},
		submit => 1,
		command => sub{
			my $self = shift;
			my $opts = $_[0];
		    return "$PATH_IN_ENV{'inner_distance.py'} -r $opts->{'r'}{'value'} -i $opts->{'i'}{'value'} -o $opts->{'o'}{'value'}";
		},
	},
=cut

our $modules ={
	# category: MapQC
	"innerDistance" => {
		opts => {
			r=> {help_text => "GTF.bed", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { 
				"$PATH_IN_ENV->{'inner_distance.py'} -r $opts{'r'} -i $bam{$_} -o $opts{'o'}/$_".
				" && sed 's/pdf/png/g' $opts{'o'}/$_.inner_distance_plot.r > $opts{'o'}/$_.inner_distance_plot.png.r".
				" && Rscript $opts{'o'}/$_.inner_distance_plot.png.r"
			 } @samples;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.inner_distance_freq.txt" } @samples),
						(map { "$opts{'o'}/$_.inner_distance_plot.r" } @samples),
						(map { "$opts{'o'}/$_.inner_distance.txt" } @samples),
					]
				},
			};
		}
	},

	# category: MapQC
	"geneBodyCoverage" => {
		opts => {
			r=> {help_text => "GTF.bed", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map {
				"$PATH_IN_ENV->{'geneBody_coverage.py'} -r $opts{'r'} -i $bam{$_} -o $opts{'o'}/$_".
				" && sed 's/pdf/png/g' $opts{'o'}/$_.geneBodyCoverage.r > $opts{'o'}/$_.geneBodyCoverage.png.r".
				" && Rscript $opts{'o'}/$_.geneBodyCoverage.png.r"
			} @samples;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.geneBodyCoverage.png.r" } @samples),
						(map { "$opts{'o'}/$_.geneBodyCoverage.r" } @samples),
						(map { "$opts{'o'}/$_.geneBodyCoverage.txt" } @samples),
					]
				},
			};
		}
	},

	# category: MapQC
	"readDistribution" => {
		opts => {
			r=> {help_text => "GTF.bed",type=>"file",  required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map {
				"$PATH_IN_ENV->{'read_distribution.py'} -r $opts{'r'} -i $bam{$_} > $opts{'o'}/$_.read_distribution".
		        " && Rscript $SCRIPT_PATH->{'MapQC-ReadDistributionPlot'} $opts{'o'}/$_.read_distribution"
			} @samples;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.read_distribution" } @samples),
					]
				},
			};
		}
	},

	# category: MapQC
	"saturation" => {
		opts => {
			r=> {help_text => "GTF.bed", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map {
				"$PATH_IN_ENV->{'RPKM_saturation.py'} -r $opts{'r'} -d '1+-,1-+,2++,2--' -i $bam{$_} -o $opts{'o'}/$_".
				" && sed 's/pdf/png/g' $opts{'o'}/$_.saturation.r > $opts{'o'}/$_.saturation.png.r".
				" && Rscript $opts{'o'}/$_.saturation.png.r"
			} @samples;
			$self->commandController(\@commands, submit=>1,
			);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.eRPKM.xls" } @samples),
						(map { "$opts{'o'}/$_.rawCount.xls" } @samples),
						(map { "$opts{'o'}/$_.saturation.png.r" } @samples),
						(map { "$opts{'o'}/$_.saturation.r" } @samples),
					]
				},
			};
		}
	},

	# category: MapQC
	"mappedReadsDepth" => {
		opts => {
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { "perl $SCRIPT_PATH->{'MapQC-mappedReadsDepthOnChr'} -sam $bam{$_} -o $opts{'o'} -spec_chr $opts{'c'} -sample $_  && source /Business/psn_company/t10/software/miniconda3/bin/activate convert && convert $opts{'o'}/$_.mapped_reads_depth.pdf -append -flatten $opts{'o'}/$_.mapped_reads_depth.png" } @samples;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.mapped_reads_depth" } @samples),
					]
				},
			};
		}
	},

	# category: MapQC
	"mapStat" => {
		opts => {
			gtf=> {help_text => "reference.gtf", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { "perl $SCRIPT_PATH->{'MapQC-tophat_map_stat'} -sam $bam{$_} -gtf $opts{'gtf'} -o $opts{'o'}/$_.map_stat -sample $_" } @samples;
			$self->commandController(\@commands, submit=>1);

			$self->checkInterFile(map { "$opts{'o'}/$_.map_stat"} @samples);
			my $command="cat ".join(" ", map { "$opts{'o'}/$_.map_stat"} @samples).
										" | awk '{if(count==0){print;count++}else if(!/Total_Mapped/){print }}' > $opts{'o'}/map_stat.txt";
			$self->commandController($command, cmdName=>"mergeMapStat");
		},
		check => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %checkIndex = (
				multipleMapped => { 	warn => 10, error => 20 , reverse => 1	},
				mapToInterGene => { warn => 30, reverse => 1 },
				mappedToExon => { warn => 90 },
			);

			my @samples = map { (split /:/)[0] } @argv;
			my %item;
			foreach my $sample (@samples){
				if(-f "$opts{'o'}/$sample.map_stat"){
					my $summary = `sed -n 2p $opts{'o'}/$sample.map_stat`;
					($item{"multipleMapped"}{$sample}, $item{"mapToInterGene"}{$sample}, $item{"mappedToExon"}{$sample}) = (split /\t/, $summary)[2, 6, 7];
					( $item{"multipleMapped"}{$sample} ) = $item{"multipleMapped"}{$sample} =~/ \((\d+.\d+)%\)/;
					( $item{"mapToInterGene"}{$sample} ) = $item{"mapToInterGene"}{$sample} =~/ \((\d+.\d+)%\)/;
					( $item{"mappedToExon"}{$sample} ) = $item{"mappedToExon"}{$sample} =~ / \((\d+.\d+)%\)/;
				}else{
					$item{$sample} = undef;
				}
			}

			$self->checkResultIndex(\%item, \%checkIndex );
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;
			return {
				rm => {
					file => [
						(map { "$opts{'o'}/$_.map_stat" } @samples),
					]
				},
			};
		}
	},

};

1;
