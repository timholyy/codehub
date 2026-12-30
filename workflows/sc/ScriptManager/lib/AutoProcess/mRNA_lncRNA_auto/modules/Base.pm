package modules::Base;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use Data::Dumper;
use ScriptManager;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules);
our @EXPORT_OK = qw(modules);

our $modules ={

	"rawDataFilter" => {
		opts => {
			raw=> {help_text => "filter_config", type=>"file", required=>1},
			clean => {help_text => "clean data bases", type=>"int", required=>1},
			t => {help_text => "max threads number, default %default", type=>"int", default=>8},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'RawdataQC-RNASeq_Filter'}".
										" -raw $opts{'raw'}".
										" -clean $opts{'clean'}". 
										" -t $opts{'t'}". 
										" -o $opts{'o'}";
			$self->commandController($command, submit=>1, p => 3,memory => "40G");
		},
		check => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %checkIndex = (
				rawBases => { warn => $opts{'clean'}*10**9 },
				rawQ30Rate => { warn => 90, error => 80 },
				usefulBases => { warn => 90 },
				no_rRNArate => { warn => 95, error => 90},
			);

			my $line = `cut -f 1 $opts{'raw'}`;
			chomp $line;
			my @samples = split /\n/, $line;
			my %item;
			foreach my $sample (@samples){
				if(-f "$opts{'o'}/Clean_cutData/$sample.summary"){
					my $summary = `sed -n 2p $opts{'o'}/Clean_cutData/$sample.summary`;
					chomp $summary;
					($item{"rawBases"}{$sample}, $item{"rawQ30Rate"}{$sample}, $item{"usefulBases"}{$sample}) = (split /\t/, $summary)[2, 12, 26]; 
				}else{
					($item{"rawBases"}{$sample}, $item{"rawQ30Rate"}{$sample}, $item{"usefulBases"}{$sample}) = (undef, undef, undef);
				}
				if(-f "$opts{'o'}/rRNA/rRNA_rate.xls"){
						my $sample_rRNA_rate=100 - `less $opts{'o'}/rRNA/rRNA_rate.xls |grep -P  "$sample\t"|cut -f4`;
						$item{"no_rRNArate"}{$sample}= $sample_rRNA_rate;
						print $item{"no_rRNArate"}{$sample};
					}else{
						$item{"no_rRNArate"}{$sample}=undef;
					}
				###print $item{"no_rRNArate"}{$sample};
			}

			$self->checkResultIndex(\%item, \%checkIndex);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return { };
		}
	},

	"hisat2" => {
		opts => {
			x=> {help_text => "reference.fasta hisat2 index", type=>"str", required=>1},
			ss=> {help_text => "hisat2 --known-splicesite-infile parameter", type=>"file", required=>1},
			str_spec => {help_text => "strand specific, first or second or no, default %default", type=>"str", default=>"no"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %fastq;
			my @samples = map { 
				my ($sample, $fastq) = split /:/; 
				my ($R1, $R2) =split /,/, $fastq; 
				$fastq{$sample}{'R1'} = abs_path($R1); 
				$fastq{$sample}{'R2'} = abs_path($R2); 
				$sample 
			} @argv;

			my @commands = map {
				"$PATH_IN_ENV->{'hisat2'} -x $opts{'x'}".
						" -1 $fastq{$_}{'R1'} -2 $fastq{$_}{'R2'}".
						" --known-splicesite-infile $opts{'ss'}".
						( $opts{'str_spec'} eq "first" ? " --rna-strandness RF" : 
						$opts{'str_spec'} eq "second" ? " --rna-strandness FR" : "" ).	 
						" -p 12".
						" --summary-file $opts{'o'}/$_.hisat2_summary.txt".
#						" | $PATH_IN_ENV->{'samtools'} view -bS".
						" | $PATH_IN_ENV->{'samtools'} sort -\@ 4 -m 2G -o  $opts{'o'}/$_.bam -T $_".
						" && $PATH_IN_ENV->{'samtools'} sort -\@ 4 -m 2G -n  $opts{'o'}/$_.bam -T $_ > $opts{'o'}/$_.sortedByName.bam".
						" && $PATH_IN_ENV->{'samtools'} index $opts{'o'}/$_.bam".
						" && $PATH_IN_ENV->{'bamCoverage'} -b $opts{'o'}/$_.bam -o  $opts{'o'}/$_.bw -p 2"
				# $tophat_bin --microexon-search $library_param -o $out_dir/03_Map/$sample -p 8 -G $db_cfg{'GTF'} $db_cfg{'index'} $fastq{$sample}{'R1'} $fastq{$sample}{'R2'}
			} @samples;
			$self->commandController(\@commands, submit=>1, p => 5 ,memory => "40G");
		},
		check => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %checkIndex = (
				overallRate => { warn => 70, error => 60 },
				concordantRate => { warn => 70, error => 60 },
			);

			my @samples = map { (split /:/)[0] } @argv;
			my %item;
			foreach my $sample (@samples){
				if(-f "$opts{'o'}/$sample.hisat2_summary.txt"){
					my $hisat2_summary = `cat $opts{'o'}/$sample.hisat2_summary.txt`;
					($item{"overallRate"}{$sample}) = $hisat2_summary =~/(\d+.\d+)% overall alignment rate/; 
					($item{"concordantRate"}{$sample}) = $hisat2_summary =~/\((\d+.\d+)%\) aligned concordantly exactly 1 time/; 
				}else{
					$item{$sample} = undef;
				}
			}

			$self->checkResultIndex(\%item, \%checkIndex);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;

			return {
				rm => {
					file => [
						#(map { "$opts{'o'}/$_.bam.bai" } @samples),
						(map { "$opts{'o'}/$_.sortedByName.bam" } @samples),
					]
				}
			};
		}
	},

	"FastQC" => {
		opts => {},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'RawdataQC-run_fastqc'} ".join(" ", @argv )." -o $opts{'o'}";
			$self->commandController($command, submit=>1, p => 2);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				}
			};
		}
	},

};

=pod
	"report" => {
		opts => {
			RefDatabase_info => {help_text => "database_info.txt", type=>"file", required=>1},
			Anno_summary=> {help_text => "annotation_summary.txt", type=>"file", required=>1},
			anno => {help_text => "Annotation.xls", type=>"file", required=>1},
			tmpdir => {help_text => "report tmp dir, default %default", type=>"dir", default=>"report_tmp"},
			variable_cfg => {help_text => "variable_cfg.ini, default %default", type=>"file", required=>1},
			type => {help_text => "mRNA or lncRNA", type=>"str", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command="cp $opts{'RefDatabase_info'} $opts{'tmpdir'}/database_info.txt".
										" && cp $ref{'Anno_summary'} $cfg{'ModuleParam'}{'report_tmpdir'}/annotation_summary.txt".
										" && perl $SCRIPT_PATH->{'report-conventional_report'} -v $cfgDir/variable_cfg.ini -i $outDir -o $outDir/report -type ".( $cfg{"Global"}{"lncRNA"} ? "LncRNA" : "mRNA").
										" && ".(-d "$outDir/report/result/Ref_Genome" ? "" : "mkdir $outDir/report/result/Ref_Genome").
									" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $ref{'Annotation'} -o $outDir/report/result/Ref_Genome/Annotation.xlsx";

			my $command="cp $ref{'RefDatabase_info'} $outDir/report_tmp/database_info.txt".
										" && cp $ref{'Anno_summary'} $cfg{'ModuleParam'}{'report_tmpdir'}/annotation_summary.txt".
										" && perl $SCRIPT_PATH->{'report-conventional_report'} -v $cfgDir/variable_cfg.ini -i $outDir -o $outDir/report -type ".( $cfg{"Global"}{"lncRNA"} ? "LncRNA" : "mRNA").
										" && ".(-d "$outDir/report/result/Ref_Genome" ? "" : "mkdir $outDir/report/result/Ref_Genome").
									" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $ref{'Annotation'} -o $outDir/report/result/Ref_Genome/Annotation.xlsx";
			execCommand($command);

			my $command = "perl $SCRIPT_PATH->{'RawdataQC-run_fastqc'} ".join(" ", @argv )." -o $opts{'o'}";
			$self->commandController($command, submit=>1, p => 8);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				}
			};
		}
	},
	=cut

1;
