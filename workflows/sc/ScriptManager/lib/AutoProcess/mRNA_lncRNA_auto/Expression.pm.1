package modules::Expression;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use ScriptManager;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules);
our @EXPORT_OK = qw(modules);

our $modules ={
	# category: Expression
	"mRNAExpression" => {
		opts => {
			gtf=> {help_text => "reference.gtf", type=>"file", required=>1},
			a=> {help_text => "Annotation file", type=>"file", required=>1},
			str_spec => {help_text => "strand specific, first or second or no, default %default", type=>"str", default=>"no"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { "$PATH_IN_ENV->{'htseq-count'} -f bam -r name $bam{$_} $opts{'gtf'}".
								" -s ". ( $opts{'str_spec'} eq "first" ? "reverse" : $opts{'str_spec'} eq "second" ? "yes" : "no" ).	 
								" > $opts{'o'}/$_.read_count";
			} @samples;
			$self->commandController(\@commands, submit=>1);

			$self->checkInterFile(map { "$opts{'o'}/$_.read_count"} @samples);

			my $command = "perl $SCRIPT_PATH->{'Expression-mRNA_cal_fpkm'} -Annotation $opts{'a'} -o $opts{'o'} ".
									join(" ", map { "$opts{'o'}/$_.read_count"} @samples).
									"&&perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/Expression.xls -a $opts{'a'} -o $opts{'o'}/Expression_with_annotation.xls ".
									" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/Expression_with_annotation.xls -o $opts{'o'}/Expression.xlsx";
			$self->commandController($command, cmdName=>"mRNA_cal_fpkm", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;

			return {
				rm => {
					file => [ 
						"$opts{'o'}/Expression.xls",
						"$opts{'o'}/Expression.xlsx",
					 ],
				},
				zip => {
					file => [ 
						( map { "$opts{'o'}/$_.read_count"} @samples ),
						"$opts{'o'}/fpkm",
						"$opts{'o'}/read_count",
					]
				}
			};
		}
	},

	# category: Expression
	"geneNumOfExpLevel" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'Expression-exp_distribution'} -i $opts{'fpkm'} -o $opts{'o'}".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/expression.rangecount.txt -o $opts{'o'}/expression.rangecount.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			my $line = `head -1 $opts{'o'}/expression.rangecount.txt`;
			chomp $line;
			my @samples = split /\t/, $line;
			shift @samples;

			return {
				rm => {
					file => [ 
						(map { "$opts{'o'}/$_.fpkm_distribution.pdf" } @samples),
						(map { "$opts{'o'}/$_.fpkm_distribution.png" } @samples),
						"$opts{'o'}/expression.rangecount.txt",
						"$opts{'o'}/expression.rangecount.xlsx",
					 ],
				},
			};
=cut

			return {
				rm => {
					file => [ 
						"$opts{'o'}/expression.rangecount.xlsx",
					 ],
				},
			};
		}
	},

	# this module is not used now
	# category: Expression
	"boxplot" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Expression-boxplot'} -i $opts{'fpkm'} -o $opts{'o'}";
			$self->commandController($command);
		},
	},

	# category: Expression
	"violin" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Expression-violin'} -i $opts{'fpkm'} -o $opts{'o'}";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/violin_plot.pdf",
						"$opts{'o'}/violin_plot.png",
					 ],
				},
			};
=cut 
			return {};
		}
	},

	# category: Expression
	"density" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
		},	
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Expression-density'} -i $opts{'fpkm'} -o $opts{'o'}";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/density.pdf",
						"$opts{'o'}/density.png",
					 ],
				},
			};
=cut 
			return { };
		}
	},

	# category: Expression
	"correlation" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Expression-cor_pearson'} $opts{'fpkm'} $opts{'o'}".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/cor_pearson.txt -o $opts{'o'}/cor_pearson.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/cor_pearson.pdf",
						"$opts{'o'}/cor_pearson.png",
					 ],
				},
			};
=cut 
			return { };
		}
	},

	# category: Expression
	"PCA" => {
		opts => {
			r=> {help_text => "read count", type=>"file", required=>1},
			g => {help_text => "group.txt", type=>"file", required=>1},
		},	
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Expression-PCA_DESeq'} $opts{'r'} $opts{'g'} $opts{'o'}".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/PCA.txt -o $opts{'o'}/PCA.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/PCA.pdf",
						"$opts{'o'}/PCA.png",
						"$opts{'o'}/PCA.txt",
						"$opts{'o'}/PCA.xlsx",
					 ],
				},
			};
=cut 
			return {
				rm => {
					file => [ 
						"$opts{'o'}/PCA.xlsx",
					 ],
				},
			};
		}
	},

	# category: Expression
	"upsetForExpGeneInSamples" => {
		opts => {
			fpkm=> {help_text => "fpkm", type=>"file", required=>1},
		},	
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'Expression-change_expression_matrix_to_upset'} -i $opts{'fpkm'} -o $opts{'o'}/matrix".
										" && Rscript $SCRIPT_PATH->{'DE-plot_upset'} -i $opts{'o'}/matrix -o $opts{'o'}";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/UpSet.pdf",
						"$opts{'o'}/UpSet.png",
					 ],
				},
			};
=cut 
			return { };
		}
	},

	# category: Expression
	"geneBiotypeStat" => {
		opts => {
			gtf=> {help_text => "reference.gtf", type=>"file", required=>1},
		},	
		argv => 1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'Expression-geneBiotypeStat'} -gtf $opts{'gtf'} -o $opts{'o'}/geneBiotype.stat.txt @argv".
                                        " && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/geneBiotype.stat.txt -o $opts{'o'}/geneBiotype.stat.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/geneBiotype.stat.txt",
						"$opts{'o'}/geneBiotype.stat.xlsx",
					 ],
				},
			};
=cut
			return {
				rm => {
					file => [ 
						"$opts{'o'}/geneBiotype.stat.xlsx",
					 ],
				},
			};	
		}
	},

	# category: Expression
	"fpkmSaturation" => {
		opts => {
			gtf => {help_text => "reference.gtf", type=>"file", required=>1},
			s => {help_text => "-s parameter of htseq-count, 'yes' or 'no' or 'reverse', default %default", type=>"str", default =>"no"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map {
				"perl $SCRIPT_PATH->{'Expression-fpkmSaturation'} -bam $bam{$_} -gtf $opts{'gtf'} -prefix $_ -s $opts{'s'} -o $opts{'o'}"
			} @samples;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return { };
		}
	},

	# category: Expression
	"lncRNAExpression" => {
		opts => {
			gtf=> {help_text => "reference.gtf", type=>"file", required=>1},
			lnc => {help_text => "lncRNA.gtf", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my %bam;
			my @samples = map { my ($sample, $bam) = split /:/; $bam{$sample} = abs_path($bam); $sample } @argv;

			my @commands = map { "$PATH_IN_ENV->{'stringtie'} -e -B -p 8 -G $opts{'gtf'} -o $opts{'o'}/$_/gtf $bam{$_}" } @samples;
			$self->commandController(\@commands, submit=>1, p=>8);

			$self->checkInterFile(map { "$opts{'o'}/$_/gtf"} @samples);
			
			my $command = "perl $SCRIPT_PATH->{'Expression-lncRNA_stat_expr'} -lnc $opts{'lnc'} -o $opts{'o'} ".
										join(" ", map { "$_:$opts{'o'}/$_"} @samples).
										" && bash $SCRIPT_PATH->{'LncRNA-Merge_fpkm_read_count'} $opts{'o'} $opts{'a'}".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/FPKM.xls -o $opts{'o'}/FPKM.xlsx";
			$self->commandController($command, cmdName=>"lncRNA_stat_expr", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @samples = map { (split /:/)[0] } @argv;

=pod
			return {
				rm => {
					file => [ 
						"$opts{'o'}/gene_count.csv",
						"$opts{'o'}/transcript_count.csv",
						"$opts{'o'}/FPKM.xlsx",
						"$opts{'o'}/sample_list",
					 ],
					 dir => [
					 	( map { "$opts{'o'}/$_"} @samples ),
					 ]
				},
				zip => {
					file => [ 
						"$opts{'o'}/FPKM.xls",
						"$opts{'o'}/transcript_count",
					]
				}
			};
=cut
			return {
				rm => {
					file => [ 
						"$opts{'o'}/transcript_count.csv",
						"$opts{'o'}/FPKM.xlsx",
						"$opts{'o'}/sample_list",
					 ],
					 dir => [
					 	( map { "$opts{'o'}/$_"} @samples ),
					 ]
				},
				zip => {
					file => [ 
						"$opts{'o'}/FPKM.xls",
						"$opts{'o'}/transcript_count",
						"$opts{'o'}/gene_count.csv",
					]
				}
			};
		}
	},

};

1;
