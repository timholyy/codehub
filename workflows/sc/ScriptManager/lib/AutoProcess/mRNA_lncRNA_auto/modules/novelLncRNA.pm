package modules::novelLncRNA;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules);
our @EXPORT_OK = qw(modules);

our $modules ={
	# category: novelLncRNA
	"findPotentialLncRNA" => {
		opts => {
			merged_gtf=> {help_text => "merged.gtf", type=>"file", required=>1},
			anno_gtf => {help_text => "ref_merged.annotated.gtf", type=>"file", required=>1},
			dna=> {help_text => "reference.fasta", type=>"file", required=>1},
		},
		argv=>1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-find_potential_lncRNA'}".
										" -merged_gtf $opts{'merged_gtf'}".
										" -anno_gtf $opts{'anno_gtf'}".
										" -dna $opts{'dna'}".
										" -s $opts{'species'}".
										" -o $opts{'o'} ".
										join(" ", @argv);
			$self->commandController($command, submit=>1,);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					 dir => [
					 	"$opts{'o'}/tmp",
					 ]
				},
				zip => {
					file => [ 
						"$opts{'o'}/potential_lncRNA.fasta",
						"$opts{'o'}/potential_lncRNA.gtf",
					 ],
				}
			};
		}
	},

	# category: novelLncRNA
	"cpc" => {
		opts => {
			f=> {help_text => "potential_lncRNA.fasta", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "$PATH_IN_ENV->{'cpc_sh'} $opts{'f'} $opts{'o'}/cpc.txt $opts{'o'}".
						" && sed -i '1 i\\Transcript ID\\tLength\\tIndex\\tScore' $opts{'o'}/cpc.txt".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/cpc.txt -o $opts{'o'}/cpc.xlsx -desc cpc";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/blastx.bls",
						"$opts{'o'}/blastx.feat",
						"$opts{'o'}/blastx.index",
						"$opts{'o'}/blastx.lsv",
						"$opts{'o'}/blastx.table",
						"$opts{'o'}/cpc.xlsx",
						"$opts{'o'}/ff.fa",
						"$opts{'o'}/ff.feat",
						"$opts{'o'}/ff.lsv",
						"$opts{'o'}/test.lsv",
						"$opts{'o'}/test.lsv.scaled",
						"$opts{'o'}/test.svm0.predict",
						"$opts{'o'}/test.svm0.stderr",
						"$opts{'o'}/test.svm0.stdout",
					 ],
				},
				zip => {
					file => [
						"$opts{'o'}/cpc.txt",
					]
				}
			};
		}
	},

	# category: novelLncRNA
	"PLEK" => {
		opts => {
			f=> {help_text => "potential_lncRNA.fasta", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "python $PATH_IN_ENV->{'PLEK'} -fasta $opts{'f'} -out $opts{'o'}/PLEK.txt -thread 10".
						" && sed -i 's/ gene=[^=]\\+//' $opts{'o'}/PLEK.txt".
						" && sed -i 's/>//' $opts{'o'}/PLEK.txt".
						" && sed -i '1 i\\State\\tScore\\tTranscript ID' $opts{'o'}/PLEK.txt".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/PLEK.txt -o $opts{'o'}/PLEK.xlsx";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/PLEK.xlsx",
					 ],
				},
				zip => {
					file => [
						"$opts{'o'}/PLEK.txt",
					]
				}
			};
		}
	},

	# category: novelLncRNA
	"CNCI" => {
		opts => {
			f=> {help_text => "potential_lncRNA.fasta", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-run_CNCI'} -i $opts{'f'} -o $opts{'o'} -s $opts{'species'}".
						" && sed -i '1 i\\Transcript ID\\tIndex\\tScore\\tStart\\tEnd\\tLength' $opts{'o'}/CNCI.txt".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/CNCI.txt -o $opts{'o'}/CNCI.xlsx -desc CNCI";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/CNCI.xlsx",
						"$opts{'o'}/CNCI.sh",
					 ],
					 dir => [
					 	"$opts{'o'}/CNCI_package",
					 	"$opts{'o'}/split",
					 ]
				},
				zip => {
					file => [
						"$opts{'o'}/cpc.txt",
					]
				}
			};
		}
	},

	# category: novelLncRNA
	"pfam" => {
		opts => {
			f=> {help_text => "potential_lncRNA.fasta", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-prepare_pfam_orf'} -i $opts{'f'} -o $opts{'o'}".
						" && perl $PATH_IN_ENV->{'pfam_scan'} -fasta $opts{'o'}/orf.result -dir $PATH_IN_ENV->{'PfamScan_data_dir'} -outfile $opts{'o'}/pfam.txt".
						" && grep -v \"^#\" $opts{'o'}/pfam.txt".
						" | grep -v \"^\$\"".
						" | sed 's/[ ][ ]*/\\t/g'".
						" | sed '1 i\\seq id\\talignment start\\talignment end\\tenvelope start\\tenvelope end\\thmm acc\\thmm name\\ttype\\thmm start\\thmm end\\thmm length\\tbit score\\tE-value\\tsignificance\\tclan' > $opts{'o'}/pfam.c.txt".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/pfam.c.txt -o $opts{'o'}/pfam.xlsx -desc pfam";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/orf.result",
						"$opts{'o'}/pfam.txt",
						"$opts{'o'}/pfam.xlsx",
						"$opts{'o'}/tmp",
					 ]
				},
				zip => {
					file => [
						"$opts{'o'}/pfam.c.txt",
					]
				}
			};
		}
	},

	# category: novelLncRNA
	"obtainNovelLncRNA" => {
		opts => {
			cnci=> {help_text => "CNCI.txt", type=>"file", required=>1},
			plek=> {help_text => "PLEK.txt", type=>"file", required=>1},
			pfam=> {help_text => "pfam.txt", type=>"file", required=>1},
			gtf=> {help_text => "potential_lncRNA.gtf", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-obtain_novel_lncRNA_by_codingpotential'}".
						" -cnci $opts{'cnci'}".
						" -plek $opts{'plek'}".
						" -pfam $opts{'pfam'}".
						" -o $opts{'o'}".
						" -gtf $opts{'gtf'}".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/coding_potential.summary.txt -o $opts{'o'}/coding_potential.summary.xlsx";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/coding_potential.summary.xlsx",
					 ],
				},
				zip => {
					file => [ 
						"$opts{'o'}/coding_potential.summary.txt",
						"$opts{'o'}/novel_lncRNA.gtf",
					 ],
				}
			};
		}
	},

	# category: novelLncRNA
	"mergeKnownNovelLncRNA" => {
		opts => {
			lncRNA_gtf=> {help_text => "reference lncRNA gtf", type=>"file"},
			novel_gtf=> {help_text => "novel lncRNA gtf", type=>"file", required=>1},
			g=> {help_text => "reference.fasta", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = ( $opts{'lncRNA_gtf'} ? 
						"cat $opts{'novel_gtf'} $opts{'lncRNA_gtf'} > $opts{'o'}/lncRNA.gtf" : 
						"cp $opts{'novel_gtf'} $opts{'o'}/lncRNA.gtf" ).
						" && $PATH_IN_ENV->{'gffread'} $opts{'o'}/lncRNA.gtf -g $opts{'g'} -w $opts{'o'}/lncRNA.fasta  && perl  $SCRIPT_PATH->{'LncRNA-LncRNA_Annotation'} -g $opts{'o'}/lncRNA.gtf -o $opts{'o'}/lncRNA_Annotation.xls";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				zip => {
					file => [ 
						"$opts{'o'}/lncRNA.fasta",
						"$opts{'o'}/lncRNA.gtf"
					 ],
				},
			};
		}
	},
};

1;
