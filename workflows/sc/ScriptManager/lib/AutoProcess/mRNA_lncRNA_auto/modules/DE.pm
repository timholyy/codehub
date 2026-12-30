package modules::DE;

use strict;
use warnings;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use ScriptManager;
use PerlPackage::deGroupContrast::deGroupContrast;

our @ISA = qw(Exporter);
our @EXPORT = qw(modules readGroup writeGroup readContrast createContrast writeContrast);
our @EXPORT_OK = qw(modules readGroup writeGroup readContrast createContrast writeContrast);

our $modules ={
	# category: DE
	"mRNADESeq" => {
		opts => {
			i=> {help_text => "read_count", type=>"file", required=>1},
			g => {help_text => "group.txt", type=>"file", required=>1},
			c=> {help_text => "contrast.txt", type=>"file"},
			a => {help_text => "Annotation.xls", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = $opts{'c'} ? readContrast($opts{'c'}) : createContrast($opts{'g'});

			my $prefix = basename($opts{'i'});
	        my $command = "perl $SCRIPT_PATH->{'DE-runDESeq'} -i $opts{'i'} -g $opts{'g'}".($opts{'c'} ? " -c $opts{'c'}" : "")." -o $opts{'o'}/DESeq".
	        							" && perl $SCRIPT_PATH->{'DE-DEG_stat'} -o $opts{'o'} -log2FC $opts{'log2fc'} -Pval $opts{'pval'} ".join(" ", map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results"} @contrast);
	        $self->commandController($command, submit=>1);

	        $self->checkInterFile(map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results"} @contrast);

	        my @commands = map {
	        	my $contrast = "$_->[0]_vs_$_->[1]";
	        	"perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq_Results/$prefix.$contrast.DESeq.DE_results.Up -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xlsx".
	        	" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq_Results/$prefix.$contrast.DESeq.DE_results.Down -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xlsx".
	        	" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq/$prefix.$contrast.DESeq.DE_results -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.xlsx  -deseq"
        	} @contrast;
			$self->commandController(\@commands, cmdName=>"DESeqResults", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = $opts{'c'} ? readContrast($opts{'c'}) : createContrast($opts{'g'});
			my $prefix = basename($opts{'i'});

			return {
				rm => {
					 dir => [
						 "$opts{'o'}/DESeq/tmp/default",
						 "$opts{'o'}/DESeq/tmp/local",
					 	"$opts{'o'}/DE_list",
					 	"$opts{'o'}/DESeq_Results",
					 ]
				},
				zip => {
					file => [ map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results"} @contrast  ]
				}
			};
		}
	},

	# category: DE
	"mRNAGSEA" => {
		opts => {
			i=> {help_text => "fpkm", type=>"file", required=>1},
			g => {help_text => "group.txt", type=>"file", required=>1},
			c=> {help_text => "contrast.txt", type=>"file"},
			a => {help_text => "Annotation.xls", type=>"file", required=>1},
			org => {help_text => "3-letter abbreviation for organisms in KEGG", type=>"str"},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};

			my $commands ="python3 $SCRIPT_PATH->{'DE-GSEA'} -A $opts{'a'} -o $opts{'o'} -org $opts{'org'} --use_genename --item_type Ref  ".
							" --fpkm $opts{'i'} --group $opts{'g'} --contrast $opts{'c'} ";
	        $self->commandController($commands, submit=>1);
		},
                cleanList => sub {
                        my $self = shift;
                        my %opts = %{$_[0]};

                        return { };
                }
	},

	# category: DE
	"mRNA_diffTF" => {
		opts => {
			tf => {help_text => "TF.detail.xls", type=>"file", required=>1},
		},		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};

			my $commands ="python3 $SCRIPT_PATH->{'DE-diffTF'} -d $opts{'deseq_dir'} -t $opts{'tf'} -o $opts{'o'}  -l $opts{'l'} -p $opts{'p'}";
	        $self->commandController($commands, submit=>1);
		},
                cleanList => sub {
                        my $self = shift;
                        my %opts = %{$_[0]};

                        return { };
                }
	},

	# category: DE
	"lncRNADESeq" => {
		opts => {
			i=> {help_text => "read_count", type=>"file", required=>1},
			g => {help_text => "group.txt", type=>"file", required=>1},
			c=> {help_text => "contrast.txt", type=>"file"},
			a => {help_text => "Annotation.xls", type=>"file", required=>1},
			lnc => {help_text => "lncRNA.gtf", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = $opts{'c'} ? readContrast($opts{'c'}) : createContrast($opts{'g'});

			my $prefix = basename($opts{'i'});
	        my $command = "perl $SCRIPT_PATH->{'DE-runDESeq'} -i $opts{'i'} -g $opts{'g'}".($opts{'c'} ? " -c $opts{'c'}" : "")." -o $opts{'o'}/DESeq".
	        							" && perl $SCRIPT_PATH->{'DE-abstract_DE_lncRNA'} -lnc $opts{'lnc'} -o $opts{'o'}/DESeq ".join(" ", map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results"} @contrast).
	        							" && perl $SCRIPT_PATH->{'DE-DEG_stat'} -o $opts{'o'} -log2FC $opts{'log2fc'} -Pval $opts{'pval'} ".join(" ", map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @contrast);
	        $self->commandController($command, submit=>1);

	        $self->checkInterFile(map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @contrast);

	        my @commands = map {
	        	my $contrast = "$_->[0]_vs_$_->[1]";
	        	"perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq_Results/$prefix.$contrast.lncRNA.DE_results.Up -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Up.xlsx".
	        	" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq_Results/$prefix.$contrast.lncRNA.DE_results.Down -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.Down.xlsx".
	        	" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/DESeq/$prefix.$contrast.lncRNA.DE_results -a $opts{'a'} -o $opts{'o'}/DESeq_Results/$contrast.DESeq.xls".
	        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/DESeq_Results/$contrast.DESeq.xls -o $opts{'o'}/DESeq_Results/$contrast.DESeq.xlsx -deseq"
        	} @contrast;
			$self->commandController(\@commands, cmdName=>"DESeqResults", submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = $opts{'c'} ? readContrast($opts{'c'}) : createContrast($opts{'g'});
			my $prefix = basename($opts{'i'});

			return {
				rm => {
					 dir => [
						 "$opts{'o'}/DESeq/tmp/default",
						 "$opts{'o'}/DESeq/tmp/local",
					 	"$opts{'o'}/DE_list",
					 	"$opts{'o'}/DESeq_Results",
					 ]
				},
				zip => {
					file => [ 
						map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].lncRNA.DE_results"} @contrast,
						map { "$opts{'o'}/DESeq/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results"} @contrast  
					]
				}
			};
		}
	},

	# category: DE
	"heatmap" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
			g=> {help_text => "group.txt", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'DE-run_heatmap'} -g $opts{'g'} -fpkm $opts{'fpkm'} -o $opts{'o'} -log2fc $opts{'log2fc'} -pval $opts{'pval'} @argv".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/all.heatmap.txt -o $opts{'o'}/all.heatmap.xlsx".
										" && ".join( " && ", map { 
											my ($contrast)=basename($_)=~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/;
											"perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast.heatmap.txt -o $opts{'o'}/$contrast.heatmap.xlsx" 
										} @argv );
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					 dir => [ $opts{'o'} ]
				}
			};
=cut
			my @contrast = map { my ($contrast)=$_=~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/; $contrast } @argv;
			return { 
				rm => {
					file => [ 
						"$opts{'o'}/all.heatmap.xlsx",
						( map { "$opts{'o'}/$_.heatmap.xlsx"} @contrast ), 
					]
				},
				zip => {
					file => [ 
						( map { "$opts{'o'}/$_.heatmap.txt"} @contrast ), 
					]
				},
			};
		}
	},

	# category: DE
	"trend" => {
		opts => {
			fpkm=> {help_text => "fpkm file", type=>"file", required=>1},
			g=> {help_text => "group.txt", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "cat ".join(" ", @argv)." | awk '{if((\$6 > $opts{'log2fc'} || \$6 < -$opts{'log2fc'}) && \$7 < $opts{'pval'} ){print \$1}}'".
                                        " | sort | uniq > $opts{'o'}/all.DEG_list".
                                        " && Rscript $SCRIPT_PATH->{'DE-heatmap'} -l $opts{'o'}/all.DEG_list -exp $opts{'fpkm'} -sample $opts{'g'} -prefix $opts{'o'}/all -trend".
                                        " && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/all_cluster.txt -o $opts{'o'}/all_cluster.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

=pod
			return {
				rm => {
					 dir => [ $opts{'o'} ]
				}
			};
=cut

			return { 
				rm => {
					file => [ 
						( map { "$opts{'o'}/allclust$_\_log2_scaled_fpkm.matrix" } (1..9) ), 
						"$opts{'o'}/all_cluster.xlsx",
						"$opts{'o'}/all.heatmap.txt",
						"$opts{'o'}/all.name.pdf",
						"$opts{'o'}/all.name.png",
						"$opts{'o'}/all.pdf",
						"$opts{'o'}/all.png",
					]
				},
				zip => {
					file => [ 
						"$opts{'o'}/all.heatmap.txt" 
					]
				},
			};
		}
	},

	# category: DE
	"venn" => {
		opts => {
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
			a => {help_text => "Annotation.xls", type=>"file", required=>1},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'DE-diff_gene_venn'} ".join(" ", @argv)." -o $opts{'o'} -log2FC $opts{'log2fc'} -Pval $opts{'pval'}"." && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/diff_gene_of_all_groups.txt -a $opts{'a'} -o $opts{'o'}/diff_gene_of_all_groups.xls".
										" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/diff_gene_of_all_groups.xls -o $opts{'o'}/diff_gene_of_all_groups.xlsx";
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					 file => [ 
					 	"$opts{'o'}/diff_gene_of_all_groups.xlsx" 
					 ]
				}
			};
		}
	},

	# category: DE
	"V_MA" => {
		opts => {
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "echo '".join("\n", map { my ($contrast)=basename($_)=~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/; $contrast."\t".$_ } @argv)."' > $opts{'o'}/files".
										" && Rscript $SCRIPT_PATH->{'DE-volcano_MA'} $opts{'o'}/files $opts{'o'} $opts{'pval'} ".(2**$opts{'log2fc'});
			$self->commandController($command);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			
=pod
			return {
				rm => {
					 dir => [ $opts{'o'} ]
				}
			};
=cut 
			return { };
		}
	},

	# category: DE
	"exonDEXSeq" => {
		opts => {
			group => {help_text => "group.txt", type=>"file", required => 1},
			contrast=> {help_text => "contrast.txt", type=>"file", required => 1},
			gtf=> {help_text => "reference.gtf, either -gtf or -gff should be given", type=>"file"},
			gff=> {help_text => "DEXSeq.gff, a gff generated by dexseq_prepare_annotation.py from reference.gtf, either -gtf or -gff should be given", type=>"file"},
			str_spec=> {help_text => "strand-specific, first or second or no", type=>"str", default => "no"},
			p=> {help_text => "padj to filter genes in DEXSeq result, default %default", type=>"float", default => 0.05},
			t=> {help_text => "max threads number, if it exceeds sample number or contrast pair number, actually use sample number or contrast pair number instead, default %default", type=>"int", default => 8},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'DE-exon_DEXSeq'} -group $opts{'group'} -contrast $opts{'contrast'} @argv".
										( $opts{'gtf'} ? " -gtf $opts{'gtf'} " : " -gff $opts{'gff'}").
										" -str_spec ". ( $opts{'str_spec'} eq "first" ? "reverse" : $opts{'str_spec'} eq "second" ? "yes" : "no" ).
										" -p $opts{'p'} -o $opts{'o'}";
			$self->commandController($command, submit=>1, p => 4);
			$command="cd $opts{'o'} && ls |grep _vs_|xargs  tar -zcf all.exonDEXSeq.tar.gz ";
			$self->commandController($command, submit=>0, p => 1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			
			return {
				zip => {
					 dir => [ $opts{'o'} ]
				}
			};
		}
	},

	# category: DE
	"genomeCircos" => {
		opts => {
			c => {help_text => "cytoBand.txt", type=>"file", required => 1},
			g=> {help_text => "reference.gtf", type=>"file", required => 1},
			chr_list => {help_text => "chromosome list to plot, one chromosome per line", type=>"file"},
			t => {help_text => "gene or transcript, default %default", type=>"str", default => "gene"},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'DE-genome_circlize'} -c $opts{'c'} -g $opts{'g'} -t $opts{'t'}".
										( $opts{'chr_list'} ? " -chr_list $opts{'chr_list'}" : "" ).
										" -o $opts{'o'} -log2fc $opts{'log2fc'} -pval $opts{'pval'} @argv";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			
			return {
				zip => {
					 dir => [ $opts{'o'} ]
				}
			};
		}
	},
};

1;
