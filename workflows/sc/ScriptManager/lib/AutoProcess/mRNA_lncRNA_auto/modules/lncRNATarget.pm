package modules::lncRNATarget;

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
	# category: lncRNATarget
	"lncRNACisTarget" => {
		opts => {
			lnc=> {help_text => "lncRNA.gtf", type=>"file", required=>1},
			r=> {help_text => "reference.gtf", type=>"file", required=>1},
			a=> {help_text => "Annotation.xls", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-findCisTarget'} -lnc $opts{'lnc'} -r $opts{'r'} -a $opts{'a'} -o $opts{'o'}/cis_target.xls".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/cis_target.xls -o $opts{'o'}/cis_target.xlsx";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/cis_target.xlsx",
					 ],
				},
				zip => {
					file => [ 
						"$opts{'o'}/cis_target.xls",
					 ],
				},
			};
		}
	},

	"lncRNATransTarget" => {
		opts => {
			A=> {help_text => "expressionFile1, fpkm", type=>"file", required=>1},
			B=> {help_text => "expressionFile2, fpkm", type=>"file", required=>1},
			a=> {help_text => "Annotation.xls", type=>"file", required=>1},
			p => {help_text => "pvalue, default %default", type=>"float", default=> 0.05},
			r=> {help_text => "correlation, default %default", type=>"float", default=>0.95},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "Rscript $SCRIPT_PATH->{'Interaction-co_expression'} -A $opts{'A'} -B $opts{'B'} -p $opts{'p'} -r $opts{'r'} -O $opts{'o'}/trans_target.tmp".
						" && sed -i '1c lncRNATransID\\tmRNAGeneID\\tPvalue\\tCorrelation' $opts{'o'}/trans_target.tmp".
						" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/trans_target.tmp -a $opts{'a'} -o $opts{'o'}/trans_target.xls -c 2".
						" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/trans_target.xls -o $opts{'o'}/trans_target.xlsx";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/trans_target.tmp",
						"$opts{'o'}/trans_target.xlsx",
					 ],
				},
				zip => {
					file => [ 
						"$opts{'o'}/trans_target.xls",
					 ],
				},
			};
		}
	},

	# category: lncRNATarget
	"DELncRNACisTarget" => {
		opts => {
			i=> {help_text => "mRNA_lncRNA cis_target.xls", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv=>1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-findDELncRNACisTarget'} -i $opts{'i'} -g $opts{'g'} -o $opts{'o'} @argv -log2fc $opts{'log2fc'} -pval $opts{'pval'}";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				},
			};
		}
	},

	# category: lncRNATarget
	"DELncRNATransTarget" => {
		opts => {
			trans=> {help_text => "mRNA_lncRNA trans_target.xls", type=>"file", required=>1},
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
		},
		argv=>1,
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-findDELncRNATransTarget'} -trans $opts{'trans'} -o $opts{'o'} @argv -log2fc $opts{'log2fc'} -pval $opts{'pval'}";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				},
			};
		}
	},

	"compareMrnaAndLncRNA" => {
		opts => {
			ref => {help_text => "reference.gtf", type=>"file", required=>1},
			lnc=> {help_text => "lncRNA.gtf", type=>"file", required=>1},
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'LncRNA-compareMrnaAndLncRNA'} -ref $opts{'ref'} -lnc $opts{'lnc'} -o $opts{'o'}";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					dir => [ $opts{'o'} ]
				},
			};
		}
	},

	"DELncRNACisTargetNetWork" => {
		opts => {
			cis => { help_text => "cis_target.xls", type=>"file", required=>1 },
			mRNALog2fc=> {help_text => "threthold of log2foldchange of mRNA, postive number, default %default", type=>"float", default => 1},
			mRNAPval=> {help_text => "threthold of pvalue of mRNA, default %default", type=>"float", default => 0.05},
			lncRNALog2fc=> {help_text => "threthold of log2foldchange of lncRNA, postive number, default %default", type=>"float", default => 1},
			lncRNAPval=> {help_text => "threthold of pvalue of lncRNA, default %default", type=>"float", default => 0.05},
			mRNAMode => {help_text => "'de' or 'all', only differential expression/all mRNA genes of an interaction pair can be in network, default %default", type=>"str", default => "de"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map { 
				my ($contrast, $deseq) = split /:/; 
				my ($deg, $deLnc) = split /,/, $deseq;
				"perl $SCRIPT_PATH->{'LncRNA-deLncRNACisTargetNetWork'}".
						" -deg $deg -deLnc $deLnc -cis $opts{'cis'} -o $opts{'o'}".
						" -mRNALog2fc $opts{'mRNALog2fc'} -mRNAPval $opts{'mRNAPval'} -mRNAMode $opts{'mRNAMode'}".
						" -lncRNALog2fc $opts{'lncRNALog2fc'} -lncRNAPval $opts{'lncRNAPval'}" 
        	} @argv;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = map { (split /:/)[0] } @argv;
			return {
				zip => {
					file => [ 
						( map { "$opts{'o'}/$_.attributes.txt"} @contrast ), 
						( map { "$opts{'o'}/$_.network.txt"} @contrast ), 
					]
				},
			};
		}
	},		

	"DELncRNATransTargetNetWork" => {
		opts => {
			trans => { help_text => "trans_target.xls", type=>"file", required=>1 },
			mRNALog2fc=> {help_text => "threthold of log2foldchange of mRNA, postive number, default %default", type=>"float", default => 1},
			mRNAPval=> {help_text => "threthold of pvalue of mRNA, default %default", type=>"float", default => 0.05},
			lncRNALog2fc=> {help_text => "threthold of log2foldchange of lncRNA, postive number, default %default", type=>"float", default => 1},
			lncRNAPval=> {help_text => "threthold of pvalue of lncRNA, default %default", type=>"float", default => 0.05},
			mRNAMode => {help_text => "'de' or 'all', only differential expression/all mRNA genes of an interaction pair can be in network, default %default", type=>"str", default => "de"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map { 
				my ($contrast, $deseq) = split /:/; 
				my ($deg, $deLnc) = split /,/, $deseq;
				"perl $SCRIPT_PATH->{'LncRNA-deLncRNATransTargetNetWork'}".
						" -deg $deg -deLnc $deLnc -trans $opts{'trans'} -o $opts{'o'}".
						" -mRNALog2fc $opts{'mRNALog2fc'} -mRNAPval $opts{'mRNAPval'} -mRNAMode $opts{'mRNAMode'}".
						" -lncRNALog2fc $opts{'lncRNALog2fc'} -lncRNAPval $opts{'lncRNAPval'}"  
        	} @argv;
			$self->commandController(\@commands, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = map { (split /:/)[0] } @argv;
			return {
				zip => {
					file => [ 
						( map { "$opts{'o'}/$_.attributes.txt"} @contrast ), 
						( map { "$opts{'o'}/$_.network.txt"} @contrast ), 
					]
				},
			};
		}
	},			
};

1;