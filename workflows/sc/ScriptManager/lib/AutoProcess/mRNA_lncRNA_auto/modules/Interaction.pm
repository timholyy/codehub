package modules::Interaction;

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
	# category: Interaction
	"lncRNAMiRNA" => {
		opts => {
			mir => {help_text => "miRNA.fasta", type=>"file", required=>1},			
			t => {help_text => "lncRNA.fasta", type=>"file", required=>1},		
		},
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			my $command;
			if($opts{'species'} eq "animal"){
				$command = "perl $SCRIPT_PATH->{'LncRNA-run_miranda'} -mir $opts{'mir'} -target $opts{'t'} -o $opts{'o'}".
                                                                                " && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/mirna_target.xls -o $opts{'o'}/mirna_target.xlsx"}else{
			$command = "psRobot_tar -s $opts{'mir'} -t $opts{'t'} -o $opts{'o'}/detail_target.txt".
                                " && less $opts{'o'}/detail_target.txt|grep '>' | sed 's/>//g' |sed 's/ .*\\t/\\t/g'|sed 's/ .*//g'|sed '1i miRNA\\tTarget' > $opts{'o'}/mirna_target.xls"." && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/mirna_target.xls -o $opts{'o'}/mirna_target.xlsx";}
                        $self->commandController($command, submit=>1,  );
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			return {
				rm => {
					file => [ 
						"$opts{'o'}/mirna_target.xls",
						"$opts{'o'}/mirna_target.xlsx",
					 ],
				},
				zip => {
					file => [ 
						"$opts{'o'}/miranda.out",
						"$opts{'o'}/mirna_target.xls",
					 ],
				}
			};
		}
	},	

	# category: Interaction
	"degPPI" => {
		opts => {
			pair => { help_text => "file of protein pairs that have interaction", type=>"file", required=>1 },			
			log2fc=> {help_text => "threthold of log2foldchange, postive number, default %default", type=>"float", default => 1},
			pval=> {help_text => "threthold of pvalue, default %default", type=>"float", default => 0.05},
			score => { help_text => "score for filter protein pairs in network", type=>"float", default=> 0.8 },	
			mode => { help_text => "'both' or 'either', both nodes/either node of an interaction pair in network should be differetial expression genes, default %default", type=>"float", default=> "both" },	
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my $command = "perl $SCRIPT_PATH->{'Interaction-degPPI'} -pair $opts{'pair'} -log2fc $opts{'log2fc'} -pval $opts{'pval'} -score $opts{'score'} -mode $opts{'mode'} -o $opts{'o'} @argv";
			$self->commandController($command, submit=>1);
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = map { my ($contrast)=$_=~/\w+\.(\S+_vs_\S+)\.\w+\.DE_results/; $contrast } @argv;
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
