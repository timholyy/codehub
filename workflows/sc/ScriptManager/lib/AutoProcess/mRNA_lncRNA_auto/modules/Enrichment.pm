package modules::Enrichment;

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
	# category: Enrichment
	"mRNAEnrichment" => {
		opts => {
			a => {help_text => "Annotation", type=>"file", required=>1},
			org => {help_text => "3-letter abbreviation for organisms in KEGG", type=>"str"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map {
				my ($contrast, $degLists) = split /:/; 
				my ($up, $down) = split /,/, $degLists;
		        "perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -up $up -down $down -o $opts{'o'}/$contrast -Annotation $opts{'a'}".
		        	( $opts{'org'} ? " -org $opts{'org'}" : "").
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast/GO_enrichment.xls -o $opts{'o'}/$contrast/GO_enrichment.xlsx".
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast/KEGG_enrichment.xls -o $opts{'o'}/$contrast/KEGG_enrichment.xlsx".
		        "  \n perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -l $up  -o $opts{'o'}/$contrast.UP -Annotation $opts{'a'}".
		        	( $opts{'org'} ? " -org $opts{'org'}" : "").
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast.UP/GO_enrichment.xls -o $opts{'o'}/$contrast.UP/GO_enrichment.xlsx".
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast.UP/KEGG_enrichment.xls -o $opts{'o'}/$contrast.UP/KEGG_enrichment.xlsx".
		        "  \n  perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -l $down -o $opts{'o'}/$contrast.DOWN -Annotation $opts{'a'}".
		        	( $opts{'org'} ? " -org $opts{'org'}" : "").
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast.DOWN/GO_enrichment.xls -o $opts{'o'}/$contrast.DOWN/GO_enrichment.xlsx".
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast.DOWN/KEGG_enrichment.xls -o $opts{'o'}/$contrast.DOWN/KEGG_enrichment.xlsx";
	        } @argv;
	        $self->commandController(\@commands, submit=>1,queue=>"psnpublic");
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @contrast = map { (split /:/)[0] } @argv;

			return {
				rm => {
					 dir => [ 
					 	(map { "$opts{'o'}/TMP/$_" } @contrast)
					]
				}
			};
		}
	},

	# category: Enrichment
	"lncRNAEnrichment" => {
		opts => {
			a => {help_text => "Annotation", type=>"file", required=>1},
			org => {help_text => "3-letter abbreviation for organisms in KEGG", type=>"str"},
		},
		argv => 1,		
		module => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};

			my @commands = map {
				my ($contrast, $list) = split /:/; 
		        "perl $SCRIPT_PATH->{'Enrichment-Gene_enrichment'} -l $list -o $opts{'o'}/$contrast -Annotation $opts{'a'}".
		        	( $opts{'org'} ? " -org $opts{'org'}" : "").
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast/GO_enrichment.xls -o $opts{'o'}/$contrast/GO_enrichment.xlsx".
		        	" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast/KEGG_enrichment.xls -o $opts{'o'}/$contrast/KEGG_enrichment.xlsx".
				" && sed \'1iGene ID\' $list > $opts{'o'}/$contrast/gene.txt".
				" && perl $SCRIPT_PATH->{'Annotation-add_Annotation'} -i $opts{'o'}/$contrast/gene.txt -a $opts{'a'} -o $opts{'o'}/$contrast/gene.xls".
				" && perl $SCRIPT_PATH->{'Tools-write_excel'} -i $opts{'o'}/$contrast/gene.xls -o $opts{'o'}/$contrast/gene.xlsx";
	        } @argv;
	        $self->commandController(\@commands, submit=>1,queue=>"psnpublic");
		},
		cleanList => sub {
			my $self = shift;
			my %opts = %{$_[0]};
			my @argv = @{$_[1]};
			
			my @contrast = map { (split /:/)[0] } @argv;
			return {
				rm => {
					 dir => [ 
					 	(map { "$opts{'o'}/TMP/$_" } @contrast)
					]
				}
			};
		}
	},

};

1;
