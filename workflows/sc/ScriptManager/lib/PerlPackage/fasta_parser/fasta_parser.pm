#################################################
##  package name: fasta_parser
##  description: parse fasta
##  author: jianjie
##  date: 2018.8.13
##  version: 1.0
#################################################
package PerlPackage::fasta_parser::fasta_parser;

use strict;
use warnings;
use Data::Dumper;
use Carp qw(cluck);
use Exporter;

our @ISA = qw(Exporter);
our @EXPORT = qw(new next_seq reconstruct_fasta);
our @EXPORT_OK = qw(new next_seq reconstruct_fasta);
our $VERSION = 1.0;

my $fh;

## create a gtfparser object
## object attributes:
##      fh => a file handler to read gtf file
sub new {
        my $class = shift;

        my $self = {};
        if(fileno($_[0])){
                $self->{"fh"}=$_[0];
        }elsif(-f $_[0]){
                open $fh, ($_[0] =~ /\.gz$/ ? "gunzip -c $_[0] |" : $_[0] =~ /\.zip$/ ? "unzip -p $_[0]|" : "$_[0]") or die $!;
		$self->{"fh"}=$fh;
        }else{
                die "[ERROR] $_[0] is neither a file handler nor a file!\n";
        }
        bless $self, $class;
        return $self;
}

sub next_seq{
	my $self=shift;

        my $fh=$self->{"fh"};
	return undef if eof($fh);

	local $/=">";
	my $line = <$fh>;
	chomp $line;
	#for first >
	unless($line){
		$line = <$fh>;
        	chomp $line;
	}

	my ($desc,@seq)=split /\n/, $line;
        my $id=(split /\s+/,$desc)[0];
	my %seq=(id => $id, desc => $desc, seq => \@seq);
	return \%seq;
}

sub reconstruct_fasta{
	my $seq=$_[0];
	return ">".$seq->{"desc"}."\n".join("\n",@{$seq->{"seq"}})."\n";
}

1;
