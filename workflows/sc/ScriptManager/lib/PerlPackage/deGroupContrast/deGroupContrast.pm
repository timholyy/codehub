package PerlPackage::deGroupContrast::deGroupContrast;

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
our @EXPORT = qw(readGroup writeGroup readContrast createContrast writeContrast);
our @EXPORT_OK = qw(readGroup writeGroup readContrast createContrast writeContrast);

sub readGroup{
	my $group = $_[0];
	
    my %group;
    open GROUP, $group or die $!;
    my @lines = <GROUP>;
    close GROUP;

    chomp @lines;
    map { my @c = split /\t/; push @{$group{$c[0]}}, $c[1] } @lines; # s/\t/_vs_/; $_
	return \%group;
}

sub writeGroup{
	my $outfile = $_[0];
	my %group = %{$_[1]};

    open GROUP, ">$outfile" or die $!;
    map { my $group=$_; 
    		print GROUP join("\n", map { "$group\t$_" } @{$group{$group}} ), "\n"
    } keys %group;
    close GROUP;

	return $outfile;
}

sub readContrast{
	my $contrast=$_[0];
	
    my @contrast;
    open CON, $contrast or die $!;
    @contrast = <CON>;
    close CON;

    chomp @contrast;
    @contrast = map { [ split /\t/ ]  } @contrast; # s/\t/_vs_/; $_
	return @contrast;
}

sub createContrast{
	my $group =$_[0];

	my @group;
	if(-f $group){
	    open GROUP, $group or die $!;
	    my @lines=<GROUP>;
	    close GROUP;
	    chomp @lines;

	    #duplicate
	    my %count;
	    @group = grep { ++$count{ $_ } < 2 } map {(split /\t/)[0] } @lines; 
	}elsif(ref($group) eq "HASH"){
		@group = keys %{$group}; 
	}

	my @contrast;
    my $num = scalar @group;
    foreach my $i (1..(2**$num)){
    	my $tmp=$i;
        my @comb;
        foreach my $j (1..$num){
        	push @comb, $j-1 if($tmp & 1);
                $tmp=$tmp >> 1;
        }
        push @contrast, [ $group[$comb[0]], $group[$comb[1]] ] if(scalar @comb==2);
    }
	return @contrast;
}

sub writeContrast{
	my $outfile = $_[0];
	my @contrast = @{$_[1]};

    open CON, ">$outfile";
    map { print CON join("\t", $_->[0], $_->[1]), "\n" } @contrast;
	close CON;

	return $outfile;
}