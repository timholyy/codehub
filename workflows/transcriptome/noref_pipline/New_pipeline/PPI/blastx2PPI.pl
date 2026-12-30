#!perl -w
use strict;

my $USAGE=<< "USAGE";

Usage:
	perl  $0 <blast_out>  <PPI> <out>
		blast_out: blast results	
		PPI: /home/transcriptome/Database/string/tomato_4081/PPI.txt
		out: PPI.txt
		

USAGE
die ($USAGE) if(@ARGV==0);



my $blast=$ARGV[0];
my $PPI=$ARGV[1];
my $out=$ARGV[2];

my $query_ref=&ProBlast($blast);
&BlastPPI($query_ref,$PPI,$out);

sub ProBlast{
	my $blast_out=$_[0];
	print ">>> Process $blast_out\n";
	my (%redund,%query_ref);
	if($blast_out=~/gz$/){open F,"gunzip -dc $blast_out|"}else{open F,$blast_out};
	while (<F>) {
		next unless(/\S/);
		chomp;
		my ($query,$ref)=(split(/\t/,$_))[0,1];
		$query_ref{$ref}=$query;
		$ref=~s/^\d+\.//g;
		$query_ref{$ref}=$query;
		$ref=~s/\.\d+$//g;
		$query_ref{$ref}=$query;
		$ref=~s/^\d+\.//g;
		$query_ref{$ref}=$query;
		#print "$ref	$query\n";
		next if(exists $redund{$query});
		$redund{$query}=1;
	}
	close F;
	print ">>> Done Process $blast_out\n";
	return(\%query_ref);
}

sub BlastPPI{
	my %query_ref=%{$_[0]};
	my $PPI=$_[1];
	my $out=$_[2];
	my (%redund,%pair);
	print ">>> Process $PPI\n";
	open OUT,">$out";
	if($PPI=~/gz$/){open PPI,"gunzip -dc $PPI|"}else{open PPI,$PPI};
	while (<PPI>) {
		next if(/^protein/);
		next unless(/\S/);
		my ($n1,$n2,$s)=split(/\s/,$_);
		$n1=~s/^\d+\.//g;
		$n2=~s/^\d+\.//g;
		$s=$s/1000;
		next unless(exists $query_ref{$n1});
		next unless(exists $query_ref{$n2});
		#my @n1=(keys %{$query_ref{$n1}});
		#my @n2=(keys %{$query_ref{$n2}});
		#if(@n1>1){print "$n1\n"};
		#if(@n2>1){print "$n2\n"};
		next if($query_ref{$n1} eq $query_ref{$n2});
		next if(exists $pair{$query_ref{$n1}}{$query_ref{$n2}});
		next if(exists $pair{$query_ref{$n2}}{$query_ref{$n1}});
		$pair{$query_ref{$n1}}{$query_ref{$n2}}=1;
		print OUT "$query_ref{$n1}	$query_ref{$n2}	$s\n";
		
	}
	close PPI;
	close OUT;
	print ">>> Done Process $PPI\n";
}
