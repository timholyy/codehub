#!perl -w
use strict;

my $GO=$ARGV[0];
my $out="GO.txt";

#my $GO="b2g_result.annot";
my %GO;
open F,$GO;
while (<F>) {
	next unless(/\S/);
	chomp;
	my @d=split(/\t/,$_);
	$GO{$d[0]}{$d[1]}=1;
}
close F;

open R,">GO.txt";
foreach my $ID (sort(keys %GO)) {
	my $GO_d=join(";",(keys %{$GO{$ID}}));
	print R "$ID	$GO_d\n";
}
close R;
