use strict;
use warnings;
use Bio::EnsEMBL::Registry;

my $species = $ARGV[0];

my $out="tRNAscan";
if(@ARGV==2){
	$out=$ARGV[1];
}
my $registry = 'Bio::EnsEMBL::Registry';
$registry->load_registry_from_db(
    -host => 'ensembldb.ensembl.org', # alternatively 'useastdb.ensembl.org'
    -user => 'anonymous'
);
my %h;
$h{-1} = '-';
$h{1} = '+';
my $slice_adaptor = $registry->get_adaptor( $species, 'Core', 'Slice' );
my @slices = @{ $slice_adaptor->fetch_all('chromosome') };
open R,">$out";
for (@slices){
    my @tRNAs = @{ $_->get_all_SimpleFeatures('tRNAscan') };
    foreach my $tRNA (@tRNAs) {
        printf R ( "%s\t%s\t%s\t%s\t%s\n",
            $_->seq_region_name(), $tRNA->start(), $tRNA->end() , $h{$tRNA->strand()}, 'tRNA_' . $tRNA->display_id());
    }
}
close R;
