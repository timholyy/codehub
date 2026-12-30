use strict;
use warnings;
use Bio::EnsEMBL::Registry;

my $species = $ARGV[0];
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
for (@slices){
    my @tRNAs = @{ $_->get_all_SimpleFeatures('tRNAscan') };
    foreach my $tRNA (@tRNAs) {
        printf( "%s\t%s\t%s\t%s\t%s\n",
            $_->seq_region_name(), $tRNA->start(), $tRNA->end() , $h{$tRNA->strand()}, 'tRNA_' . $tRNA->display_id());
    }
}
