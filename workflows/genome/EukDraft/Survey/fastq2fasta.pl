use strict;
use PerlIO::gzip;
my $inFile = shift;
my $outFile = shift;

die print "perl $0 inFile outFile\n" if($inFile eq "" || $outFile eq "");

open IN, "<:gzip(autopop)",$inFile or die $!;
open OUT, ">".$outFile or die $!;
while(<IN>){
	if ($_ =~ /^\@/ ){
		my $id = $_;
		chomp($id);
		$id =~ s/^\@/\>/g;
		my $seq = <IN>;
		chomp($seq);
		my $thrd = <IN>;
		if ($thrd =~ /^[\+|\-]/){
			print OUT $id."\n".$seq."\n";
			<IN>;
		} 
	}
}
close IN;
close OUT;

