open(IN,$ARGV[0]);
my %hash;
my %sample;

$header=<IN>;

#header
chomp($header);
my @a=split(/\t/,$header);
foreach my $x(1..$#a){
	$sample{$x}=$a[$x];
}

#OG
while(<IN>){
	chomp;
	my $taxa=0;
	my $genes=0;
	my @protein;
	my @b=split(/\t/,$_);

	foreach my $y (1..$#b){
		if($b[$y]=~/^$/){
			next;
		}
		$taxa++;
		my @c=split(/, /,$b[$y]);
		foreach my $z (@c){
			$z=~s/\s.*//;
			$genes++;
			my $z2="$z($sample{$y})";
			push (@protein,$z2);
		}
	}
	my $line=join(" ",@protein);
	print "$b[0]($genes genes,$taxa taxa):\t$line\n";

}
