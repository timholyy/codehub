open(IN,$ARGV[0]);

my %hash;
my $id;
while (<IN>) {
	chomp;
	if (/^>/){
		($id)=$_=~/>(\S+)/;
		$hash{$id}{seq}="";
	} else {
        $_=~tr/atcgn/ATCGN/;
		$hash{$id}{seq}.=$_;
	}
}


#NODE_1_length_636731_cov_64.569795      gb|CM022371.1|  407397  407774  2838595 2838218 minus   382     3698938 636731  Flammulina velutipes strain 6-3 chromosome 4, whole genome shotgun sequence

open(BLAST,$ARGV[1]);
my %hash2;
while(<BLAST>){
	chomp;
	my @a=split(/\t/,$_);
	$hash2{$a[1]}{$a[0]}{record}.="$_\n";
	$hash2{$a[1]}{$a[0]}{id}=$a[10];
	$hash2{$a[1]}{$a[0]}{glength}=$a[9];
	$hash2{$a[1]}{$a[0]}{slength}=$a[8];
}
foreach my $x (keys %hash2) {
	my $dir=$x;
	$dir=~s/\|//g;
	$dir=~s/(gb|ref)//;
	mkdir $dir;
	open(OUT1,">${dir}/blast_${dir}.txt");
	open(OUT2,">${dir}/${dir}.id.list");
	open(OUT3,">${dir}/contig_${dir}.fa");
	foreach my $y (sort {$hash2{$x}{$b}{slength}<=>$hash2{$x}{$a}{slength}} keys %{$hash2{$x}} ) {
		print OUT1 "$hash2{$x}{$y}{record}";
		print OUT2 "$y\n";
		print OUT3 ">$y\n$hash{$y}{seq}\n";

	}
	close(OUT1);
	close(OUT2);
	close(OUT3);
}
