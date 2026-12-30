if( ! defined $ARGV[0]){
    print "perl ~/Script/fa_oneline.pl seq.fa coverage(option)\n";
    exit;
}

open(IN,$ARGV[0]);
my $cov;
if(defined $ARGV[1]){
    $cov=$ARGV[1];
}

my %hash;
my $id;
while (<IN>) {
	chomp;
	s/[\r\n]+$//;
	if (/^>/){
		$id=$_;
		push(@array,$_);
		$hash{$id}{seq}="";
	} else {
	        $_=~tr/atcg/ATCG/;
		$hash{$id}{seq}.=$_;
	}
}
if($cov){
    foreach my $x (sort{ length($hash{$b}{seq}) <=> length($hash{$a}{seq}) }keys %hash){
        my ($seqcov)=$x=~/>\S+_\d+_length_\d+_cov_(\d+)/;
        if($seqcov>$cov){
            my $len=length($hash{$x}{seq});
            print "${x}_Len:$len\n";
            print "$hash{$x}{seq}\n";
        }
    }
}else{
    foreach my $x (sort{ length($hash{$b}{seq}) <=> length($hash{$a}{seq}) }keys %hash){
    my $len=length($hash{$x}{seq});
    print "${x}_Len:$len\n";
    print "$hash{$x}{seq}\n";
    }
}


=pod
foreach my $x (sort{ length($hash{$b}{seq}) <=> length($hash{$a}{seq}) }keys %hash){
	my $len=length($hash{$x}{seq});
	print "${x}_Len:$len\n";
	print "$hash{$x}{seq}\n";
}
=cut

