open(FA,$ARGV[0]); #Reference_Sequence.fa
open(SNP,$ARGV[1]); #snp.vcf
my %hash;
my $id;
while (<FA>) {
	chomp;
	if (/^>/){
		($id)=$_=~/>(\S+)/;
		$hash{$id}{seq}="";
	} else {
        $_=~tr/atcgn/ATCGN/;
		$hash{$id}{seq}.=$_;
	}
}


#CHROM0  POS1     ID2      REF3     ALT4     QUAL5    FILTER6  INFO7    FORMAT8  XH1_SM9
#NC_005967.2     1104    .       G       A       480.77  SnpCluster

while(<SNP>){
	chomp;
	if(/^##contig=/){
		my ($chr,$len)=$_=~/contig=<ID=([^,]+),length=(\d+)>/;
		$hash{$chr}{len}=$len;
	}elsif(/^#/){
		next;
	}else{
	}

	my @a=split(/\t/,$_);

	if($a[4]=~/,/){
		next;
	}

	if($a[1]>5 && $hash{$a[0]}{len}-$a[1]>4){
		my $seq1=substr($hash{$a[0]}{seq},$a[1]-6,11);
		$seq1=~s/^(.{5}).(.{5})$/\1$a[4]\2/;
		my $out=join("\t",split("",$seq1));
		print "$out\n";
	}
}
