#!perl -w

my $usage=<<"USAGE";
	 Usage:
	perl $0 <dir_Of_DEGseq> <flag> <dir_output>
        #dir_Of_DEGseq:  contain files of all DESeq
        #flag:           prefix of DESeq results
        #dir_output:     [option] output directory
USAGE

die $usage unless(@ARGV>1);


my $dir=$ARGV[0];
my $flag=$ARGV[1];
my $out_dir=$ARGV[2]||".";
my %info;
opendir D,$dir;
foreach my $file (readdir(D)) {
	next unless(($file=~/$flag/));
	my ($case,$ctrl,$up,$down);
	
	if($file=~/$flag\.(.+)_vs_(.+)\.DESeq/){
		$case=$2;
		$ctrl=$1;
		#print $case."\t".$ctrl."\n";
	}
	$info{"$ctrl	$case"}{up}=0;
	$info{"$ctrl	$case"}{down}=0;
	#print "$dir/$file\n";
	open F,"$dir/$file";
	open UP,">$out_dir/$ctrl"."_vs_".$case.".UP.xls";
	open DOWN,">$out_dir/$ctrl"."_vs_".$case.".DOWN.xls";
	while (<F>) {
		if(/^id/){
			s/baseMeanA/$ctrl/g;
			s/baseMeanB/$case/g;
			print UP $_;
			print DOWN $_;			
			next;
		}
		my $head=$_,next if(/^id/);
		my @d=split(/\t/,$_);
		next if($d[6] eq "NA");
		next if($d[6]>0.05);
		next if($d[5] eq "NA");
		next if(abs($d[5])<1);
		if($d[5]>1){
			$info{"$ctrl	$case"}{up}++;
			print UP $_;
		}
		if($d[5]<(-1)){
			$info{"$ctrl	$case"}{down}++;
			print DOWN $_;
		}
		#print "file\n";
	}
	close F;
}
closedir D;

open R,">$out_dir/DEG_count.txt";
print R "Control	Case	Up-regulated Genes	Down-regulated Genes	Total DEGs\n";
foreach my $com (keys %info) {
	print R $com."\t".$info{$com}{up}."\t".$info{$com}{down}."\t".($info{$com}{down}+$info{$com}{up})."\n";
}
close R;
