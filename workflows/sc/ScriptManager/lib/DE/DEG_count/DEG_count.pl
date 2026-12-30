#!perl -w

my $usage=<<"USAGE";
	 Usage:
	perl $0 <dir_Of_DEGseq> <flag> <dir_list> <dir_venn>
        #dir_Of_DEGseq: contain files of all DESeq
        #flag:          prefix of DESeq results
        #dir_list:      [option]output directory for A_vs_B.DOWN.list, A_vs_B.UP.list,A_vs_B.list ,default .
        #dir_venn:      [option] output directory for diff_gene_of_all_groups.txt ,default .
        #pvalue:        default 0.05
        #foldchange     2
USAGE
print "\n---------------------------------\n[perl] $0\n---------------------------------\n";
die $usage unless(@ARGV>1);


my $dir=$ARGV[0];
my $flag=$ARGV[1];
my $out_dir=$ARGV[2]||".";
my $dir_venn=$ARGV[3]||".";
my $pvalue=$ARGV[4]||0.05;
my $fc=$ARGV[5]||2;
my $logfc=log($fc)/log(2);

my %info;
my %all_list;
my %all_DESeq;
opendir D,$dir;
foreach my $file (readdir(D)) {
	next unless(($file=~/$flag/));
	my ($case,$ctrl,$up,$down);
	
	if($file=~/$flag\.(.+)_vs_(.+)\.DESeq/){
		$case=$2;
		$ctrl=$1;
		#print $case."\t".$ctrl."\n";
	}
	my $cmd="sed -i '1s/baseMeanA/baseMean_$ctrl/;1s/baseMeanB/baseMean_$case/;1s/foldChange/foldChange($case\\/$ctrl)/' $dir/$file" ;
	`$cmd`;

	$info{"$ctrl	$case"}{up}=0;
	$info{"$ctrl	$case"}{down}=0;
	#print "$dir/$file\n";
	open F,"$dir/$file";
	open UP,">$out_dir/$ctrl"."_vs_".$case.".UP.list";
	open DOWN,">$out_dir/$ctrl"."_vs_".$case.".DOWN.list";
	open LIST,">$out_dir/$ctrl"."_vs_".$case.".list";
	while (<F>) {
		if(/^id/){
			s/baseMeanA/$ctrl/g;
			s/baseMeanB/$case/g;
			#print UP $_;
			#print DOWN $_;			
			next;
		}
		my $head=$_,next if(/^id/);
		my @d=split(/\t/,$_);
		$all_DESeq{$d[0]}{"$ctrl\_vs_$case"}{pval}=$d[6];
		$all_DESeq{$d[0]}{"$ctrl\_vs_$case"}{log2_fc}=$d[5];
		$all_DESeq{$d[0]}{"$ctrl\_vs_$case"}{de}="-";
		next if($d[6] eq "NA");
		next if($d[6]>$pvalue);
		next if($d[5] eq "NA");
		next if(abs($d[5])<$logfc);
		if($d[5]>$logfc){
			$info{"$ctrl	$case"}{up}++;
			print UP $d[0],"\n";
			print LIST $d[0],"\n";
			$all_list{$d[0]}=1;
			$all_DESeq{$d[0]}{"$ctrl\_vs_$case"}{de}="up";
		}
		if($d[5]<(-1*$logfc)){
			$info{"$ctrl	$case"}{down}++;
			print DOWN $d[0],"\n";
			print LIST $d[0],"\n";
			$all_list{$d[0]}=1;
			$all_DESeq{$d[0]}{"$ctrl\_vs_$case"}{de}="down";
		}
		#print "file\n";
	}
	close F;
}
closedir D;
close UP;
close DOWN;
close LIST;
open R,">$out_dir/all_DESeq_list";
foreach my $id(sort(keys %all_list)){
	print R "$id\n";
}
close R;
open R,">$out_dir/DEG_count.txt";
print R "Control	Case	Up-regulated Genes	Down-regulated Genes	Total DEGs\n";
foreach my $com (keys %info) {
	print R $com."\t".$info{$com}{up}."\t".$info{$com}{down}."\t".($info{$com}{down}+$info{$com}{up})."\n";
}
close R;


my @head_2=("gene_id");
map {
	s/\t/_vs_/g;
	push @head_2,"$_\_de";
	push @head_2,"$_\_log2fc";
	push @head_2,"$_\_pval";
} (sort(keys %info));
open R,">$dir_venn/diff_gene_of_all_groups.txt";
print R (join("\t",@head_2))."\n";
foreach my $name (sort(keys %all_DESeq)) {
	my $this_deg="$name";
	foreach my $contrast (sort(keys %info)) {
		$contrast=~s/\t/_vs_/g;
		my $de=$all_DESeq{$name}{$contrast}{de}||"-";
		my $log2_fc=$all_DESeq{$name}{$contrast}{log2_fc}||"-";
		my $pval=$all_DESeq{$name}{$contrast}{pval}||"-";
		$this_deg.="\t$de\t$log2_fc\t$pval";
	}
	print R "$this_deg\n";
}
close R;
