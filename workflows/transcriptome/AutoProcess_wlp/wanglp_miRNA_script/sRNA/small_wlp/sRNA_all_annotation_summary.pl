#!perl -w
use strict;
use FindBin qw($Bin $Script);

my ($ann,$config,$outDir)=@ARGV;
die("Usage: perl $0 <all_annotation.txt> <config> <outDir> <PiR>\n\n") if(@ARGV==0);

my @kind;
if((@ARGV==4)and($ARGV[3] eq "piR")){
	@kind=("Known miRNA","Novel miRNA","piRNA","rRNA","snoRNA","snRNA","tRNA","unknown");
}else{
	@kind=("Known miRNA","Novel miRNA","rRNA","snoRNA","snRNA","tRNA","unknown");
}
#------------------------------------------------------
# read Config file
#------------------------------------------------------
# $short_sample{$short}=$sample;
my $short_sample=&CONFIG($config);

#------------------------------------------------------
# read annotation file
#------------------------------------------------------
#	$uniq{$sample}{$anno}++;
#	$total{$sample}{$anno}+=$count;
#	$kind{$anno}=1;
my ($kind,$total,$uniq)= &ANNO($ann,$short_sample);
my %kind=%{$kind};
my %total=%{$total};
my %uniq=%{$uniq};

#------------------------------------------------------
# output result
#------------------------------------------------------
my $outUniq="$outDir/all_annotation_summary_unique.txt";
my $outTotal="$outDir/all_annotation_summary_total.txt";
&OUTPUT($outTotal,\%total,\@kind);
&OUTPUT($outUniq,\%uniq,\@kind);

#------------------------------------------------------
# plot barplot
#------------------------------------------------------
my $Rscript="Rscript $Bin/sRNA_plot_all_annotation_result.R $outDir/all_annotation_summary_unique.txt $outDir/composition_uniq\n";
$Rscript.="Rscript $Bin/sRNA_plot_all_annotation_result.R $outDir/all_annotation_summary_total.txt $outDir/composition_total\n";

print ">>>>Plot command:\n";
print $Rscript."\n";
system($Rscript);
print "[END] at ".localtime()."\n\n";


sub OUTPUT{
	my $outFile=$_[0];
	my %Count=%{$_[1]};
	my @kind=@{$_[2]};

	print ">>> Output to $outFile \n                    < From ".(localtime())."_______";
	open R,">$outFile";
	print R "Sample\t".(join("\t",@kind))."\n";
	foreach my $sample (sort(keys %Count)) {
		my $term=$sample;
		foreach my $kind (@kind) {
			my $count=$Count{$sample}{$kind}||0;
			$term.="\t$count";
		}
		print R $term."\n";
	}
	close R;
	print " To ".(localtime()).">\n\n";

}


sub CONFIG{
	my $config=$_[0];
	my %short_sample;
	print ">>> Read $config \n                    < From ".(localtime())."_______";
	open F,$config;
	while (<F>) {
		next unless(/\S/);
		next if(/\^#/);
		chomp;
		my ($sample,$short)=(split("\t",$_))[0,3];
		$short_sample{$short}=$sample;
	}
	close F;
	print " To ".(localtime()).">\n\n";
	return(\%short_sample);
}



sub ANNO{
	my $ann=$_[0];
	my %short_sample=%{$_[1]};

	print ">>> Read $ann \n                    < From ".(localtime())."_______";
	my %kind;
	my (%total,%uniq);
	open A,$ann;
	while (<A>) {
		next unless(/\S/);
		next if(/^ID/);
		s/\t.*\t/\t/g;
		chomp;
		my ($seq,$anno)=split("\t",$_);
		my $sample=$seq;
		my $count=$seq;
		$sample=~s/_.*//g;
		$sample=$short_sample{$sample};
		$count=~s/.*x//g;
		$uniq{$sample}{$anno}++;
		$total{$sample}{$anno}+=$count;
		$kind{$anno}=1;
	}
	close A;
	print " To ".(localtime()).">\n\n";
	return(\%kind,\%total,\%uniq);
}
