#!perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $usage=<<"USAGE";
	Usage:
		perl $0 ReadCount group contrast dir

USAGE

die $usage if(@ARGV==0);

my ($ReadCount,$group,$contrast,$dir)=@ARGV;

my $tmp_contrast_dir="$dir/tmp_contrast";
my $tmp_DESeq_dir="$dir/tmp_DESeq";

if(-d "$dir/DESeq"){
	`rm -r "$dir/DESeq"`;
}
if(-d "$tmp_contrast_dir"){
	`rm -r "$tmp_contrast_dir"`;
}
if(-d "$tmp_DESeq_dir"){
	`rm -r "$tmp_DESeq_dir"`;
}
mkdir "$dir/DESeq";
mkdir "$tmp_contrast_dir";
mkdir "$tmp_DESeq_dir";



open F,"$contrast";
while (<F>) {
	next unless(/\S/);
	next if(/^\#/);
	my $tmp=$_;
	chomp($tmp);
	my $file_contrast=$tmp;
	$file_contrast=~s/\t/_vs_/g;
	open R,">$tmp_contrast_dir/$file_contrast";
	print R $tmp;
	close R;
	my $DESeq_command="run_DE_analysis.pl --matrix $ReadCount --method DESeq --samples_file $group --min_rowSum_counts 1 --contrasts $tmp_contrast_dir/$file_contrast --output $tmp_DESeq_dir/$file_contrast\n";
	if(-d "$tmp_DESeq_dir/$file_contrast"){`rm -r $tmp_DESeq_dir/$file_contrast `};
	print "\n\n$DESeq_command\n\n";
	`$DESeq_command `;
	if(-e "$tmp_DESeq_dir/$file_contrast/expression.$file_contrast.DESeq.DE_results"){
		my $sys_tmp="cp $tmp_DESeq_dir/$file_contrast/expression.$file_contrast.DESeq.DE_results $dir/DESeq\n";
		$sys_tmp.="$Bin/PROGRAM_addName miRNA -program miRNA -DESeq $tmp_DESeq_dir/$file_contrast/expression.$file_contrast.DESeq.DE_results -out_prefix $tmp_DESeq_dir/$file_contrast\n";
#		$sys_tmp.="rename 'miRNA' 'mRNA' $tmp_DESeq_dir/$file_contrast.miRNA.DESeq_results.txt\n";
		`$sys_tmp`;
	}else{
		`rm -r $tmp_DESeq_dir/$file_contrast\_local ` if(-d "$tmp_DESeq_dir/$file_contrast\_local");
		my $DESeq_local_command="run_DE_analysis.pl --matrix $ReadCount --method DESeq --samples_file $group --min_rowSum_counts 1 --contrasts $tmp_contrast_dir/$file_contrast --DESEQ_fitType local --output $tmp_DESeq_dir/$file_contrast\_local\n";
		print "\n\n$DESeq_local_command\n\n";
		`$DESeq_local_command `;
		my $sys_tmp="cp $tmp_DESeq_dir/$file_contrast\_local/expression.$file_contrast.DESeq.DE_results $dir/DESeq\n";
		$sys_tmp.="$Bin/PROGRAM_addName miRNA -program miRNA -DESeq $tmp_DESeq_dir/$file_contrast\_local/expression.$file_contrast.DESeq.DE_results -out_prefix $tmp_DESeq_dir/$file_contrast\n";
#		$sys_tmp.="rename 'miRNA' 'mRNA' $tmp_DESeq_dir/$file_contrast.miRNA.DESeq_results.txt\n";
		`$sys_tmp`;
		print "ERROR: The DESeq Analysis of $file_contrast was unfinished ,please try it by yourself!\n" unless(-f	"$tmp_DESeq_dir/$file_contrast\_local/expression.$file_contrast.DESeq.DE_results");

	}
}
close F;
