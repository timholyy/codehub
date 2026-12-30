#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--input', '-i', required => 1, type => "Scalar", help => "input file or directory");
$arguments -> add_arg('--out1', required => 1, type => "Scalar", help => "output file or directory ");
$arguments -> add_arg('--out2', required => 1, type => "Scalar", help => "output file or directory ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################

my $dIn=$opt->input;
my $fOut=$opt->out1;
my $fOut2=$opt->out2;

my @samfiles=glob("$dIn/*/hq_isoforms.sorted.sam");
my @ignords=glob("$dIn/*/map.ignored_ids.txt");
my @abundance=glob("$dIn/*/map.collapsed.filtered.abundance.txt");

my %stats;
my %stats2;

foreach my $sam (@samfiles) {
	my ($sample)=$sam=~/([^\/]+)\/[^\/]+$/;
	my %trans;
	open SAM,$sam or die $!;
	while (<SAM>) {
		chomp $_;
		next if($_=~/^\@/);
		my @lines=split "\t",$_;
		$trans{$lines[0]}++;
	}
	close SAM;
	$stats{$sample}{"hq"}=scalar(keys %trans);
}

foreach my $file (@ignords) {
	my ($sample)=$file=~/([^\/]+)\/[^\/]+$/;
	open IN,$file or die $!;
	while (<IN>) {
		chomp $_;
		next if($_=~/^\s*$/);
		my @lines=split "\t",$_;
		$stats{$sample}{"unmap"}++ if($lines[1] =~/Unmapped/);
		$stats{$sample}{"LowIdentity"}++ if($lines[1] =~/Identity/);
		$stats{$sample}{"LowCoverage"}++ if($lines[1] =~/Coverage/);
	}
	close IN;
}


foreach my $file1 (@abundance) {
	my ($sample)=$file1=~/([^\/]+)\/[^\/]+$/;
	my $collapsed_num=`less $file1|grep -v "^#"|sed '1d'|wc -l`;
	$stats2{$sample}{"Collapsed_isoform"} = $collapsed_num
	}

print Dumper(\%stats);
open OUT,">".$fOut or die $!;
print OUT join("\t","sample","HQ isoform","Total mapped","Total mapped%","LowCoverage","LowCoverage%","Identity","Identity%"),"\n";
foreach my $sample (sort keys %stats) {
	my $totalhq=$stats{$sample}{"hq"};
	my $mapped=$stats{$sample}{"hq"}-$stats{$sample}{"unmap"};
	my $lowcov=$stats{$sample}{"LowCoverage"};
	my $lowidentity=$stats{$sample}{"LowIdentity"};
	print OUT join("\t",$sample,$totalhq,$mapped,sprintf("%.2f",$mapped*100/$totalhq),$lowcov,sprintf("%.2f",$lowcov*100/$mapped),$lowidentity,sprintf("%.2f",$lowidentity*100/$mapped)),"\n";
}

close OUT;

open OUT2,">".$fOut2 or die $!;
print OUT2 join("\t","sample","HQ isoform","Total mapped"),"\n";
foreach my $sample (sort keys %stats2) {
	my $totalhq=$stats{$sample}{"hq"};
        my $Collapsed_isoform=$stats2{$sample}{"Collapsed_isoform"};
	print OUT2 join("\t",$sample,$totalhq,$Collapsed_isoform);
}








#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################

sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
