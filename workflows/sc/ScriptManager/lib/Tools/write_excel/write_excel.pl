#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);
use lib $Bin;
use Excel::Writer::XLSX;
use utf8;
use open ":encoding(utf8)", ":std";

my ($in,$out,$deseq,$log2fc,$pval,$log2fc_col,$pval_col,$desc);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out,
        "i=s"=>\$in,
	"deseq!"=>\$deseq,
	"log2fc_col=i"=>\$log2fc_col,
	"log2fc=s"=>\$log2fc,
	"pval_col=i"=>\$pval_col,
	"pval=s"=>\$pval,
	"desc:s"=>\$desc,
);
&USAGE unless ($in && $out);
$log2fc_col||=6;
$pval_col||=7;
$log2fc=1 if !defined $log2fc;
$pval||=0.05;

print STDERR "converting $in to xlsx format...\n";
open IN,$in or die $!;

my $workbook = Excel::Writer::XLSX->new( $out );
die "Problems creating new Excel file: $!" unless defined $workbook;
my $worksheet = $workbook->add_worksheet();
my %format = (
	font  => 'Times New Roman',
	size  => 11,
	align => 'left',
	valign => 'vcenter',
	border => 1,
);
my %desc_format = (
        font  => 'Times New Roman',
        size  => 10,
        align => 'left',
        valign => 'vcenter',
	color => "#974706",
);

my $row=0;
my %width;
if($desc){
	if(-f $desc){
		open DESC,$desc or die $!;
	}elsif(-f "$Bin/description/$desc"){
		open DESC,"$Bin/description/$desc" or die $!;
	}else{
		die "Can't find $desc at $desc or $Bin/description/$desc!";
	}
	my @desc=<DESC>;
	chomp @desc;
	close DESC;
	foreach my $desc (@desc){
		$worksheet->set_row($row, 15.25);
		my $cur_format=$workbook->add_format(%desc_format);
		my @c=split /\t/,$desc;
		map { $worksheet->write($row, $_, $c[$_], $cur_format) } (0..$#c);
		$row++;
	}
}
my $thead=0;
while(<IN>){
	chomp;
	my @c=split /\t/;
	$worksheet->set_row($row, 15.25);
	my $cur_format=$workbook->add_format(%format);
	$cur_format -> set_bold(1) if $thead==0;
	if($deseq && $thead !=0){
		next if ($c[$log2fc_col-1] eq "NA" or $c[$pval_col-1] eq "NA");
		if(($c[$log2fc_col-1] >$log2fc) && ($c[$pval_col-1] < $pval)){
			$cur_format -> set_bg_color('#FFEAEA');
		}elsif(($c[$log2fc_col-1] < -$log2fc) && ($c[$pval_col-1] < $pval)){
			$cur_format -> set_bg_color('#CCFFCC');
		}
	}

	foreach my $col (0..$#c){
		if (!$width{$col} or $width{$col} < length($c[$col])){
                        $width{$col}= length($c[$col]);
                }
		#$cur_format->set_align('fill') if length($c[$col]) >=30;
		if($c[$col] =~ m/^[fh]tt?ps?:\/\//){
			$worksheet->write_string($row, $col, $c[$col], $cur_format);
		}elsif($c[$col] =~ /^([+-]?)(?=\d|\.\d)\d*(\.\d*)?([Ee]([+-]?\d+))?$/){
			#$cur_format->set_num_format(0x03);
			$cur_format->set_align('right');
        		$worksheet->write($row, $col, $c[$col], $cur_format);
		}else{
			#$cur_format->set_num_format(0x00);
			$cur_format->set_align('left');
			$worksheet->write($row, $col, $c[$col], $cur_format);
		}
       	}
	$worksheet->write($row, $#c+1, ' ');
	$row++;
	$thead++;
}
close IN;

foreach my $col (keys %width){
	my $width=$width{$col};
	$width=30 if($width{$col} >=30);
	$worksheet->set_column($col, $col, $width);
}

##########################################
#### sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i text_file -o xlsx_file 
Description:Turn text file to xlsx format
Options:
        -i <file>	text file, forced
        -o <file>	xlsx file, forced
	-deseq		if input file is a DESeq out file, please use this parameter to set background color for up and down rows, optional
	-log2fc		positive log2fc threthold, along with -deseq parameter,optional, default 1
	-log2fc_col	colomn number of log2fc, along with -deseq parameter,optional, default 6
	-pval		pval threthold , along with -deseq parameter,optional, default 0.05
	-pval_col	colomn number of pval, along with -deseq parameter,optional, default 7
	-desc		description string added to head of xlsx file,optional
        -h|help help
USAGE
        print$usage;
        exit;
}
