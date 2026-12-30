#!perl -w
use strict;

use Getopt::Long;
use lib '/home/transcriptome/software/excel-writer-xlsx-master/lib';
use Excel::Writer::XLSX;

my ($in,$out,$col_num,$col_string);
GetOptions(
        "help|h" =>\&USAGE,
        "o=s"=>\$out,
        "i=s"=>\$in,
        "col_num=s"=>\$col_num,
        "col_string=s"=>\$col_string,
);
&USAGE unless($in && $out);

my @row_head=(1);
my %row_head;
my %col_num;
my %col_string;
my $flag;
%row_head=%{&array_keys(\@row_head)};
if(defined($col_num) && defined($col_string)){
	$flag="both";
	my @col_num=split(",",$col_num);
	my @col_string=split(",",$col_string);
	%col_num=%{&array_keys(\@col_num)};
	%col_string=%{&array_keys(\@col_string)};
}elsif(!defined($col_num) && defined($col_string)){
	$flag="string";
	my @col_string=split(",",$col_string);
	%col_string=%{&array_keys(\@col_string)};
}elsif(defined($col_num) && !defined($col_string)){
	my @col_num=split(",",$col_num);
	$flag="num";
	%col_num=%{&array_keys(\@col_num)};
}elsif(!defined($col_num) && !defined($col_string)){
	$flag="none";

}


my $workbook = Excel::Writer::XLSX->new( $out );
die "Problems creating new Excel file: $!" unless defined $workbook;
my $worksheet = $workbook->add_worksheet();

my $format = $workbook->add_format();
$format->set_align("center");
$format->set_align("vcenter");
$format->set_font("Times New Roman");
$format->set_size(10);
$format->set_border(1);

my $format_num = $workbook->add_format();
$format_num->set_align("right");
$format_num->set_align("vcenter");
$format_num->set_font("Times New Roman");
$format_num->set_size(10);
$format_num->set_border(1);
$format_num->set_num_format("#,##0");

my $format_character_long = $workbook->add_format();
$format_character_long->set_align("left");
$format_character_long->set_align("vcenter");
$format_character_long->set_font("Times New Roman");
$format_character_long->set_size(10);
$format_character_long->set_border(1);


my $format_head = $workbook->add_format();
$format_head->set_align("center");
$format_head->set_align("vcenter");
$format_head->set_font("Times New Roman");
$format_head->set_size(11);
$format_head->set_border(1);
$format_head->set_bold(1);

my %URL_format = (
	align => "left",
	valign => "vcenter",
	font => "Times New Roman",
	size => 10, 
	border => 1,
);
#my $URL_format= $workbook->add_format(%URL_format);

open IN,$in or die $!;
my $row=0;
my %width;
my %row;
my %row_bg;
my %column;
while(<IN>){
	next unless(/\S/);
	chomp;
	my @d=split /\t/;
	if($d[$#d] eq "Up Regulation"){
		$row_bg{$row}="red";
	}
	if($d[$#d] eq "Down Regulation"){
		$row_bg{$row}="green";
	}
	foreach my $col (0..$#d){
		if(exists $width{$col}){
			if($width{$col}<length(uc($d[$col]))){
				$width{$col}=length(uc($d[$col]));
			}
		}else{
			$width{$col}=length(uc($d[$col]));
		}
		if(exists($row_head{$row})){
			$row{$row}="row_head";
			$width{$col}+=2;
		}
		
		if((($flag eq "string") and (exists $col_string{$col})) or ($flag eq "none") or (($flag eq "num") and (!exists $col_num{$col}))){
			$column{$col}="string";
		}elsif((($flag eq "num") and (exists $col_num{$col}))  or (($flag eq "string") and (!exists $col_string{$col}))){
			$column{$col}="num";
		}
	}
	$row++;
}
close IN;

my $current_format = $workbook->add_format();
$row=0;
open IN,$in or die $!;
while(<IN>){
	next unless(/\S/);
	chomp;
	my @d=split /\t/;
	foreach my $col (0..$#d){
		my $width=$width{$col};
		if($column{$col} eq "string"){
			if($width >=30){
				$current_format=$format_character_long;
			}else{
				$current_format=$format;
			}
		}else{
			$current_format=$format_num;
		}
		if($d[$col]=~/^http/){
			$current_format = $workbook->add_format(%URL_format);
			$worksheet->write_string($row, $col, $d[$col],$current_format);
		}	
		if((exists $row{$row}) and ($row{$row} eq "row_head")){
			$current_format=$format_head;
			
		}

#		if((exists $row_bg{$row}) and ($row_bg{$row} eq "red")){
#			$current_format->set_bg_color('red');
#			print "red\t";
#		}elsif((exists $row_bg{$row}) and ($row_bg{$row} eq "green")){
#			$current_format->set_bg_color('green');
#			print "green\t";
#		}else{
#			$current_format->set_bg_color("white");
#			print "white\t";
#		}
		
		$worksheet->write($row, $col, $d[$col],$current_format) unless($d[$col]=~/^http/);
	}
	$worksheet->write($row, scalar(@d), " ");
	$worksheet->set_row($row,15.5);
	$row++;
}
close IN;

foreach my $col(sort {$a<=>$b}(keys %width)){
	my $width=$width{$col};
	if($width >=50){$width=50};
	$worksheet->set_column($col,$col,$width);
}


sub USAGE{
        my $usage=<<"USAGE";

	\"This script can turn text file to xlsx format.\"

	Usage:
		perl $0 -i <text_file> -o <xlsx_file>
	
	Options:
		-i <file>       text file, forced
		-o <file>       xlsx file, forced
		-col_num (option) <numeric splited by comma >, e.t. "1,2,3", choose numeric type column
		-col_string (option) <numeric splited by comma >, e.t. "4,5,6", choose string type column

USAGE
        print $usage;
        exit;
}
sub array_keys{
	my @array=@{$_[0]};
	my %keys;
	foreach my $array (@array) {
		$array--;
		$keys{$array}=1;
	}
	return(\%keys);
}
