#!/usr/bin/perl -w
use strict;
use Excel::Writer::XLSX;

my $filepath = $ARGV[0];

my $workbook = Excel::Writer::XLSX -> new($filepath."GO.xlsx");                                 #创建GO.xlsx
my $all = $workbook -> add_format(align => "left");                       #设置格式（字体，向左对齐）
my $color = $workbook -> add_format(bg_color => "yellow", align => "left");
my $bold = $workbook -> add_format(bold => 1,align => "left");


#sheet1---------BP.txt
my $worksheet1 = $workbook -> add_worksheet("BP");
$worksheet1 -> set_column('B:B', 12);
$worksheet1 -> set_column('C:C', 55);
$worksheet1 -> set_column('D:D', 20);

my $in1 = $filepath."BP.txt";
open my $fh1, $in1 or print "Cannot open $in1";

my @colname_sheet1 = split /\t/, <$fh1>;
$worksheet1 -> write(0, 0, \@colname_sheet1, $bold);

while(<$fh1>){
	chomp;
	my @row1 = split /\t/, $_;
	$worksheet1 -> write($.-1, 0, \@row1, $all);
}
close $fh1;


#sheet2---------MF.txt
my $worksheet2 = $workbook -> add_worksheet("MF");
$worksheet2 -> set_column('B:B', 12);
$worksheet2 -> set_column('C:C', 55);
$worksheet2 -> set_column('D:D', 20);

my $in2 = $filepath."MF.txt";
open my $fh2, $in2 or print "Cannot open $in2";

my @colname_sheet2 = split /\t/, <$fh2>;
$worksheet2 -> write(0, 0, \@colname_sheet2, $bold);

while(<$fh2>){
	chomp;
	my @row2 = split /\t/, $_;
	$worksheet2 -> write($.-1, 0, \@row2, $all);
}
close $fh2;


#sheet3---------CC.txt
my $worksheet3 = $workbook -> add_worksheet("CC");
$worksheet3 -> set_column('B:B', 12);
$worksheet3 -> set_column('C:C', 55);
$worksheet3 -> set_column('D:D', 20);

my $in3 = $filepath."CC.txt";
open my $fh3, $in3 or print "Cannot open $in3";

my @colname_sheet3 = split /\t/, <$fh3>;
$worksheet3 -> write(0, 0, \@colname_sheet3, $bold);

while(<$fh3>){
	chomp;
	my @row3 = split /\t/, $_;
	$worksheet3 -> write($.-1, 0, \@row3, $all);
}
close $fh3;


#sheet4---------Enrichment.txt
my $in = $filepath."Enrichment.txt";
$workbook -> close && die "No Enrichment.txt" if (!-e $in);  #结束关闭excel并说明没有存在Enrichment.txt
my (%hash, %temp);
my %info;

open my $fh, $in or die "Cnannot open $in";
readline $fh;
while(<$fh>){
	chomp(my $line = $_);
	my @row = split /\t/, $line;
	@{$info{$line}} = @row;                               #将每行内容的引用赋予到以每行内容为键的希哈值中
	$hash{$line} = $row[12];                              #将p值赋予以每行内容为键的希哈值中 
	$temp{$line} = $row[9];		                          #将over_under赋予以每行内容为键的希哈值中 
	
}
close $fh;

my @lines = sort {$hash{$a} <=> $hash{$b}} keys %hash ;   #按照p值进行排序
my @last = sort {$temp{$a} cmp $temp{$b}} @lines;		  #按照over_under的ASCII进行排序
while(1){
	if ($temp{$last[0]} eq "equal") {
		push @last, $last[0];
		shift @last;
	}else{
		last;	
	}
}

my $row_num;
foreach(@last){
	if ($info{$_} -> [12] > 0.05){                        #获取p值小于等于0.05的行数
		last;
	}else{
		$row_num++;
	}
}

#my @sort_word = sort {length($info{$b}->[11]) <=> length($info{$a}->[11])} @last;  #按照表格中第12列的字符数进行排序
#my $max_word = length($info{$sort_word[0]}->[11]);								   #获得最大字符数


my $worksheet = $workbook ->add_worksheet("Enrichment");
$worksheet -> set_column('B:B', 30);
$worksheet -> set_column('A:A', 10);
$worksheet -> set_column('J:J', 11);

my @col_name = (
	"GO_ID", "Term", "Category", "Test", "Ref", 
	"TestAll", "RefAll", "Test_per", "Ref_per", 
	"Over_Under", "TestSeqs", "RefSeqs", "P value", "FDR", "richFactor");
$worksheet -> write(0, 0, \@col_name, $bold);

my $i;
for ($i=0; $i<15; $i++) {
	my @array;
	map{
		if ($i == 11) {														#切除掉大于32000那部分字符串
			if (length($info{$_} -> [11]) > 32000) {
				push @array, substr($info{$_} -> [11], 0, 32000);
			}else{
				push @array, $info{$_} -> [11];
			}
		}else{
			push @array, $info{$_} -> [$i];
		}
	}@last;

	if ($i==1 || $i==9 || $i==12){                            #选中第2列，第10列以及第12列
		my @var = @array;
		my @row_color = splice @var, 0, $row_num;             
		$worksheet -> write(1, $i, [\@row_color], $color); 	  #p值小于等于0.05的三列黄色背景输出
		$worksheet -> write($row_num+1, $i, [\@var], $all);   #p值大于0.05的三列以普通格式输出
	}else{
		$worksheet -> write(1, $i, [\@array], $all);		  #其他的也是以普通格式输出
	}
}




#if ($max_word <= 32767){
#	my $i;
#	for ($i=0; $i<15; $i++){
#		my @array;
#		map{
#			push @array, $info{$_} -> [$i];
#		}@last;
#		if ($i==1 || $i==9 || $i==12){                            #选中第2列，第10列以及第12列
#			my @var = @array;
#			my @row_color = splice @var, 0, $row_num;             
#			$worksheet -> write(1, $i, [\@row_color], $color); 	  #p值小于等于0.05的三列黄色背景输出
#			$worksheet -> write($row_num+1, $i, [\@var], $all);   #p值大于0.05的三列以普通格式输出
#		}else{
#			$worksheet -> write(1, $i, [\@array], $all);		  #其他的也是以普通格式输出
#		}
#	}
#}else{
#	print "The Enrichment.txt should move to GO.xlsx!\n";         #表示有字符数大于32000的行，需要手动添加Enrichment.txt
#	print "The Enrichment.txt should move to GO.xlsx!\n";
#	print "The Enrichment.txt should move to GO.xlsx!\n";	
#}


$workbook -> close;  #结束关闭excel
