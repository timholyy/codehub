#!/usr/bin/perl -w
use strict;
use IPC::System::Simple qw(system);
my $systemcheck;

#参数1 输入路径；参数2 项目编号（如1,2,3同时运行代码的项目编号一定要使用不同的）
my ($filepath,$number) = @ARGV;
my $query2map = $filepath."query2map.txt";
my $map2query = $filepath."map2query.txt";
my $query = $filepath."query.cpd";
my $Enrichment = $filepath."Enrichment.txt";

mkdir ("C:\\Users\\apt\\Documents\\kegg\\".$number);
my $R_kegg_path = "C:\\Users\\apt\\Documents\\kegg\\".$number."\\";
$systemcheck = system "copy $query2map $R_kegg_path";
$systemcheck = system "copy $map2query $R_kegg_path";
$systemcheck = system "copy $query $R_kegg_path";
$systemcheck = system "copy $Enrichment $R_kegg_path" if (-e $Enrichment);

$systemcheck = system "Rscript E:\\commoncodes\\03.Non-targeted\\KEGG\\creat_kegg_meta.R $number";
#$systemcheck = system "Rscript E:\\commoncodes\\03.Non-targeted\\KEGG\\TopMapStat.R $number";
#my $TopMapStat = $R_kegg_path."TopMapStat*";
my $kegg = $R_kegg_path."kegg.xlsx";
$systemcheck = system "move $kegg $filepath";
#print $TopMapStat;
#$systemcheck = system "move $TopMapStat $filepath";

unlink($R_kegg_path."query2map.txt");
unlink($R_kegg_path."map2query.txt");
unlink($R_kegg_path."query.cpd");
unlink($R_kegg_path."Enrichment.txt") if (-e $R_kegg_path."Enrichment.txt");
rmdir ($R_kegg_path);