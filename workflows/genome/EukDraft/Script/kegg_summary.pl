#! /usr/bin/perl
if (@ARGV!=2) {print "perl $0 *.ko name\n";exit()}
$ko=shift;
$name=shift;
open (KO,"<$ko") or die;
open (SUMMARY,">$name.kegg.xls") or die;
print SUMMARY"orf_name\tClass D\tClass C\tClass B\tClass A\n";
while(<KO>){chomp;
@a=split;push@b,[@a];
}
open (KEGG,"</PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/kegg_all_20200312.xls") or die;
while(<KEGG>){chomp;@c=split(/\t/,$_);push @d,[@c];}
for $i(0..$#b){
for $j(0..$#d){if($b[$i][1] eq substr($d[$j][0],0,6)){print SUMMARY"$b[$i][0]\t$d[$j][0]\t$d[$j][1]\t$d[$j][2]\t$d[$j][3]\n";}}
}
system"cat $name.kegg.xls |awk -F \"\t\" 'NR>1{ print \$NF\"\t\"\$(NF-1) }'|less -S|sort|uniq -c |awk -F \"\t\" '{print substr(\$1,9)\"\t\"\$2\"\t\"substr(\$1,1,7)}' >$name.kegg.summary.xls";
system"Rscript /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/DrawKEGG.R $name.kegg.summary.xls";
system"cut -f 1 $name.kegg.xls |awk 'NR>1{print \$1}'|sort|uniq|wc -l >KEGG_number";
close KEGG;
close KO;
close SUMMARY;
