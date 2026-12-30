#!usr/bin/perl -w
use warnings;
use strict;

die "fa.list format\nxx1\txx1.fa\nxx2\txx2.fa\n..\nusage:perl $0 <fa.list> <mcl.out> \n" unless @ARGV == 2;

open A,$ARGV[0];open B,$ARGV[1];
my %info;my %map;my %gene;my %num;my %use;  my %gene_id;    my %handle1; my %handle2;    my %handle3;
my @aa; my @sam;    my $num=0;  my %h;
(-d "./log") ? (system("rm -rf ./log/*")) : (mkdir "./log");
while(<A>){
    chomp;my @a=split;  $num++;    $info{$a[0]}=$.-1;
    open IN,$a[1];
    my $temp=0;
    push @sam,$a[0];
    $/=">";    <IN>;
    while(my $inf=<IN>){
        $temp++;chomp $inf;my @b=split /\n+/,$inf;my @c=split /\s+/,$b[0];
        $gene_id{$a[0]}{$c[0]}=1;
        $h{$c[0]}=$inf;
    }
    close IN;
    $num{$a[0]}=$temp;

    my $handle1;    open $handle1,">./log/$a[0].venn.detail.xls";  $handle1{$a[0]} =$handle1;
    my $handle2;    open $handle2,">./log/$a[0].imp";               $handle2{$a[0]}=$handle2;
    my $handle3;    open $handle3,">./log/$a[0].special.faa";       $handle3{$a[0]}=$handle3;
    $/="\n";
}
close A;
while(<B>){
    chomp;my @a=split /\t+/;        my @b=split /[(, ]/,$a[0];      my @c=split /\s+/,$a[-1];
    if($b[1] == $num && $b[3] == $num){
        foreach my $k(1..$#c){
            my @d=split /[\(\)]/,$c[$k];
        }
    }
    if($b[3] == 1){
        foreach my $k(1..$#c){
            my @d=split /[\(\)]/,$c[$k];
            my $out3=$handle3{$d[1]};
            print $out3 ">$h{$d[0]}";
        }
    }
    foreach my $k1(0..$#c){
        my @d=split /[\(\)]/,$c[$k1];next if(@d < 1);
        $map{$.}{$d[1]}++;
        $gene{$d[1]}{$.}{$d[0]}++;
    }
    
}
close B;
my $sam=join ",",@sam;      my $sam2=join ".imp,./log/",@sam;
print "perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/Venn-DNAseq.pl -f ./log/$sam2.imp -l $sam\n";
my %res;    my %record;

foreach my $k1(sort {$a<=>$b} keys %map){
    my @kk=sort keys %{$map{$k1}}; my $name; 
    foreach my $k2(@kk){
        $use{$k2}+=$map{$k1}{$k2};

        my $out=$handle1{$k2};   my $out2=$handle2{$k2}; 
        if(@kk >= 2){
            $name="tmp_".$k1;
            push @{$res{$k2}},$name;
        }
        if(@kk == 1){
            $record{$k2}++;
            $name=$k2.".sam_".$record{$k2};
        }
        print $out "$name"; 
        print $out2 "$name\n";

        foreach my $k3(sort keys %{$gene{$k2}{$k1}}){
            print $out "\t$k2-$k3"; delete $gene_id{$k2}{$k3};
        }
        print $out "\n";
    }
}
# print special gene info
foreach my $k1(sort keys %gene_id){
    foreach my $k2(sort keys %{$gene_id{$k1}}){
        $record{$k1}++;
        my $out =$handle1{$k1};
        my $out2=$handle2{$k1};
        my $out3=$handle3{$k1};
        print $out  "$k1.sam_$record{$k1}\t$k1-$k2\n"; 
        print $out2 "$k1.sam_$record{$k1}\n";
        print $out3 ">$h{$k2}";
    }
}

