#!/usr/bin/perl -w 
use strict;

#author yan zengqiang;

if(@ARGV != 1){
    die "explain : 此脚本自动绘制真菌基因组圈图，由外向内分别为染色体核型，dfvf基因密度，编码基因密度，GC含量，共线性信息\t
          可能需要根据真菌基因组大小修改ticks.conf配置文件，来对坐标进行调整\nusage : perl circos_euk.pl \${sample}\n";
}

my $BEGIN_TIME=time();
my $name=$ARGV[0];
my $pwd||="./";
my $workdir=$pwd."Circos";

#创建Circos工作目录
mkdir $workdir unless (-d $workdir);
print STDOUT "my \$workdir is : $workdir\n";

`cp -r ${pwd}/5_FunctionalElements/10_Final_result/${name}.final.gff3 $workdir`;
`cp -r ${pwd}/4_Assembly/${name}.scaffolds.fna $workdir/${name}.fasta`;
`cp -r ${pwd}/6_SubSystem/3_DFVF/dfvf.xls $workdir/dfvf.xls`;
`awk '{print \$1}' ${pwd}/5_FunctionalElements/10_Final_result/${name}.protein_final.faa |sed 's/\*\$//' > $workdir/${name}.faa`;
`cp -rf /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Circos/*sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Circos/*conf $workdir`;
chdir $workdir;
`rm -rf link_line.conf`; ##可能会重复写入，重新运行时，删掉该文件

#生成scaffold核型文件
`samtools faidx ${name}.fasta`;
`cat ${name}.fasta.fai |awk '{print "chr - \"\$1\" \"\$1\" 0 \"\$2\" chr\"NR}' > karyotype.txt`;
`sed -i 's/scaffold/s/g' karyotype.txt`;

#得到scaffold长度
`cut -d ' ' -f 3,6 karyotype.txt |tr ' ' '\t' >genome.length`;

#生成5000bp滑窗文件(针对真菌较小基因组)
`bedtools makewindows -g genome.length -w 5000 >genome.windows`;

#计算gene密度
`awk '\$3==\"gene\" {print \$0}' ${name}.final.gff3 |cut -f 1,4,5 >gene.bed`;
`sed -i 's/scaffold/s/g' gene.bed`;
`bedtools coverage -a genome.windows -b gene.bed |cut -f 1-4 >gene_num.txt`;

#计算GC含量
`perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Circos/GC_windows_5k.pl ${name}.fasta`;
`sed -i 's/scaffold/s/g' genome_gc.txt`;

#计算dfvf密度
`sed '1d' dfvf.xls |cut -f 1 > dfvf.gene`;
##生成dfvf基因bed文件
my %dfvf;
my %genebed;
open(LIST,"dfvf.gene");
while(<LIST>){
    chomp;
    my @arr=split(/\t/,$_);
    $dfvf{$arr[0]}++;
}
close(LIST);

open(GFF,"${name}.final.gff3");
open(DFVF,">dfvf.bed");
while(<GFF>){
    chomp;
    if($_=~/^$/){
        next;
    }
    my @arr2=split(/\t/,$_);
    if ($arr2[2] eq "mRNA"){
        (my $gene=$arr2[8])=~s/ID=(\w+\.\w+);\w+=\w+\.\w+/$1/;
        $genebed{$gene}="$arr2[3]\t$arr2[4]";
        if (exists $dfvf{$gene}){
            print DFVF "$arr2[0]\t$arr2[3]\t$arr2[4]\n";
        }
    }else{
    }
}
close(GFF);
close(DFVF);
`sed -i 's/scaffold/s/g' dfvf.bed`;
`bedtools coverage -a genome.windows -b dfvf.bed |cut -f 1-4 >dfvf_num.txt`;

##筛选长度大于等于200kb的scaffold作图
my @allchr;
open(ALLCHR,"karyotype.txt");
open(TMP,">tmp");
while(<ALLCHR>){
    chomp;
    my @all=split(/ /,$_);
    if ($all[5]>=200000){
        @all=join(" ",@all);
        print TMP "@all\n";
    }
}
close(ALLCHR);
close(TMP);
`mv tmp karyotype.txt`;

#共线性分析
`diamond makedb --in ${name}.faa -d ${name}`;
`diamond blastp -q ${name}.faa -d ${name} -e 1e-6 -p 2 -o ${name}.blast -f 6`;
`awk '\$3=="mRNA" {print \$1"\t"\$9"\t"\$4"\t"\$5}' ${name}.final.gff3 |sed 's/ID=//' |sed 's/;Parent=scaffold[0-9]*\.g[0-9]*//' > ${name}.gff`;
`/PERSONALBIO/work/genome/g00/Script_project/EukDraft/Circos/MCScanX/MCScanX ${name} -s 3 -w 5`;

my $lines=`wc -l ${name}.collinearity`;
if($lines>11){
    ##写入共线性区块基因bed文件
    my $i=0;
    my $turn="on";
    my @a;
    my @b;
    open(COL,"${name}.collinearity");
    open(COLGENE,">${name}.collinearity.gene");
    while(<COL>){
        chomp;
        if ($_=~/###/ or $_=~/MATCH_/ or $_=~/GAP_PENALTY/ or $_=~/OVERLAP_WINDOW/ or $_=~/E_VALUE/ or $_=~/MAX/ or $_=~/Number/){
            next;
        } 
        if ($_=~/Alignment/ and $turn eq "on"){
            $i++;
            next;
        }elsif($_=~/Alignment/ and $turn eq "off"){
            print COLGENE "$i\t$a[0]\t$genebed{$a[0]}\t$a[$#a]\t$genebed{$a[$#a]}\t$b[0]\t$genebed{$b[0]}\t$b[$#b]\t$genebed{$b[$#b]}\n";
            $i++;
            @a=();
            @b=();
        }elsif($_=~/scaffold/){
            my @arr=split(/\t/,$_);
            push(@a,$arr[1]);
            push(@b,$arr[2]);
            $turn ="off";
        }
    }
    print COLGENE "$i\t$a[0]\t$genebed{$a[0]}\t$a[$#a]\t$genebed{$a[$#a]}\t$b[0]\t$genebed{$b[0]}\t$b[$#b]\t$genebed{$b[$#b]}\n";
    close(COL);
    close(COLGENE);
    ##提取共线性区域
    my $col1;
    my $col2;
    open(COLGENE,"${name}.collinearity.gene");
    open(COLREGION,">${name}.collinearity.region");
    while(<COLGENE>){
        chomp;
        my @bed=split(/\t/,$_);
        (my $chr1=$bed[1])=~s/(\w+)\.\w+/$1/;
        (my $chr2=$bed[7])=~s/(\w+)\.\w+/$1/;
        if ($bed[3]<$bed[5]){
            $col1="$chr1\t$bed[2]\t$bed[6]";
        }else{
            $col1="$chr1\t$bed[3]\t$bed[5]";
        }
        if ($bed[9]<$bed[11]){
            $col2="$chr2\t$bed[8]\t$bed[12]";
        }else{
            $col2="$chr2\t$bed[9]\t$bed[11]";
        }
        print COLREGION "$col1\t$col2\n";
    }
    close(COL);
    close(COLREGION);
    `sed -i 's/scaffold/s/g' ${name}.collinearity.region`;

    ##根据共线性结果生成圈图共线性绘图文件
    my @colchr;
    open(COLCHR,"cut -f 1 ${name}.collinearity.region |sort |uniq |");
    while(<COLCHR>){
        chomp;
        push(@colchr,$_);
    }
    close(COLCHR);

    foreach my $c (@colchr){
        open(COLREGION,"${name}.collinearity.region");
        open(COLOUT,">${c}_collinearity.txt");
        while(<COLREGION>){
            chomp;
            my @region=split(/\t/,$_);
            if ($region[0] eq $c){
                @region=join("\t",@region);
                print COLOUT "@region\n";
            }
        }
        close(COLOUT);
        close(COLREGION);
    }

    ##生成link_line.conf文件
    open(LINECONF,">>link_line.conf");
    print LINECONF "<links>\n";
    foreach my $f (@colchr){
        (my $alisa=$f)=~s/s(\d+)/$1/;
        print LINECONF "<link>\n";
        print LINECONF " file = ${f}_collinearity.txt\n";
        print LINECONF " radius = 0.49r\n";
        print LINECONF " color = chr$alisa\n";
        print LINECONF " ribbon = yes\n";
        print LINECONF " thickness = 20p\n";
        print LINECONF "</link>\n\n";
    }
    print LINECONF "</links>\n";
    close(LINECONF);
    `sbatch circos.sh`;
}else{
    `sed -i 's/<<include link_line.conf>>//' circos.conf`;
    `sbatch circos.sh`;
    print "\n本项目真菌基因组scaffolds间不存在共线性关系\n";
}

##################################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
##################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
