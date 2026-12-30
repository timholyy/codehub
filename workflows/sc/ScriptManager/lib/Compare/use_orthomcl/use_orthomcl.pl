#!/usr/bin/perl -w
use strict;
use warnings;
use DBI;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
my $BEGIN_TIME=time();

my $orthomcl_path = $PATH_IN_ENV->{'orthomcl'};

my ($out_dir);
GetOptions(
	"help|?" =>\&USAGE,
	"o:s"=>\$out_dir,
);
&USAGE unless (@ARGV);
$out_dir ||=".";
$out_dir=abs_path($out_dir);
mkdir $out_dir unless (-d $out_dir);

my %in_file;
map { $in_file{(split /:/,$_)[0]} = abs_path((split /:/, $_)[1]) } @ARGV;
my $cur_dir=`pwd`;
chomp($cur_dir);
chdir $out_dir;

#rename protein sequence
mkdir "$out_dir/ProteinAjust" unless (-d "$out_dir/ProteinAjust");
foreach my $taxon (keys %in_file){
	`$orthomcl_path/orthomclAdjustFasta $taxon $in_file{$taxon} 1`;
	`mv $out_dir/$taxon.fasta $out_dir/ProteinAjust/`;
}

#filter protein
`$orthomcl_path/orthomclFilterFasta $out_dir/ProteinAjust/ 70 20`;

#blast all_vs_all
mkdir "$out_dir/BLAST" unless (-d "$out_dir/BLAST");
`mv $out_dir/goodProteins.fasta $out_dir/BLAST/`;
`$PATH_IN_ENV->{'makeblastdb'} -in $out_dir/BLAST/goodProteins.fasta -dbtype prot -out $out_dir/BLAST/all`;
`$PATH_IN_ENV->{'blastp'} -query $out_dir/BLAST/goodProteins.fasta -db $out_dir/BLAST/all -out $out_dir/BLAST/all_blast.table -outfmt 6 -evalue 1e-6 -num_threads 24 -max_target_seqs 200`;

#BLAST结果转换
`$orthomcl_path/orthomclBlastParser $out_dir/BLAST/all_blast.table $out_dir/ProteinAjust/ > $out_dir/BLAST/similarSequences.txt`;

#数据Load至数据库中
my $database="my_orthomcl";
my $user="orthomcl";
my $host="192.168.2.240";
my $passwd="123456";
my $dsn = "DBI:mysql:database=$database;host=$host";#数据源

#获取驱动程序对象句柄
my $drh=DBI->install_driver("mysql"); 
#如果存在数据库$db_name,则删除之
if( my $rc = $drh->func("dropdb",$database ,$host,$user,$passwd,"admin") ){ 
	print "drop database '",$database,"' successfully!\n";
}
#创建数据库
my $rc = $drh->func("createdb",$database ,$host,$user ,$passwd,"admin") or
die "failed to create database ",$database,"!\n";
print "create database 'my_orthomcl' successfully!\n";

#获取数据库句柄
#my $dbh = DBI -> connect ($dsn, $user, $passwd,{mysql_local_infile=>1,RaiseError => 1, PrintError => 0}) or
#die "failed to connect to the database!\n",DBI->errstr();

#安装数据库的表
`cp $Bin/orthomcl.config.template $out_dir`;
`$orthomcl_path/orthomclInstallSchema $out_dir/orthomcl.config.template`;

#数据Load至数据库中
#my $query ="LOAD DATA LOCAL INFILE '$out_dir/BLAST/similarSequences.txt' REPLACE INTO TABLE SimilarSequences FIELDS TERMINATED BY '\t'";
#my $sth = $dbh->prepare($query);
#$sth->execute() or die "load data local infile error: ".$sth->errstr();
#print "load data 'similarSequences.txt' successfully!\n";

#$dbh->disconnect();
`$orthomcl_path/orthomclLoadBlast $out_dir/orthomcl.config.template $out_dir/BLAST/similarSequences.txt`;

`$orthomcl_path/orthomclPairs  $out_dir/orthomcl.config.template $out_dir/orthomcl_pairs.log cleanup=no`;

`$orthomcl_path/orthomclDumpPairsFiles $out_dir/orthomcl.config.template`;

`$PATH_IN_ENV->{'mcl'} $out_dir/mclInput --abc -I 1.5 -o $out_dir/mclOutput`;

`$orthomcl_path/orthomclMclToGroups GR 1 < $out_dir/mclOutput > $out_dir/groups.txt`;

chdir $cur_dir;

#find one-to-one ortholog
my @species=keys %in_file;
open GROUP,"$out_dir/groups.txt" or die $!;
open OUT,">$out_dir/one2one_orthogroups.txt";
print OUT join("\t","Group",@species),"\n";
while(<GROUP>){
        chomp;
        my($group,$genes)=$_=~/(GR\d+):\s+(.*)/;
        my @genes=split /\s+/,$genes;
	my %gene;
	map {$gene{(split /\|/,$_)[0]}=(split /\|/,$_)[1]} @genes;
        my %count;
        my @duplicate_species=grep { ++$count{ $_ } >1 } (map {(split /\|/,$_)[0]} @genes); # clean up ortholog if a species occurs twice;
	map{ $gene{$_}="-"} @duplicate_species;
	map{$gene{$_} ||= "-" } @species;
	if((grep {$gene{$_} ne "-"} @species) > 1){
		print OUT join("\t",$group,map{$gene{$_}} @species),"\n";
	}
}
close GROUP;
close OUT;

#########################
## USAGE
#########################
sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 TaxonA:proteinA.fa TaxonB:proteinB.fa [-o outputdir]
Description:find orthologs,inparalogs,paralogs between proteins
Options:
	Taxon stands for species abbreviation
        -o <dir>        output directory, optional, default ./
        -h|help help

USAGE
        print$usage;
        exit;
}

