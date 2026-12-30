#!/usr/bin/perl

my $name=$ARGV[1];
open(EGGNOG,$ARGV[0]);
open(GODB,$ARGV[2]);
open(GOANNO,$ARGV[3]);
open(OUT,">${name}.GO_annotation.xls");

my %hash1;
my %hash2;
while(<GODB>){
	chomp;
	my @a=split(/\t/,$_);
	$hash1{$a[0]}=$a[1];
}
while(<GOANNO>){
	chomp;
	my @a=split(/\t/,$_);
	my @b=split(/,/,$a[0]);
	foreach my $x (@b) {
		$hash2{$x}=$a[1];
	}
}



#Query_name	Query_description	Query_length	Query_start	Query_end	Hit_name	Hit_description	Hit_length	Hit_start	Hit_end	Aln_length	Identityvalue
#contig1_1	193-648 + length=151 aa	151	20	143	716541.ECL_01759		277	150	273	124	76.6129032258064	7.3e-47
print OUT "protein_id\tGO_number\tGO_function\tGO_ontologies\n";
while(<EGGNOG>){
	chomp;
	if(/^Query_name/){
		next;
	}
	my @a=split(/\t/,$_);
	my $proteinid=$a[5];
	my @b;
	if(exists $hash2{$proteinid}){
		@b=split(/\#/,$hash2{$proteinid});
		foreach my $x (@b) {
			my @c=split(/\|/,$x);
			print OUT "$a[0]\t$c[0]\t$c[1]\t$hash1{$c[0]}\n";
		}
	}
}

system("perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/GO_Annotation_from_Blast2GO.pl ${name}.GO_annotation.xls ${name}");
system("mv  ${name}.go_summary ${name}.GO_summary.xls");
system("awk 'NR>1' ${name}.GO_summary.xls |awk -F \"\t\" '\$3!=0'|sort -t \$'\t' -k 4,4d > GO_draw.txt");
