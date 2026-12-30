#!perl -w
use strict;

#my $R1="r1";
#my $GTF="../GCF_000026725.1_ASM2672v1_genomic.gff.gz";
#my $GO="GO.txt";
#my $egg="eggNOG.result";
#my $swiss="../Protein/swissprot.table";
#my $nr="../Protein/nr.table";

my $usage=<<"USAGE";
	Usage:
		perl $0 <r1> <GCF_*_genomic.gff.gz> <GO.txt> <eggNOG.result> <swissprot.table> <nr.table> <annotation.txt>

USAGE
if(@ARGV==0){
	die $usage;
}
my ($R1,$GTF,$GO,$egg,$swiss,$nr,$annotation)=@ARGV;


my %anno;
my %gene_anno;
my %gene;
open GTF,"gunzip -dc $GTF|";
while (<GTF>) {
	next if(/^\#/);
	chomp;
	my ($chr,$source,$type,$start,$end,$na1,$strand,$na2,$attrs)=split(/\t/,$_);
	next if($type ne "gene");
	my %attrs=%{&ATTRS($attrs)};
	my $gene_id=$attrs{"ID"};
	my $Name=$attrs{"locus_tag"};
	my $gene_biotype=$attrs{"gene_biotype"}||"-";
	next unless(($gene_biotype eq "pseudogene")or($gene_biotype eq "protein_coding"));
	$gene{$Name}{"gene_id"}=$gene_id;
	if($attrs{"old_locus_tag"}){
		my $old_locus_tag=$attrs{"old_locus_tag"};
		$gene{$Name}{"old_locus_tag"}=$old_locus_tag;
		$gene{$old_locus_tag}{"gene_id"}=$gene_id;
	}
	$anno{$gene_id}[0]=$gene_id;
	$anno{$gene_id}[1]=$chr;
	$anno{$gene_id}[2]=$start;
	$anno{$gene_id}[3]=$end;
	$anno{$gene_id}[4]=$strand;
	$anno{$gene_id}[5]=$end-$start;
	$anno{$gene_id}[6]=$Name;
	$anno{$gene_id}[7]="-";
	$anno{$gene_id}[8]="-";
	$anno{$gene_id}[9]="-";
	$anno{$gene_id}[10]="-";
	$anno{$gene_id}[11]="-";
	$anno{$gene_id}[12]="-";
	$anno{$gene_id}[13]="-";
	$anno{$gene_id}[14]="-";
	$anno{$gene_id}[15]="-";

}
close GTF;

open GO,$GO;
while (<GO>) {
	next unless(/\S/);
	chomp;
	my ($Name,$GO_ID)=split("\t",$_);
	my $gene_id=$gene{$Name}{"gene_id"};
	$anno{$gene_id}[7]=$GO_ID;

}
close GO;

open R1,"$R1";
while (<R1>) {
	chomp;
	my ($Name,$species_ID,$Symbol,$Definition,$KO,$EC,$spcies_short,$species,$pathwayID,$pathway,$module,$module_name,$na,$site,$unknown,$IDs,$length_aa,$length_nul,)=split(/\t/,$_);
	next if($Name eq "-");
	unless(exists $gene{$Name}{"gene_id"}){
		print "$GTF cannot file id: $Name for $R1\n";
		next;
	}
	my $gene_id=$gene{$Name}{"gene_id"};
	$anno{$gene_id}[8]=$KO;
	$anno{$gene_id}[9]=$EC;
	$anno{$gene_id}[14]=$Definition;
	$anno{$gene_id}[15]=$Symbol;
}
close R1;

open EGG,$egg;
while (<EGG>) {
	next unless(/\S/);
	chomp;
	my ($Name,$egg,$eggClass)=split("\t",$_);
	my $gene_id=$gene{$Name}{"gene_id"};
	$anno{$gene_id}[10]=$egg;
	$anno{$gene_id}[11]=$eggClass;

}
close EGG;

open S,$swiss;
while (<S>) {
	next unless(/\S/);
	next if(/^query_name/);
	chomp;
	my ($Name,$swiss_prot)=(split("\t",$_))[0,6];
	my ($gene_id);
	if(exists $anno{$Name}){
		$gene_id=$Name;
	}else{
		$gene_id=$gene{$Name}{"gene_id"};
	}
	next if($anno{$gene_id}[14] ne "-");
	$anno{$gene_id}[12]=$swiss_prot;
}
close S;

open NR,$nr;
while (<NR>) {
	next unless(/\S/);
	next if(/^query_name/);
	chomp;
	my ($Name,$nr_prot)=(split("\t",$_))[0,6];
	$nr_prot=~s/;.*//g;
	my $gene_id=$gene{$Name}{"gene_id"};
	next if($anno{$gene_id}[15] ne "-");
	$anno{$gene_id}[13]=$nr_prot;
}
close NR;


open R,">$annotation";
print R "Gene ID	Chromosome	Start Site	End Site	Direction	Length	Name	GO	KEGG	EC	eggNOG	eggNOG Class	SwissProt	NR	Description	Symbol\n";
foreach my $gene_id (sort(keys %anno)) {
	my $term=join("\t",@{$anno{$gene_id}});
	print R "$term\n";
}
close R;

sub ATTRS{
	my $attrs=$_[0];
	my @attrs=split(/;/,$attrs);
	my %attr;
	foreach my $att (@attrs) {
		$att=~s/^\s+//g;
		$att=~s/\s+$//g;
		my ($key,$value)=split(/ |=/,$att);
		$value=~s/^\"//g;
		$value=~s/\"$//g;
		$attr{$key}=$value;
	}
	return(\%attr);
}



