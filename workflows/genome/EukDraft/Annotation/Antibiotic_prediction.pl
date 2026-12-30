#! /usr/bin/perl
use strict;
use warnings;
use Bio::SeqIO;
use Bio::SearchIO;
die "
===========PROGRAM===========
FUNCTION:
blast proteins against CARD Database to detect the genes of Antibiotic resistance
##########
USAGE:
perl Antibiotic_prediction.pl  <INPUT>  <Prefix>\n
<input>:  PROTEIN.fa
<output>: Prefix.result ; Prefix.stat ; Prefix.detail
##########
" if (@ARGV !=2) ;

my $start_time = time();
my ($input, $output) = @ARGV;

#Total_ORFs;
my $Total_orf;
my $in = Bio::SeqIO->new(-file=>"$input", -format=>"fasta");
while (my $seq = $in->next_seq) {
	$Total_orf++;
}

#CARD Database;
my $db_AR = "/PERSONALBIO/work/genome/g01/database/Fungi/CARD/Antibiotic_Resistance/AR-polypeptides.fa";
my $db_AT = "/PERSONALBIO/work/genome/g01/database/Fungi/CARD/Antibiotic_Target/AT-polypeptides.fa";
my $db_ABS = "/PERSONALBIO/work/genome/g01/database/Fungi/CARD/Antibiotic_Biosynthesis/ABS-polypeptides.fa";

#Blast against CARD Database
system ("blastp -query $input -db $db_AR -out AR_blastout -evalue 1e-6 -num_threads 16") ;
system ("blastp -query $input -db $db_AT -out AT_blastout -evalue 1e-6  -num_threads 16") ;
system ("blastp -query $input -db $db_ABS -out ABS_blastout -evalue 1e-6 -num_threads 16");

#Transform blast results to table and integrate one table after filter
open (OUT1, ">$output.detail") || die $!;
my $table_title = "#Query_name\tQuery_description\tQuery_length\tQuery_start\tQuery_end\tAntibiotic_Type\tHit_name\tHit_description\tHit_length\tHit_start\tHit_end\tAln_length\tIdentity\tEvalue";
print OUT1 "$table_title\n";
close OUT1;
&Trans_Blastout_Table ("AR_blastout");
&Trans_Blastout_Table ("AT_blastout");
&Trans_Blastout_Table ("ABS_blastout");
system ("rm *_blastout");

my %hash;
my %hash_anti_type;
my $total_genes;
my @property = ("Antibiotic Resistance","Antibiotic Target","Antibiotic Biosynthesis");
open (IN, "$output.detail") || die $!;
open (OUT2, ">$output.results") || die $!;
print OUT2 "$table_title\n";
while (<IN>) {
	chomp;
	next if (/^#/) ;
	my @temp = split /\t/, $_;
	$hash{$temp[0]}{$temp[5]} = $_;
	$hash_anti_type{$temp[5]}++;
}
foreach my $key1 (sort keys %hash) {
	$total_genes++;
	foreach my $key2 (keys %{$hash{$key1}}) {
		print OUT2 $hash{$key1}{$key2},"\n";
	}
}

#STAT
open (OUT3, ">$output.stat.xls") || die $!;
print OUT3 "Property\tNumber of Genes\tPercentage (%)\n";
foreach my $key1 (@property) {
	my $percentage = ($hash_anti_type{$key1}/$Total_orf)*100;
	printf OUT3 "$key1\t$hash_anti_type{$key1}\t%.3f\n", $percentage;
}
my $percentage = ($total_genes/$Total_orf)*100;
printf OUT3 "Total genes\t$total_genes\t%.3f\n", $percentage;
close IN;
close OUT2;
close OUT3;

my $total_time = time()-$start_time;
print "The total spent time: $total_time s\n";

#####################
sub Trans_Blastout_Table {
	open(OUT, ">>$output.detail") || die $!;
	my $searchio = Bio::SearchIO->new(-format=>"blast", -file => @_);
	my $type =""; 
	if ($_[0] =~ /(.*)_blastout/) {
		if ($1 eq "AR") {$type = "Antibiotic Resistance"}
		if ($1 eq  "AT") {$type = "Antibiotic Target"}
		if ($1 eq "ABS") {$type = "Antibiotic Biosynthesis"}
	}
	while(my $result = $searchio->next_result)  {
		my $query_name = $result->query_name;
		my $query_description = $result->query_description;
		my $query_length = $result->query_length;
		if ($result->num_hits) {
			my $hit = $result->next_hit;
			my $hit_name = $hit->name();
			my $hit_desc = $hit->description();
			my $hit_length = $hit->length;
			while(my $hsp = $hit->next_hsp)  {
				my $evalue = $hsp->evalue;
				my $strand = $hsp->strand('hit');
				my $query_start = $hsp->start('query');
				my $query_end = $hsp->end('query');
				my $hit_start = $hsp->start('hit');
				my $hit_end = $hsp->end('hit');
				my $aln_length = $hsp->length('total');
				my $identity = $hsp->percent_identity;
				my $aln_ratio = $aln_length/$hit_length;
				if ($aln_ratio >= 0.700 && $identity > 45.00) {
				print OUT "$query_name\t$query_description\t$query_length\t$query_start\t$query_end\t$type\t$hit_name\t$hit_desc\t$hit_length\t$hit_start\t$hit_end\t$aln_length\t$identity\t$evalue\n";            
				}
			}
		}
	}
close OUT;
#exit;
}
