#!perl -w
use strict;
my $usage="perl $0 <circRNA.info> <circRNA.exp>\n\n";
if(@ARGV==0){die $usage};

my %type;
my %splice_len;
my %chr;
open F,"$ARGV[0]";
while (<F>) {
	next if(/^name/);
	next if(/\#/);
	chomp;
	my @d=split(/\t/,$_);
	my $name=$d[0];
	my $type=$d[7];
	$type{$name}=$type;
	my $splice_len=$d[6];
	$splice_len{$name}=$splice_len;
	my $chr=$d[2];
	#print $chr."\n";
	$chr{$name}=$chr;
	#print $chr{$name}."\n";
	
}
close F;

my @head;
my %results;
my %results_len;
my %results_chr;
my %results__chr_re;
open EXP,"$ARGV[1]";
open LEN,">length.df.txt";
while (<EXP>) {
	next unless(/\S/);
	chomp;
	my @d=split(/\t/,$_);
	if(/^ID/){
		shift @d;
		@head=@d;
		#print "\n----";
		#print (join(";",@d));
		#print "----\n";
		next;
	}
	else{
		my $type=$type{$d[0]};
		for (my $i=0;$i<@head ;$i++) {
		if($d[$i+1]>0){
				print LEN "$head[$i]	$d[0]	$splice_len{$d[0]}\n";
				#print CHR "$head[$i]	$d[0]	$chr{$d[0]}\n";
				if(exists $results{$type}{$head[$i]}){
					$results{$type}{$head[$i]}++;
				}else{
					$results{$type}{$head[$i]}=1;
				}
				if(exists $results_chr{$chr{$d[0]}}{$head[$i]}){
					$results_chr{$chr{$d[0]}}{$head[$i]}++;
				}else{
					$results_chr{$chr{$d[0]}}{$head[$i]}=1;
				}
			}
		}
	}
}
close LEN;

open CHR,">CHR.df.txt";
open CHR2,">circRNA.Chromosome.txt";
print CHR2 "Chromosome	".(join("\t",@head))."\n";
#print CHR "Chromosome	".(join("\t",@head))."\n";
foreach my $type (keys %results_chr) {
	my $out="$type";
	foreach my $sample (sort(@head)) {
		my $s=$results_chr{$type}{$sample}||"0";
		$out.="\t$s";
		if($type=~/^c*h*r*[0-9]+$/){
			print CHR "$sample	$type	$s\n";
		}
		if($type=~/^NC_(\d+)../){
			print CHR "$sample      $type   $s\n";
		}
		if($type=~/^X$/){
			print CHR "$sample	$type	$s\n";
		}
		if($type=~/^Y$/){
			print CHR "$sample	$type	$s\n";
		}

	}
	print CHR2 $out."\n";
}
close CHR;
close CHR2;

open R,">circRNA.type.txt";
print R "Type	".(join("\t",@head))."\n";
open R2,">type.df.txt";
foreach my $type (keys %results) {
	my $out="$type";
	foreach my $sample (sort(@head)) {
		my $s=$results{$type}{$sample}||"0";
		$out.="\t$s";
		print R2 "$sample	$type	$s\n";
	}
	print R $out."\n";
}
close R;
close R2;
