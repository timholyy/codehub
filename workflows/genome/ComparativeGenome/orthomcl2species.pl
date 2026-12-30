#!/usr/bin/perl
use strict;
use warnings;
 
if(@ARGV!=2){
	print STDERR "perl orthomcl2species.pl mclFile faa.list\n";
	exit;
}

my $mclFile = shift;
my $faalist=shift;

(-s $faalist) || die "$faalist is not exists!\n";
open LI,"<$faalist" || die $!;
my @spec_names;my %faa;my %choose;
while(<LI>){
	chomp;
	my @l=split /\t/;
	push(@spec_names,$l[0]);
	(-s $l[1]) || die "$l[1] is not exists!\n";
	open FA,"<$l[1]" || die $!;
	my $id;
	while(<FA>){
		chomp;
		if(/^>/){
			$id = (split /\s/,$_)[0];
			$id =~ s/>//g;
			$faa{$l[0]}{$id}="";
			$choose{$l[0]}{$id}=0;
		}else{
			$faa{$l[0]}{$id}.=$_;
			
		}
	}
	close FA;
}
close LI;

open OUT1,">ortho2species.xls" || die $!;
print OUT1 "#ClusterID\t",join("\t",@spec_names),"\n";
open(ORTHOMCL,"<$mclFile") or die;
while(<ORTHOMCL>){
	my %species_orf;
	for(my $j=0;$j<@spec_names;$j++){
		$species_orf{$spec_names[$j]} = "";
	}
	chomp $_;
	my @line = split /\t/, $_;
	print OUT1 "$line[0]";
	my @line2 = split /\s+/,$line[1];
	for(my $i=0;$i<@line2;$i++){	
			if($line2[$i] =~ /(\S+)\((\S+)\)/){
				$choose{$2}{$1} = 1;
				$species_orf{$2} .= $1.";";	
			}	
	}
	for (my $m=0;$m<@spec_names;$m++){
		print OUT1 "\t$species_orf{$spec_names[$m]}";
	}
	print OUT1 "\n";
}

for(my $i=0;$i<@spec_names;$i++){
	for my $j(keys %{$choose{$spec_names[$i]}}){
		if($choose{$spec_names[$i]}{$j} == 0){
			print OUT1 "SINGLE"."\t"x($i+1)."$j\n";
		}
	}
}
close(ORTHOMCL);
close OUT1;

(-s "./ortho2species.xls") || die "ortho2species.xls is not exists!\n";
open IN,"<ortho2species.xls" || die $!;
my %num; my %len; my %gene_num;
(-d "./choose_coregene") ? (system("rm -rf ./choose_coregene/*")) : (mkdir "./choose_coregene");
while(<IN>){
	next if(/^#/);
	chomp;
	my @temp = split /\t/, $_;
	my $key = ""; my $cc = 0;
	for(my $i=1;$i<=@spec_names;$i++){
		if(defined $temp[$i] && $temp[$i] ne ""){
			$key =$key."\&".$spec_names[$i-1];
			$cc++;
		}
	}
	$num{$key}++;
	$len{$key} = $cc;
	if($temp[0] =~/SINGLE/){
		$gene_num{$key}++;
	}else{
		for(my $i=1;$i<=@spec_names;$i++){
			if(defined $temp[$i] && $temp[$i] ne ""){
				my $matches = $temp[$i] =~ s/;//g;
				$gene_num{$key} += $matches;
			}
		}
	}
	my $spec_num = scalar(@spec_names);
	if(/\($spec_num genes,$spec_num taxa\):/){
		my $orth_fa=(split /\(/,$temp[0])[0];
		open ORTHFA,">./choose_coregene/$orth_fa.faa" || die $!;
		my $core_line=$_;
		$core_line=~s/;//g;
		my @core_gene = split /\t/,$core_line;
		for(my $g=1;$g<@core_gene;$g++){
			print ORTHFA ">$core_gene[$g]\n$faa{$spec_names[$g-1]}{$core_gene[$g]}\n";
		}
		close ORTHFA;
	}
}	
close IN;

open OUT2,">orthogenes_stat.xls" || die $!;
print OUT2 "#Groups\tFamily_number(Gene_number)\n";
for my $bb (sort {$len{$b} <=> $len{$a}} keys %len){
	print OUT2 "$bb\t$num{$bb}\($gene_num{$bb}\)\n";
}
close OUT2;

