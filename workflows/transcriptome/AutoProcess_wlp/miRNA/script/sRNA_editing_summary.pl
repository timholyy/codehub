#!/usr/bin/perl
use strict;
use warnings;
use FindBin qw($Bin $Script);

system("cp $Bin/sRNA_summarize_RNA_editing.R .");
my ($mrd, $output) = @ARGV;
open F, ">filename" || die $!;
print F $output;
close F;
open OUT, ">$output"|| die $!;
close OUT;
open IN, $mrd || die $!;

sub main {
	my($loc, $len, @list) = @_;
	open TEMP, ">temp.txt" || die $!;
	for my $i (@list){
		my $temp = substr($i, $loc, $len);
		for (my $j = 0; $j < (length($temp) - 1); $j++){
			my $tt = substr($temp, $j, 1);
			print TEMP "$tt ";
		}
		my $tt = substr($temp, (length($temp) - 1), 1);
		print TEMP "$tt\n";
	}
	close TEMP;
}

while(1){
	my $head = <IN>;
	last unless(defined $head);
	if($head =~ />/){
		open OUT, ">>$output" || die $!;
		print OUT $head;
		close OUT;
		my $exp;
		while(1){
			$exp = <IN>;
			last if($exp =~ /^exp/);
		}
		my $pri_seq = <IN>;
		my $pri_struct = <IN>;
		my @reads;
		$reads[0] = $pri_seq;
		my $c = 1;
		while(1){
			my $t = <IN>;
			last if($t eq "\n");
			$reads[$c] = $t;
			$c++;
		}
		my $M;
		my $five;
		my $three;
		if ($exp =~ /(M+)/){
			$M = $1;
		}
		if ($exp =~ /(5+)/){
			$five = $1;
		}
		if ($exp =~ /(3+)/){
			$three = $1;
		}
		if (defined $M){
			my $locM = index($exp, "M");
			my $l = length($M);
			&main($locM, $l, @reads);
			open OUT, ">>$output" || die $!;
                 	print OUT "stem-loop\n";
                 	close OUT;
			system('t=`cat filename`;Rscript sRNA_summarize_RNA_editing.R $t')
			#undef $M;
		}
		if (defined $five){
			my $loc5 = index($exp, "5");
			my $l = length($five);
			&main($loc5, $l, @reads);
			open OUT, ">>$output" || die $!;
			print OUT "5`\n";
			close OUT;
			system('t=`cat filename`;Rscript sRNA_summarize_RNA_editing.R $t')
			#undef $five;
		}
		if (defined $three){
			my $loc3 = index($exp, "3");
			my $l = length($three);
			&main($loc3, $l, @reads);
			open OUT, ">>$output" || die $!;
			print OUT "3`\n";
			close OUT;
			system('t=`cat filename`;Rscript sRNA_summarize_RNA_editing.R $t')
			#undef $three;
		}
	}

}
