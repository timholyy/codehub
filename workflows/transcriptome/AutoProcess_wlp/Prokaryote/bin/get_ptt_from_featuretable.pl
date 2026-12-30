#!/usr/bin/perl
use strict;
use warnings;

#######################################################################################
# 此程序用于从ncbi下载的featrue_table中提取ptt信息。
#准备文件 ：
#   
#       GCF_000756205.1_ASM75620v1_feature_table.txt
#
#
#
#######################################################################################


if(@ARGV < 1)  {
			print "perl get_ptt_from_featuretable.pl  <GTF.bed> feature_table.txt out_dir\n";
			exit;
		  }
my ($gene_across,$feature,$outdir)=@ARGV;

my %gene_across;
open F,$gene_across;
while (<F>) {
	next unless(/\S/);
	chomp;
	my @d=split(/\t/,$_);
	$gene_across{$d[3]}{s}=$d[1];
	$gene_across{$d[3]}{e}=$d[2];
}
close F;


if($feature=~/gz$/){
	open TABLE, "gunzip -dc $feature|";
}else{
	open TABLE,"<$feature" or die $!;
}

my %info;
my %ptt_ptt;
#my %rna;
while (<TABLE>) {
		chomp $_;
		next if(/^#/);
		my @line=split(/\t/,$_);
		my $line2=$_;
		chomp($line2);
		#print "$line2\n";
		my ($feature,$class,$assembly,$assembly_unit,$seq_type,$ch,$chromosome,$start,$end,$strand,$p_accesion,$refseq,$related,$productor,$symbol,$GI,$locus_tag,$length,$aa_length,$other)=split(/\t/,$line2);

		
		$info{$locus_tag}[0]="$start..$end";
		$info{$locus_tag}[1]=$strand;
		$info{$locus_tag}[2]=$length;
		$info{$locus_tag}[3]="-";
		$info{$locus_tag}[4]=$symbol||"-";
		$info{$locus_tag}[5]=$locus_tag;
		$info{$locus_tag}[6]="-";
		$info{$locus_tag}[7]="-";
		$info{$locus_tag}[8]=$productor||"-";

		#$info{$locus_tag}{Location}="$start..$end";
		#$info{$locus_tag}{Strand}=$strand;
		#$info{$locus_tag}{Length}=$length;
		#$info{$locus_tag}{PID}="-";
		#$info{$locus_tag}{Gene}=$symbol||"-";
		#$info{$locus_tag}{Synonym}=$locus_tag;
		#$info{$locus_tag}{Code}="-";
		#$info{$locus_tag}{COG}="-";
		#$info{$locus_tag}{Product}=$productor||"-";

		if($line[1] eq "protein_coding") {
			$ptt_ptt{$chromosome}{ptt}{$start}{$locus_tag}=1;
			#$ptt{$line[6]}{$array[7]}{"$array[7]..$array[8]\t$array[9]\t$array[18]\t-\t$name\t$array[16]\t-\t-\t$array[13]\n"}=1;
		}elsif($line[1] =~ /[rt]RNA/) {
			$ptt_ptt{$chromosome}{rnt}{$start}{$locus_tag}=1;
			#my $length=$array[8]-$array[7]+1;
			#$rna{$line[6]}{$array[7]}{"$array[7]..$array[8]\t$array[9]\t$length\t-\t$name\t$array[16]\t-\t-\t$array[13]\n"}=1;
		}elsif($line[1] eq "pseudogene") {
			next;
		}else{
		}
}
close TABLE;
foreach my $chr (keys %ptt_ptt) {
	print "$chr\n";
	if(! -d "$outdir/$chr"){`mkdir $outdir/$chr`};

	open R1,">$outdir/$chr/$chr.rnt";
	my $count=(exists $ptt_ptt{$chr}{rnt})?scalar(keys %{$ptt_ptt{$chr}{rnt}}):(0);
	print R1 "genome\n";
	print R1 "$count RNAs\n";
	print R1 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $start (sort{$a<=>$b}(keys %{$ptt_ptt{$chr}{rnt}})) {
		foreach my $locus_tag (keys %{$ptt_ptt{$chr}{rnt}{$start}}){
			my $info=join("\t",(@{$info{$locus_tag}}));
			print R1 "$info\n";
		}
	}
	close R1;

	open R2,">$outdir/$chr/$chr.ptt" ;
	my $count2=(exists $ptt_ptt{$chr}{ptt})?scalar(keys %{$ptt_ptt{$chr}{ptt}}):0;
	print R2 "genome\n";
	print R2 "$count2 proteins\n";
	print R2 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $start (sort{$a<=>$b}(keys %{$ptt_ptt{$chr}{ptt}})) {
		foreach my $locus_tag (keys %{$ptt_ptt{$chr}{ptt}{$start}}){
			my $info=join("\t",(@{$info{$locus_tag}}));
			print R2 "$info\n";
		}
	}
	close R2;


}


=cut
foreach my $chr (keys %ptt) {
	print "$chr\n";
	if(! -d "$outdir/$chr"){`mkdir $outdir/$chr`};
	open R1,">$outdir/$chr/$chr.rnt" ;
	my $count=(exists $rna{$chr})?scalar(keys %{$rna{$chr}}):(0);
	print R1 "genome\n";
	print R1 "$count RNAs\n";
	print R1 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $site (sort{$a<=>$b}(keys %{$rna{$chr}})) {
		foreach my $line (keys %{$rna{$chr}{$site}}){
			print R1 "$line";
		}
	}
	close R1;


	open R2,">$outdir/$chr/$chr.ptt" ;
	my $count2=(exists $ptt{$chr})?scalar(keys %{$ptt{$chr}}):0;
	print R2 "genome\n";
	print R2 "$count2 proteins\n";
	print R2 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $site (sort{$a<=>$b}(keys %{$ptt{$chr}})) {
		foreach my $line (keys %{$ptt{$chr}{$site}}) {
			print R2 "$line";
		}
	}
	close R2;

}
foreach my $chr (keys %ptt) {
	my $count=scalar(keys %{$rna{$chr}});
	open R1,">$outdir/$chr.ptt" ;
	print R1 "genome\n";
	print R1 "$count proteins\n";
	print R1 "Location	Strand	Length	PID	Gene	Synonym	Code	COG	Product\n";
	foreach my $line (keys %{$ptt{$chr}}) {
		print R1 "$line";
	}
	close R1;
}

