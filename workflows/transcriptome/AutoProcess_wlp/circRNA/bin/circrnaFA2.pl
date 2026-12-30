#!perl -w
use strict;

my $usage=<<"USAGE";
	perl <genome> <CIRC_results> <circRNA.fa>
		genome: /public/work/wanglp/database/Homo/ucsc/hg19.fa
		CIRC_results: /public/work/wanglp/circle/homo/tophat_fusion_2/CIRCexplorer_circ.txt;
		circRNA.fa: out file
		test: 1/0  print single exon
USAGE

die $usage if(@ARGV<3);

chomp(my $genome=$ARGV[0]);
chomp(my $CIRC_results=$ARGV[1]);
chomp(my $circRNAfa=$ARGV[2]);
chomp(my $test=0);
if($ARGV[3]){
	chomp($test=$ARGV[3]);
}
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{size}=1,1,1-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{offsize}=0,1,2-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{start}=01222-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{end}=01222-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{strand}=------------------------------


my $time=localtime();
print "\n>>>>read circ_results at $time\n";
my %size;
open C,$CIRC_results;
while (<C>) {
	next unless(/\t/);
	next if(/^name/);
	next if(/\#/);
	my @data=split(/\t/,$_);
	#my $name="$data[0]_$data[1]_$data[2]_$data[5]";
	#my $S=$data[1];
	#my $E=$data[2];
	#my $Strand=$data[5];
	#my $sizes=$data[10];
	#my $offsets=$data[11];
	my $name="$data[0]";
	my $S=$data[4]-1;
	my $E=$data[5];
	my $Strand=$data[3];

=cut
	my $sizes=$data[10];
	my $offsets=$data[11];
	$size{$data[0]}{$name}{"start"}=$S;
	$size{$data[0]}{$name}{"end"}=$E;
	$size{$data[0]}{$name}{"strand"}=$Strand;
	if(exists $size{$data[0]}{$name}{"sizes"}) {
		if($size{$data[0]}{$name}{"sizes"} eq $sizes) {
			if($size{$data[0]}{$name}{"offsets"} ne $offsets) {
				print "exists sizes $name	$size{$data[0]}{$name}{'sizes'}	$sizes\t";
				print "	$size{$data[0]}{$name}{'offsets'}	$offsets\n";
			}
		}
	}
=cut
	my @start_group=split(",",$data[8]);
	my @end_group=split(",",$data[9]);
	my @sizes;
	my @offsets;
	for my $index_group (0..(scalar(@start_group)-1)){
		my $size=$end_group[$index_group]-$start_group[$index_group]+1;
		push @sizes,$size;
		my $offset=$start_group[$index_group]-$S-1;
		push @offsets,$offset;
	}



	my $sizes=join(",",@sizes);
	my $offsets=join(",",@offsets);
	$size{$data[2]}{$name}{"start"}=$S;
	$size{$data[2]}{$name}{"end"}=$E;
	$size{$data[2]}{$name}{"strand"}=$Strand;

	if(exists $size{$data[2]}{$name}{"sizes"}) {
		if($size{$data[2]}{$name}{"sizes"} eq $sizes) {
			if($size{$data[2]}{$name}{"offsets"} ne $offsets) {
				print "exists sizes $name	$size{$data[2]}{$name}{'sizes'}	$sizes\t";
				print "	$size{$data[2]}{$name}{'offsets'}	$offsets\n";
			}
		}
	}

	$size{$data[2]}{$name}{"sizes"}=$sizes;
	$size{$data[2]}{$name}{"offsets"}=$offsets;
	#print "$data[0]	$name	$sizes	$offsets\n";
}
close C;
my $cut_line=0;
#my $cut_line=`head -2 $genome|tail -1`;
#chomp $cut_line;
#$cut_line=length($cut_line);
#-------------------  genome : $genome{chromosome}=seq ----------------------------
$time=localtime();
print ">>>>read genomes at $time\n";
my %genome;
local $/=">";
open G,$genome;
while (<G>){
	next unless(/\S/);
	next unless(/\w/);
	chomp;
	my @data=split(/\n/,$_);
	my $name=shift(@data);
	#shift(@data);
	$name=~s/\s.+//g;
	#die "$name	\n$data[0]	\n$data[1010]\n";
	my $seq=join("",@data);
	$genome{$name}=$seq;
	#print "$name\n";
	
}
close G;

#-------------------  print : $genome{chromosome}=seq ----------------------------
#-------------------  print : $size{chromosome}{chra-start_end_starnd}{size}=1,1,1 ----------------------------
#-------------------  print : $size{chromosome}{chra-start_end_starnd}{offsize}=0,1,2 ----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{start}=01222-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{end}=01222-----------------------------
#-------------------  circ_results : $size{chromosome}{chra-start_end_starnd}{strand}=------------------------------
$time=localtime();
print ">>>>output at $time\n";
open R,">$circRNAfa";
foreach my $chr (sort(keys %genome)) {
	#print "output\n";
	foreach my $circ_name (sort(keys %{$size{$chr}})) {
			my $start_junction=$size{$chr}{$circ_name}{"start"};
			my $end_junction=$size{$chr}{$circ_name}{"end"};
			my $strand=$size{$chr}{$circ_name}{"strand"};
			my @sizes=split(/,/,$size{$chr}{$circ_name}{"sizes"});
			my @offsets=split(/,/,$size{$chr}{$circ_name}{"offsets"});
			my @seq=();
			for (my $i=0;$i<@sizes ;$i++) {
				#my $start_exon=$start_junction+$offsets[$i];
				my $start_exon=$start_junction+$offsets[$i]-$cut_line;
				my $seq_exon=substr($genome{$chr},$start_exon,$sizes[$i]);
				if($strand eq "+"){
					$seq[$i]=$seq_exon;
					print R ">circ_name:$circ_name;strand:$strand;exon length: ".length($seq_exon)."\n$seq_exon\n" if($test eq "1");
				}elsif($strand eq "-"){
					my @base;
					#for (my $j=(length($seq_exon))-1;$j>=0;$j-- ) {
					for (my $j=0;$j<(length($seq_exon));$j++ ) {
						my $base=substr($seq_exon,$j,1);
						 if($base=~/A/){
							$base=~s/A/T/g;
						 }elsif($base=~/T/){
							$base=~s/T/A/g;
						 }elsif($base=~/C/){
							$base=~s/C/G/g;
						 }elsif($base=~/G/){
							$base=~s/G/C/g;
						 }elsif($base=~/a/){
							$base=~s/a/t/g;
						 }elsif($base=~/t/){
							$base=~s/t/a/g;
						 }elsif($base=~/c/){
							$base=~s/c/g/g;
						 }elsif($base=~/g/){
							$base=~s/g/c/g;
						 }
						$base[(length($seq_exon))-$j-1]=$base;
					}
					$seq[@sizes-$i-1]=join('',@base);
					#$seq[$i]=$seq_exon;
					print R ">circ_name:$circ_name;strand:$strand;exon length: ".length($seq_exon)."\n$seq[@sizes-$i-1]\n" if($test eq "1");
				}
			}
			my $seq=join('',@seq);
			#die "--------------$seq\n";
			my @lines;
			my $lines_count=int((length($seq))/50);
			for (my $i=0;$i< (length($seq));$i=$i+50) {
				my $line=substr($seq,$i,50);
				push @lines,$line;
			}
			print R ">$circ_name\n".(join("\n",@lines))."\n";
	}
}

close R;

$time=localtime();
print ">>>>END at $time\n\n";



