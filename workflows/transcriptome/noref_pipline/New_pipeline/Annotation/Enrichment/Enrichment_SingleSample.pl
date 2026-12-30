#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#								main
#######################################################################################



my %config=&Command_option();
my $kegg_term_file="$Bin/KEGG_term";

my $out_dir=$config{"out_dir"};
mkdir $out_dir unless(-d $out_dir);
$out_dir=&ABSOLUTE_DIR($out_dir);
my %annotation=&Get_Annotation($config{"annotation"});

my %kegg_anno=%{$annotation{"KEGG"}};
my ($allkegg,$allPath,@list)=&KEGG_Pathway(\%kegg_anno);

#open LIST,"$kegg_term_file" or die "need file $kegg_term_file\n";
open OUT,">$out_dir/kegg.txt";
print OUT "level1\tlevel2\tcount\tgene\n";
foreach (@list) {
	chomp $_;
	next if(/^$/);
	s/\r//;
	my @lines=split "\t",$_;
#	print Dumper($$allkegg{$lines[1]});
	print OUT $_,"\t",scalar(@{$$allkegg{$lines[1]}})||0,"\t",join(";",@{$$allkegg{$lines[1]}})||"-","\n";
}
open PAS,">$out_dir/pathway.txt";
print PAS $allPath,"\n";



###############################################draw DEG and Enrichment plot###############################################################
#####GO
	system("Rscript $Bin/kegg_enrichment_single.r $out_dir/kegg.txt  $out_dir/KEGG.pdf");
	print "Rscript $Bin/kegg_enrichment_single.r $out_dir/kegg.txt  $out_dir/KEGG.pdf\n";











#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
sub Command_option{
	my ($input,$dOut,$anno,$sly,$p_cut,$fc_cut);
	GetOptions(
				"help|?" =>\&Command_option,
				"out_dir:s"=>\$dOut,
				"Annotation:s"=>\$anno,
				"slim_type:s"=>\$sly,
				"pvalue:s"=>\$p_cut,
				"log2fc:s"=>\$fc_cut,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2014.10.08
       Usage:
		Options:
		-out_dir		<directory>	output directory,forced
		-Annotation			<file>		unigene annotation file ,with 3 column, unigene_name GO id and KEGG id
		-pvalue			<float>		max P value for DEG
		-log2fc			<num>	min fold change for DEG
		-cpu			<string>	number of cpu to use when go enrich
		-h		help
USAGE
	unless (  $dOut && -f $anno  ){
		print $usage;
		exit;
	}
	$p_cut||=0.05;$fc_cut||=1;
	my %command=(
		"annotation" => $anno,
		"out_dir" => $dOut,
		"slim_type" => $sly,
		"pvalue" => $p_cut,
		"log2fc" => $fc_cut
	);
	return %command;
}

sub Get_Annotation{
	my $infile=shift @_;
	my %hash;
	open ANNO,$infile or die $!;
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		$hash{"KEGG"}{$lines[0]}=$lines[3] unless($lines[3] eq '-');
		$hash{"GO"}{$lines[0]}=$lines[2] unless($lines[2] eq '-');
		$hash{"eggNOG"}{$lines[0]}=$lines[4] unless($lines[4] eq '-');
		$hash{"eggNOG_Categore"}{$lines[0]}=$lines[5] unless($lines[5] eq '-');
		$hash{"Swissprot"}{$lines[0]}=$lines[6] unless($lines[6] eq '-');
		$hash{"NR"}{$lines[0]}=$lines[7] unless($lines[7] eq '-');
	}
	close ANNO;
	return %hash;
}

sub Get_DEG{
	my $file=shift @_;
	my %up;
	my %down;
	open DEG,$file or die $!;
	while (<DEG>) {
		chomp $_;
		next if(/^$/ || /baseMean/);
		my @lines=split "\t",$_;
		next if($lines[7] eq 'NA');
		next if($lines[7] > 0.05);
		next if($lines[6]!~/Inf/ && abs($lines[6]) < 1 );
		$up{$lines[1]}=1 if($lines[3] > $lines[4]);
		$down{$lines[1]}=1 if($lines[3] < $lines[4]);
	}
	close DEG;
	return \%up,\%down;
}



sub KEGG_Pathway{
	my %kegg=%{$_[0]};
	my %up;my %down;
	%up=%{$_[1]} if(defined $_[1]);
	%down=%{$_[2]} if(defined $_[2]);
	my %ko;
	foreach my $gene (keys %kegg) {
		if (%up || %down) {
			if(exists $up{$gene} ){
				$ko{"ko:".$kegg{$gene}}{$gene}="red";
			}elsif (exists $down{$gene}) {
				$ko{"ko:".$kegg{$gene}}{$gene}="green";
			}else{
				next;
			}
		}else{
			$ko{"ko:".$kegg{$gene}}{$gene}=" ";
		}
	}
	my %map;
	my %des;
	my %r;
	open R,"$Bin/r" or die $!;
	while (<R>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		$lines[0]=~s/ko//;
		$lines[1]="ko:".$lines[1];
#		$map{"ko".$lines[0]}+=scalar(keys %{$ko{$lines[1]}});
		map{$map{"ko".$lines[0]}{$_}=$ko{$lines[1]}{$_}}keys %{$ko{$lines[1]}};
#		print scalar(keys %{$ko{$lines[1]}}),"\n";

		$r{"ko".$lines[0]}{$lines[1]}={%{$ko{$lines[1]}}};
		$des{$lines[1]}=$lines[2];
	}
	close R;
	open PATHWAY,"$Bin/pathway" or die $!;
	my %stat;
	my $old="-";
	my %t;
	my $Pathway;
	my @list;
	my $A;
	while (<PATHWAY>) {
		chomp $_;
		next if(/^$/);
#		$_=~s/[A|B|C]\t//;
		my @lines=split "\t",$_;
		my $level=shift @lines;
		$A=$lines[0] if($level eq "A");
		push @list,$A."\t".$lines[0] if($level eq "B");
		if ($lines[0]=~/^ko/) {
			%t=(%t,%{$map{$lines[0]}}) if exists $map{$lines[0]};
		}else{
			$stat{$old}=[keys %t];
			%t=();
			$old=$lines[0];
		}
		$_=~s/[A|B|C]\t//;
		$Pathway.=$_."\n";
		if (exists $r{$lines[0]}) {
			foreach my $KO (keys %{$r{$lines[0]}}) {
				foreach my $gene (keys %{$r{$lines[0]}{$KO}}) {
					$Pathway.="\t".$KO."\t".$gene."\t".$des{$KO}."\t".$r{$lines[0]}{$KO}{$gene}."\n";
				}
			}
		}
	}
	$stat{$old}=[keys %t] ;
#	foreach my $key (keys %stat) {
#		print $key,"\t",$stat{$key},"\n";
#	}
	return (\%stat,$Pathway,@list);
}

sub Check{
	my $dir=shift @_;
	my @file=glob($dir."/sge*/*Interrupted");
	if (@file) {
		return "sam sh may not complete in $dir\n";
	}else{
		return "";
	}
	

}



sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
