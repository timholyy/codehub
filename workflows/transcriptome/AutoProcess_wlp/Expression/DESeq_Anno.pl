#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;
use ScriptManager;


my ($dir_DESeq,$DESeq_file,$annotaion,$type,$position,$cytoBand);
GetOptions(
                "OD=s"=>\$dir_DESeq,
                "FS=s"=>\$DESeq_file,
                "ANN=s"=>\$annotaion,
                "POS=s"=>\$position,
                "CB=s"=>\$cytoBand,
                "T=s"=>\$type,

            );



my $usage=<<"USAGE";
	Usage:
	$0 -OD <dir_DESeq> -FS <DESeq_file> -ANN <annotation.xls> -T <mRNA,circRNA> -POS <position.txt> -CB <cytoBand.txt> 
		<-OD> out directory for DESeq
		<-FS> DESeq_file
		<-ANN> annotation.xls for mRNA, circRNA.info.txt for circRNA
		<-POS> position, contain:GeneID,chromosome,Start,End,Strand
		<-CB> cytoBand.txt
		<-T> mRNA ,circRNA

USAGE

die $usage unless($dir_DESeq and $DESeq_file and $annotaion and $type and $position and $cytoBand);

`mkdir -p $dir_DESeq` unless(-d $dir_DESeq);

my ($anno,$anno_head)=&ANN($annotaion,$type);
my ($pos)=&POS($position);

my %anno=%{$anno};
my %pos=%{$pos};

my %position_file;
#my $Rscript_DESeq_genome_circos="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/PROGRAM_genome_circlize.R";
my $Rscript_DESeq_genome_circos="/PERSONALBIO/work/transcriptome/t00/software/pipline/ScriptManager/lib/DE/genome_circlize/PROGRAM_genome_circlize.R";

open F,"$DESeq_file";
open DESTAT,">$dir_DESeq/DEG_stat.txt";
print DESTAT join("\t","Control","Treat","Up-regulated","Down-regulated","Total")."\n";
while (<F>) {
		chomp;
		next unless(/\S/);
		next if(/^\#/);
		my ($name,$file)=split("\t",$_);
		my ($ctrl,$case)=split("_vs_",$name);
		my $new_file="$dir_DESeq/$name.DESeq.txt";
		my $new_up_file="$dir_DESeq/$name.DESeq.UP.txt";
		my $new_down_file="$dir_DESeq/$name.DESeq.DOWN.txt";
		my $position_file="$dir_DESeq/$name.position";
		$position_file{$position_file}=1;
		my $up_number=0;
		my $down_number=0;
		print "";
		open P,">$position_file";
		print P "Chromosome	Start	End	Strand	GeneName	log2FC	pvalue	color\n";
		open R,">$new_file";
		open UP,">$new_up_file";
		open DOWN,">$new_down_file";
		open FF,"$file";
		while (<FF>) {
			chomp;
			next unless(/\S/);
			next if(/^\#/);
			my @lines=split("\t",$_);
			if(/^id\s/){
				$lines[0]="Gene ID";
				$lines[2]=$ctrl;
				$lines[3]=$case;
				push @lines,$anno_head;
				my $lines=join("\t",@lines);
				print R "$lines\n";
				print UP "$lines\n";
				print DOWN "$lines\n";
			}else{
				my $anno=$anno{$lines[0]}||"-";
				push @lines,$anno;
				my $lines=join("\t",@lines);
				print R "$lines\n";
				if($lines[6]<0.05){
					if($lines[5]>1){
						print UP "$lines\n";
						$up_number+=1;
						print P "$pos{$lines[0]}	$lines[0]	$lines[5]	$lines[6]	red\n";
					}elsif($lines[5]< (-1) ){
						print DOWN "$lines\n";
						$down_number+=1;
						print P "$pos{$lines[0]}	$lines[0]	$lines[5]	$lines[6]	green\n";
					}else{
						print P "$pos{$lines[0]}	$lines[0]	$lines[5]	$lines[6]	grey\n";
					}
				}else{
					print P "$pos{$lines[0]}	$lines[0]	$lines[5]	$lines[6]	grey\n";
				}
			}

		}
		close FF;
		close R;
		close UP;
		close DOWN;
		close P;
		my $total_de_number=$up_number+$down_number;
		print DESTAT join("\t",$ctrl,$case,$up_number,$down_number,$total_de_number)."\n";
}
close F;
close DESTAT;
`Rscript \$SCRIPTMANAGER_LIB/DE/DEG_stat/DEG_stat.r $dir_DESeq/DEG_stat.txt $dir_DESeq`;

my $position_file=join(",",(sort(keys %position_file)));
my $command="Rscript $Rscript_DESeq_genome_circos -cytoBand $cytoBand -position $position_file -out $dir_DESeq/DESeq_Gcircos.pdf\n";
print "$command";
system($command);

sub ANN{
	my ($file,$type)=@_;
	my %anno;

	open F,$file;
	my $head;
	while (<F>) {
		chomp;
		next unless(/\S/);
		next if(/^\#/);
		my @lines=split("\t",$_);
		if($type eq "mRNA"){
			@lines=@lines;
		}elsif($type eq "circRNA"){
			@lines=@lines[0,1,10..(scalar(@lines)-1)];
		}
		my $gene=shift @lines;

		my $lines=join("\t",@lines);
		if(/^Gene ID/ or /^name\s/){
			$head=$lines;
		}else{
			$anno{$gene}=$lines;
		}


	}
	close F;
	return(\%anno,$head);
}
sub POS{
	my $file=$_[0];

	my %posit;
	open F,$file;
	while (<F>) {
		chomp;
		next unless(/\S/);
		next if(/^\#/);
		my @lines=split("\t",$_);
		my $gene=shift @lines;
		my $lines=join("\t",@lines);
		if(/^name\s/){	#table head
			@lines=("GeneName","Chromosome","Start","End","Strand");
		}else{
			$posit{$gene}=$lines;
			#print "$gene	$lines\n";

		}
	}
	close F;
	return(\%posit);
}
