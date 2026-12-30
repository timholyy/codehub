#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use Cwd;
use Cwd 'abs_path';
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use threads;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($indir,$pre,$done,$species,$outdir);
#my ($indir,$outdir);

GetOptions(
				"help|?" =>\&USAGE,
				"i:s"=>\$indir,
				"p"=>\$pre,
				"d"=>\$done,
				"s:s"=>\$species,
				"o:s"=>\$outdir,
				) or &USAGE;
&USAGE unless ($indir);
#######################################################################################
#Main
#######################################################################################
$indir=abs_path $indir;
my $script_lib="/YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/ScriptManager/lib";

$outdir||=$indir;
mkdir $indir unless (-d $indir);


if ($pre) {
	mkdir "$indir/DNA" unless (-d "$indir/DNA");
	mkdir "$indir/GTF" unless (-d "$indir/GTF");
	mkdir "$indir/Annotation" unless (-d "$indir/Annotation");
	mkdir "$indir/PPI" unless (-d "$indir/PPI");
	mkdir "$indir/annoDB" unless (-d "$indir/annoDB");
	mkdir "$indir/09_TFs" unless (-d "$indir/09_TFs");
}elsif ($done) {
	my $genome=glob "$indir/DNA/*.f*a*";
	my $genome_name=basename $genome;
	my $gff=glob "$indir/GTF/*gtf*";
	my $gff_name=basename $gff;
	print "$genome\n\n$gff\n";

	`touch "$indir/GTF/lncRNA_gtf"` unless (-f "$indir/GTF/lncRNA_gtf");
	`touch "$indir/DNA/mature.fa"` unless (-f "$indir/DNA/mature.fa");

	open (my $ini,">$outdir/refCfg.ini") or die $!;
	print $ini "DNA=$indir/DNA/$genome_name\n";
	print $ini "GTF=$indir/GTF/$gff_name\n";
	print $ini "GTFbed=$indir/GTF/GTF.bed\n";
	print $ini "hrds=$indir/DNA/hrds.txt\n";
	print $ini "RefDatabase_info=$indir/DNA/RefDatabase_info\n";
	print $ini "Annotation=$indir/Annotation/Annotation.xls\n";
	print $ini "Anno_summary=$indir/Annotation/Annotation.stat\n";
	print $ini "lncRNA_gtf=$indir/GTF/lncRNA_gtf\n";
	print $ini "matureMiRNA=$indir/DNA/mature.fa\n";
	print $ini "annoDB=$indir/annoDB/\n";
	print $ini "ppi=$indir/PPI/PPI.txt\n";
	print $ini "cytoBand=$indir/DNA/cytoband.txt\n";
	print $ini "chr_list=$indir/DNA/chr_list\n";
	print $ini "DEXSeq_gff=$indir/GTF/DEXSeq.gff\n";
	print $ini "hisat2SS=$indir/GTF/genome.ss\n";
}else{
	my $genome=glob "$indir/DNA/*.f*a*";
	my $genome_name=basename $genome;
	my $gff=glob "$indir/GTF/*gtf*";
	my $gff_name=basename $gff;
	print "$genome\n\n$gff\n";


	my ($base_stat)=(`perl $script_lib/PrepRef/calculate_fasta_basepair/calculate_fasta_basepair.pl -i $genome`)=~/(\d+)/;


	#touch RefDatabase_info
	open (my $ref,">$indir/DNA/RefDatabase_info") or die $!;
	print $ref "Genome\t$genome_name\nGenebuild by\tEnsemble\n"
			."Database version\t\nBase Pairs\t$base_stat\n";

	#index
	`hisat2-build -p 12 $genome $genome`;
	`samtools faidx $genome`;

	`perl $script_lib/PrepRef/create_hrds/create_hrds.pl -i $genome -o $indir/DNA/hrds.txt -org $species`;

	`extract_splice_sites.py $gff> $indir/GTF/genome.ss`;

	`perl $script_lib/PrepRef/gtf2bed/gtf2bed.pl $gff > $indir/GTF/GTF.bed`;

	mkdir "$indir/annoDB" unless (-d "$indir/annoDB");

	`gtfToGenePred -genePredExt $gff $indir/annoDB/Anno_refGene.txt`;

	`perl /YZGROUP4/STORAGE/personalbio/Work/Transcriptome/Datum/Public/software/annovar/retrieve_seq_from_fasta.pl --format refGene --seqfile $genome $indir/annoDB/Anno_refGene.txt --out $indir/annoDB/Anno_refGeneMrna.fa`;

	`less -S $genome|grep ">"|cut -d \" \" -f 1|sed 's/>//g' > $indir/DNA/chr_list`;

	if (-f "$indir/DNA/cytoBand.txt.gz") {
		`perl $script_lib/PrepRef/create_cytoband/create_cytoband.pl -i $indir/DNA/cytoBand.txt.gz -c $indir/DNA/chr_list -o $indir/DNA/cytoband.txt`;
	}else{
		`perl $script_lib/PrepRef/create_cytoband/create_cytoband.pl -i $indir/DNA/hrds.txt -c $indir/DNA/chr_list -o $indir/DNA/cytoband.txt`;
	}

	`python $script_lib/DE/exon_DEXSeq/dexseq_prepare_annotation.py $gff $indir/GTF/DEXSeq.gff`;
}
#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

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


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	20191008
Author:		zhangxq\@personalbio.cn
 Description:	
       Usage:
		Options:
		-i <input>	input dir, eq genome,
		-p		create  dir,
		-d		create refCfg.ini,
		-s <species>
		-h		help

USAGE
	print $usage;
	exit;
}
