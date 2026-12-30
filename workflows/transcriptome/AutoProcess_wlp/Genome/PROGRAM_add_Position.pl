#!/usr/bin/perl -w
use strict;

use Getopt::Long;

my $usage=<<"USAGE";
   >>>>  Usage:
        1. get cytoband file from chromsome list and chromosome length file (or all cytoband form UCSC)
        	perl $0 -program 1 -chromosome <> -in <> -out <> 

        2. mRNA: get position info for mRNA ,based on DESeq results and GTF
		perl $0 -program 2 -cytoBand <> -GTF <> -DESeq <> -out_prefix <>

        3. lncRNA: get position info for lncRNA ,based on DESeq results and GTF
		perl $0 -program 3 -cytoBand <> -GTF <> -DESeq <> -out_prefix <>

	4. lncRNA: get position info for lncRNA ,based on DESeq results and GTF
		perl $0 -program 4 -cytoBand <> -DESeq <> -out_prefix <>


   >>>>  Parameters:
        <chromosome>   chromosomes
               <GTF>   /home/transcriptome/Database/genome/Ovis_aries/GTF/Ovis_aries.Oar_v3.1.78.gtf  or lncRNA.gtf
                <in>   "cytoBand.tx" from UCSC or "hg19.tx" from tcreat_hdrs.pl
               <out>   cytoBand_chroose.txt
          <cytoBand>   cytoBand_chroose.txt
             <DESeq>   GB_vs_XB.mRNA.DESeq_results.txt   GB_vs_XB.lncRNA.DESeq_results.txt   GB_vs_XB.circRNA.DESeq_results.txt 
        <out_prefix>   GB_vs_XB




USAGE

my ($program,$chromosome,$GTF,$in,$out,$cytoBand,$out_prefix,$DESeq);
GetOptions(
                "program=s"=>\$program,
                "chromosome=s"=>\$chromosome,
                "GTF=s"=>\$GTF,
                "in=s"=>\$in,
                "out=s"=>\$out,
                "cytoBand=s"=>\$cytoBand,
                "out_prefix=s"=>\$out_prefix,
                "DESeq=s"=>\$DESeq,

);
die $usage unless($program);
if($program eq "1"){
	die $usage unless($chromosome && $in && $out);

	my $chr_list=&CHROM($chromosome);
	&BAND($chr_list,$in,$out);
}
if($program eq "2"){
	die $usage unless($cytoBand && $GTF && $DESeq && $out_prefix);
	my $max_chr=&MAX_CHR($cytoBand);
	my ($gene_position)=&GTF("mRNA",$GTF);
	&addPosition("mRNA",$gene_position,$DESeq,$out_prefix,$max_chr);
}
if($program eq "3"){
	die $usage unless($cytoBand && $GTF && $DESeq && $out_prefix);
	my $max_chr=&MAX_CHR($cytoBand);
	my ($gene_position)=&GTF("lncRNA",$GTF);
	&addPosition("lncRNA",$gene_position,$DESeq,$out_prefix,$max_chr);
}

if($program eq "4"){
	die $usage unless($cytoBand && $DESeq && $out_prefix);
	my $max_chr=&MAX_CHR($cytoBand);
	&addPosition_circ("circRNA",$DESeq,$out_prefix,$max_chr);
}

sub CHROM{
	my $chromosome=$_[0];
	my %chr_list;
	open F,$chromosome;
	while (<F>) {
		next unless(/\S/);
		chomp;
		$chr_list{$_}=1;
		$chr_list{"chr$_"}=1;
	}
	close F;
	return(\%chr_list);
}
sub MAX_CHR{
	my $band_new=$_[0];
	my %max_chr;
	open F,$band_new;
	while (<F>) {
		 next unless(/\S/);
		 next if(/hromosome/);
		 chomp;
		 my ($chr,$end)=(split(/\t/,$_))[0,2];
		 if(!(exists $max_chr{$chr}) or ($max_chr{$chr}<$end)) {
				$max_chr{$chr}=$end;
		}
	}
	close F;
	return(\%max_chr);

}

sub BAND{
 my %chr_list=%{$_[0]};
 my $band=$_[1];
 my $band_new=$_[2];
 my %max_chr;
if($band =~ /gz$/){
	open F,"gunzip -dc $band|";
}else{
	 open F,$band;
}
 open R,">$band_new";
 while (<F>) {
	 next unless(/\S/);
	 next if(/hromosome/);
	 chomp;
	 if(/^>/){
		my ($chr,$end)=(split(/\t/,$_))[0,1];
		$chr=~s/>/chr/g;
		next unless(exists $chr_list{$chr});
		$end=~s/^.len.//;
		my $start=int($end/20);
		print R "$chr	0	$start	start	gpos25\n";
		print R "$chr	$start	$end	end	stalk\n";
	 }else{
		my ($chr,$end)=(split(/\t/,$_))[0,2];
		next unless(exists $chr_list{$chr});
		print R $_."\n";
	 }
 }
 close R;
 close F;
 #return(\%max_chr);
}


sub addPosition{
 my $type=$_[0];
 my %gene_position=%{$_[1]};
 my $DESeq=$_[2];
 my $out_prefix=$_[3];
 my %max_chr=%{$_[4]};
 my $out="$out_prefix.$type.position.txt";

 open F,$DESeq;
 open R,">$out";
 print R "Chromosome	Star	End	id	GeneName	log2FC	pvalue	color\n";
 while (<F>) {
	 next unless(/\S/);
	 next if(/^id/);
	 chomp;
	 my @d=split(/\t/,$_);

	 my ($id,$GeneName,$log2FC,$pvalue,$regulation);
	if($type eq "mRNA"){
		 ($id,$GeneName,$log2FC,$pvalue,$regulation)=@d[0,1,6,7,10];
	}elsif($type eq "lncRNA"){
		($id,$GeneName,$log2FC,$pvalue,$regulation)=@d[0,1,7,8,11];
	}

	if($regulation eq "Up Regulation"){
		$regulation="red";
	}elsif($regulation eq "Down Regulation"){
		$regulation="green";
	}elsif($regulation eq "Nodiff"){
		$regulation="grey";
	}

	 my $position;
	 if(exists $gene_position{$id}){
		 $position=$gene_position{$id};
	 }else{
		 die "No position info for $id\n\n";
	 }
	 my ($Chromosome,$Star,$End,$Strand)=split(":",$position);
	 my $chr="chr".$Chromosome;
	 if((exists $max_chr{$Chromosome})){
		 $Chromosome=$Chromosome;
	 }elsif(exists $max_chr{$chr}){
		 $Chromosome=$chr;
	 }else{
		 next;
	 }
	 next if($End>$max_chr{$Chromosome});
	 print R "$Chromosome	$Star	$End	$Strand	$GeneName	$log2FC	$pvalue	$regulation\n";
 }
 close F;
 close R;
}
sub addPosition_circ{
 my $type=$_[0];
 my $DESeq=$_[1];
 my $out_prefix=$_[2];
 my %max_chr=%{$_[3]};
 my $out="$out_prefix.$type.position.txt";
 open F,$DESeq;
 open R,">$out";
 print R "Chromosome	Star	End	Strand	GeneName	log2FC	pvalue	color\n";
 while (<F>) {
	next unless(/\S/);
	next if(/^id/);
	chomp;
	my @d=split(/\t/,$_);
	$d[2]=~s/-$/pp/g;
	$d[2]=~s/-/:/g;
	$d[2]=~s/pp$/-/g;
	my ($Chromosome,$Star,$End,$Strand)=(split(/:/,$d[2]))[0,1,2,3];
	my ($GeneName,$log2FC,$pvalue,$regulation)=@d[0,7,8,10];
	if($regulation eq "Up Regulation"){
		$regulation="red";
	}elsif($regulation eq "Down Regulation"){
		$regulation="green";
	}elsif($regulation eq "Nodiff"){
		$regulation="grey";
	}

	 my $chr="chr".$Chromosome;

	 if((exists $max_chr{$Chromosome})){
		 $Chromosome=$Chromosome;
	 }elsif(exists $max_chr{$chr}){
		 $Chromosome=$chr;
	 }else{
		 next;
	 }
	 next if($End>$max_chr{$Chromosome});
	if($Chromosome eq "chrJH921857.1"){
		print $_."\n";
	}

	print R "$Chromosome	$Star	$End	$Strand	$GeneName	$log2FC	$pvalue	$regulation\n";
 }

 close R;
 close F;
}

sub GTF{
        my $type=$_[0];
        my $file=$_[1];
        my (%gene_position,%RNA_position);
        open F,$file;
        while (<F>) {
		next if(/^\#/);
                my @d=split(/\t/,$_);
				next unless(($d[2] eq "gene") or ($d[2] eq "transcript"));
                my $gene_position="$d[0]:$d[3]:$d[4]:$d[6]";
				my ($gene,$gene1,$RNA,$RNA1);
				if($d[8] =~ /^gene_id \"([^\"]+)\"/){
					$gene=$1;
					$gene1=$gene;
					$gene1=~s/\..+$//g;
					#print "$1\n";
					$gene_position{$gene}=$gene_position;
					$gene_position{$gene1}=$gene_position;	
			}
				if($d[8] =~ /\stranscript_id \"([^\"]+)\"/){
					$RNA=$1;
					$RNA1=$RNA;
					$RNA1=~s/\..+$//g;
                			$RNA_position{$RNA}=$gene_position;
			                $RNA_position{$RNA1}=$gene_position;
					#print "$RNA	$gene_position\n";
				}
        }
        close F;
		if($type eq 'mRNA'){
	        return(\%gene_position);
		}elsif($type eq 'lncRNA'){
	        return(\%RNA_position);
		}
}
