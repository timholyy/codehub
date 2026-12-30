#!/usr/bin/perl
use strict;
use warnings;

if($#ARGV ne 0){
    print "perl Fungi_file_tree.pl Samplename\n";
    exit;
}

my $name=$ARGV[0];

my @list;

my $outdir="Result_scp";
mkdir $outdir unless -d $outdir;
chomp(my $dir=`pwd`);
push (@list,$name);

foreach my $x (@list) {

	`mkdir -p $outdir/$x/1_RawData/`;
        `mkdir -p $outdir/$x/1_RawData/QC/`;
	`mkdir -p $outdir/$x/2_HQData`;
	`mkdir -p $outdir/$x/3_Survey`;
	`mkdir -p $outdir/$x/4_Assembly`;
	


	`ln -s $dir/1_RawData/*PE400_R[12]*q.gz ${outdir}/$x/1_RawData/`;
        `ln -s $dir/1_RawData/QC/* ${outdir}/$x/1_RawData/QC/`;
	`ln -s $dir/1_RawData/{*.summary,*md5,md5.txt} ${outdir}/$x/1_RawData/`;
	#`ln -s $dir/1_RawData/fastQC ${outdir}/$x/1_RawData/`;

	
	`ln -s $dir/2_HQData/*q.gz ${outdir}/$x/2_HQData/`;
	`ln -s $dir/2_HQData/{*summary,*md5,md5.txt} ${outdir}/$x/2_HQData/`;

	`ln -s $dir/3_Survey/19_kmer.histo ${outdir}/$x/3_Survey/19_kmer.histo `;
        `ln -s $dir/3_Survey/kmer_summary.xls ${outdir}/$x/3_Survey/kmer_summary.xls `;
        `ln -s $dir/3_Survey/plot.png ${outdir}/$x/3_Survey/plot.png `;
	`ln -s $dir/3_Survey/summary.txt ${outdir}/$x/3_Survey/summary.txt `;

	`ln -s $dir/4_Assembly/*fna  ${outdir}/$x/4_Assembly/ `;
	`ln -s $dir/4_Assembly/*summary  ${outdir}/$x/4_Assembly/ `;
	`ln -s $dir/4_Assembly/*agp  ${outdir}/$x/4_Assembly/ `;



	`ln -s $dir/Report/Report.html ${outdir}/$x/Report/`;
        `ln -s $dir/Report/pictures ${outdir}/$x/Report/`;
        `ln -s $dir/Report/table ${outdir}/$x/Report/`;
        `ln -s $dir/Report/static ${outdir}/$x/Report/`;


}
