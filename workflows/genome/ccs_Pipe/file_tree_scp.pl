#read sample list
my @file=glob("1_RawData/*.subreads.summary");
my $name;
my @list=map{($name)=$_=~/1_RawData\/([^\/]+).subreads.summary/;$name;}@file;


my $outdir="Scp_tmp";
mkdir $outdir unless -d $outdir;

chomp(my $dir=`pwd`);
`ln -s $dir/report $outdir/`;
`mkdir -p $outdir/1_RawData/`;
`mkdir -p $outdir/2_HiFiRead/`;

foreach my $x (@list) {
    `ln -s $dir/1_RawData/${x}.subreads.bam $outdir/1_RawData/`;
    `ln -s $dir/1_RawData/${x}.subreads.bam.md5 $outdir/1_RawData/`;
    #`ln -s $dir/1_RawData/${x}.subreads.fastq.gz $outdir/1_RawData/`;
    #`ln -s $dir/1_RawData/${x}.subreads.fastq.gz.md5 $outdir/1_RawData/`;
    `ln -s $dir/1_RawData/${x}_subreads_length.pdf $outdir/1_RawData/`;
    `ln -s $dir/1_RawData/${x}_subreads_length.png $outdir/1_RawData/`;
    `ln -s $dir/1_RawData/${x}.subreads.summary $outdir/1_RawData/`;

    `ln -s $dir/2_HiFiRead/${x}.ccs.bam $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.bam.md5 $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.fastq.gz $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.fastq.gz.md5 $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.fasta.gz $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.fasta.gz.md5 $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}.ccs.summary $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}_ccs_length.pdf $outdir/2_HiFiRead/`;
    `ln -s $dir/2_HiFiRead/${x}_ccs_length.png $outdir/2_HiFiRead/`;
}

print "scp -r G08\@192.168.1.216:${dir}/$outdir/* .\n";


