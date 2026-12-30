#!/usr/bin/perl -w
if (@ARGV!=3) {
	print "perl Reference lib prefix \n";
	print "the lib file like this\n";
	print "\tPE400 name.SOAP_cor_R1.fq name.SOAP_cor_R2.fq P\n";
	exit;
}
my ($ref, $lib, $prefix) = @ARGV;
my $round = 1;
my $output = $prefix . "_Round" . $round;
while(1) {
    Correction($ref, $lib, $output);
    my $change = $output . ".changes";
    $ref = $output . ".fasta";
    my $change_num = `cat $change | wc -l`;
    chomp($change_num);
    last if($change_num == 0);
    $round++;
    $output = $prefix . "_Round" . $round;
}
sub Correction {
    my ($ref, $lib, $output) = @_;
    system("bwa index $ref");
    open(IN, $lib) || die $!;
    my $cpu = 8;
    my $frag;
    while(<IN>) {
        chomp;
        next if(/^#/);
        next if(/^$/);
        my ($lib, $read1, $read2) = split /\s+/; 
        my $sai1 = $read1 . ".sai";
        my $sai2 = $read2 . ".sai";
        system("bwa aln -t $cpu $ref $read1 > $sai1");
        system("bwa aln -t $cpu $ref $read2 > $sai2");
        my $sam = $output . "_" . $lib . ".sam";
        my $tag = "\'\@RG\\tID:Test\\tSM:Test\\tLB:$lib\\tPU:HiSeq\\tPL:TEST\'";
        system("bwa sampe -a 2000 -f $sam -r $tag $ref $sai1 $sai2 $read1 $read2");
        my $bam = $output . "_" . $lib . ".bam";
#        system("samtools view -bS -o $bam $sam");
        system("samtools view -@ $cpu -bS -F 12 -o $bam $sam");
        my $sorted = $output . "_" . $lib . ".sorted.bam";
        my $bai = $sorted;
        $bai =~ s/bam/bai/;
        system("java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/picard/picard.jar SortSam TMP_DIR=. I=$bam O=$sorted SO=coordinate VALIDATION_STRINGENCY=LENIENT");
        system("java -jar /PERSONALBIO/work/genome/g00/software/biosoftware/picard/picard.jar BuildBamIndex TMP_DIR=. I=$sorted O=$bai VALIDATION_STRINGENCY=LENIENT");
        $frag .= "--frags $sorted ";
        system("rm -f $sam $bam $sai1 $sai2");
    }
    system("java -jar /PERSONALBIO/work/genome/g00/Script_project/EukDraft/pilon/pilon-1.18.jar --genome $ref $frag --output $output --vcf --fix bases --changes  --threads 8");
    system("rm -f *bam *bai");
}
