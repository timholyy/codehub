#! /usr/bin/perl -w
use strict;
use warnings;
use File::Basename qw(basename dirname);

if(@ARGV != 5)  {
    print "perl MiSeqQuality.pl sample Read1 Read2  CleanData DestDir\n";
    exit;
}
print "MiSeq Quality Trim Version 1.0 \n";
print "MiSeq Quality Trim started at ", `date`;
my ($sample, $fq1, $fq2, $clean, $DestDir) = @ARGV;
my $raw_dir = $DestDir."/Raw_Data";
my $clean_dir = $DestDir."/Clean_cutData";
mkdir $raw_dir unless (-d $raw_dir);
mkdir $clean_dir unless (-d $clean_dir);
my $qual_cut = 20;
my $length_cut = 50;
my $qformat = 33;
#my %outfq = cutadapter($fq1, $fq2, $sample);
my $prefix = $clean_dir . "/" . $sample;
my ($trimsummary, $cut_read)= QualityTrim($qformat, $prefix, $qual_cut, $length_cut, $clean, $fq1, $fq2, $sample);
my $rawsummary = SeqStat($fq1, $fq2, $raw_dir, $cut_read, $sample);
SeqStat_OUTPUT($sample, $rawsummary, $trimsummary, $clean_dir);
print "MiSeq Quality Trim ended at", `date`;
=head2  cutadapter
 Title   : cutadapter
 Usage   : my %outfq = cutadapter($R1, $R2);
 Function: cut adapter sequence
 Return  : read1 and read2 with adapter sequence removed
 Args    : two fastq read file
=cut
sub cutadapter  {
    print "Cutadapter started at ",  `date`;
    my ($R1, $R2, $prefix) = @_;
	my %outfq;
	my $outfq1 = $prefix . '_cut_R1.fq';
	my $outfq2 = $prefix . '_cut_R2.fq';
	system("cutadapt --discard-trimmed -n 3 -e 0.1 -a AGATCGGAAGAGC -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT   -o $outfq1 -p $outfq2  $R1 $R2  ");
    print "Cutadapter end at ", `date`;	
	return($outfq1,$outfq2);
}
sub QualityTrim  {
    print "Quality Trim started at ", `date`;
    my ($qformat, $prefix, $qual_cut, $length_cut, $clean, $fq1, $fq2, $sample) = @_;

    my $total_read_num = 0;
    my $total_read_bases = 0;
    my $avg_read_length = 0;
    my $gc_num = 0;
    my $gc_content = 0;
    my $total_atcg_num = 0;
    my $n_num = 0;
    my $n_rate = 0;
    my $Q20_base = 0;
    my $Q20_rate = 0;
    my $Q30_base = 0;
    my $Q30_rate = 0;
    my %quals;


	my $clean_cut = ($clean + rand(2)) * 10**9;
	my $cut_reads;
    my @R1_files=split ",",$fq1;
    my @R2_files=split ",",$fq2;
    my $outfq1 = $prefix . "_clean_R1.fq.gz";
    my $outfq2 = $prefix . "_clean_R2.fq.gz";
    open(FOUT1, "|gzip -c > $outfq1") || die "could not open $outfq1 \n";
    open(FOUT2, "|gzip -c > $outfq2") || die "could not open $outfq2 \n";
    my $notMatchCutLine=1;
    for (my $i = 0;$i<@R1_files;$i++){
        my ($Infq1,$Infq2) = &cutadapter($R1_files[$i],$R2_files[$i],$sample);
        if($Infq1 =~ /\.gz/) {
            open(FIN1, "gzip -dc $Infq1 |") || die "could not open $Infq1 \n";
        }
        else {
            open(FIN1, $Infq1) || die "could not open $Infq1 \n";
        }
        if($Infq2 =~ /\.gz/) {    
            open(FIN2, "gzip -dc $Infq2 |") || die "could not open $Infq2 \n";
        }   
        else { 
            open(FIN2, $Infq2) || die "could not open $Infq2 \n";
        }
        while($notMatchCutLine)  {
            my $seq_name1 = <FIN1>;
            my $seq_name2 = <FIN2>;
            if($seq_name1=~/\/1$/){
                $seq_name1=~s/\/1$/ 1/;
                $seq_name2=~s/\/2$/ 2/;
            }
            if(!defined($seq_name2))  {
                    last;
            }
            my @name1=split /\s+/,$seq_name1;
            my @name2=split /\s+/,$seq_name2;
            if ($seq_name1 eq $seq_name2 || $name1[0] ne $name2[0]) {
                die "seq_name err:$seq_name1$seq_name2";
            }
            my $seq1 = <FIN1>;
            my $seq2 = <FIN2>;
            my $qname1 = <FIN1>;
            my $qname2 = <FIN2>;
            my $qual1 = <FIN1>;
            my $qual2 = <FIN2>;
            chomp($seq_name1);
            chomp($seq_name2);
            chomp($seq1);
            chomp($seq2);
            chomp($qname1);
            chomp($qname2);
            chomp($qual1);
            chomp($qual2);
            if (length($seq1) ne length($seq2)) {
                my @len=sort{$a<=>$b}(length($seq1) , length($seq2));
                $seq1=substr($seq1,0,$len[0]);
                $seq2=substr($seq2,0,$len[0]);
                $qual1=substr($qual1,0,$len[0]);
                $qual2=substr($qual2,0,$len[0]);
            }
            next if(length($seq1) < 50 || length($seq2) < 50);
            my @mid1 = split /[\t\s\#]/, $seq_name1;
            my @mid2 = split /[\t\s\#]/, $seq_name2;
            if($mid1[0] ne $mid2[0])  {
                die "Error: hava different names \n";
            }
            my @qual1 = split //, $qual1;
            my @qual2 = split //, $qual2;
            my @quals = (@qual1, @qual2);
            my $total_qual1;
            my $total_qual2;
            foreach my $q (@qual1) {
                $q = ord($q) - $qformat;
                $quals{$q}++;
                $total_qual1 += $q
            }
            foreach my $q (@qual2) {
                $q = ord($q) - $qformat;
                $quals{$q}++;
                $total_qual2 += $q
            }
            my $num_base1 = @qual1;
            my $num_base2 = @qual2;
            my $seq = $seq1 . $seq2;		
            if(($total_qual1 / $num_base1 >= 20) && ($total_qual2/$num_base2 >= 20))	{
                $total_read_num += 2;
                $total_read_bases += $num_base1 + $num_base2;
                $gc_num += ($seq =~  tr/cgCG/cgCG/);
                $total_atcg_num += ($seq=~ tr/atcgATCG/atcgATCG/);
                $n_num += ($seq=~ tr/nN/nN/);
    #			foreach my $q(@quals) {
    #				$quals{$q}++;
    #			}
                print FOUT1 $seq_name1, "\n";
                print FOUT2 $seq_name2, "\n";
                print FOUT1 $seq1, "\n";
                print FOUT2 $seq2, "\n";
                print FOUT1 "+", "\n";
                print FOUT2 "+", "\n";
                print FOUT1 $qual1, "\n";
                print FOUT2 $qual2, "\n";    			
            }
            $cut_reads = $seq_name1;
            $notMatchCutLine=0 if($total_read_bases > $clean_cut);
        }
        close FIN1;
        close FIN2;
        `rm $Infq2 $Infq1 `;

    }
        close FOUT1;
        close FOUT2;
#	 `md5sum $outfq1 > $outfq1.md5 `;
#	`md5sum $outfq2 > $outfq2.md5 `;
    &cal_md5($outfq1,$outfq2);

    $avg_read_length = int($total_read_bases/$total_read_num *100)/100;
    $n_rate = int($n_num/$total_read_bases*100000000)/1000000;
    $gc_content = int($gc_num/$total_read_bases*10000)/100;
    foreach (sort keys %quals) {
        if((ord($_) - $qformat) >= 20) {
            $Q20_base += $quals{$_};
        }
        if((ord($_) - $qformat) >= 30) {
            $Q30_base += $quals{$_};
        }        
    }
    $Q20_rate = int($Q20_base/$total_read_bases * 10000)/100;
    $Q30_rate = int($Q30_base/$total_read_bases * 10000)/100;
#    $TrimSummary{'header'} = "Trimmed_Read_Number\tTrimmed_Bases\tTimmed_Avg_Read_Length\tTrimmed_N_num\tTrimmed_N_rate\tTrimmed_GC_number\tTrimmed_GC_content\tTrimmed_ATCG_number\tTrimmed_Q20_number\tTrimmed_Q20_rate\tTrimmed_Q30_number\tTrimmed_Q30_rate\n";
    my $summary = "$total_read_num\t$total_read_bases\t$avg_read_length\t$n_num\t$n_rate\t$gc_num\t$gc_content\t$total_atcg_num\t$Q20_base\t$Q20_rate\t$Q30_base\t$Q30_rate";    
	print "---------$cut_reads--\n";
    print "Quality Trim end at ", `date`;
    return ($summary,$cut_reads);
}
sub SeqStat  {
    my ($fq1, $fq2, $raw_dir, $cut_read, $sample) = @_;
    my @R1_files=split ",",$fq1;
    my @R2_files=split ",",$fq2;
	open OUT1, "|gzip -c > $raw_dir/$sample\_R1.fastq.gz";
	open OUT2, "|gzip -c > $raw_dir/$sample\_R2.fastq.gz";
    my %hash;
    my $total_read_num = 0;
    my $total_read_bases = 0;
    my $avg_read_length = 0;
    my $gc_num = 0;
    my $gc_content = 0;
    my $total_atcg_num = 0;
    my $n_num = 0;
    my $n_rate = 0;
    my $Q20_base = 0;
    my $Q20_rate = 0;
    my $Q30_base = 0;
    my $Q30_rate = 0;
    my %quals;
    my $notMatchCutLine=1;
	print "$cut_read\n";
    for (my $i = 0;$i<@R1_files;$i++){
        my $r1=$R1_files[$i];
        my $r2=$R2_files[$i];
        if($r1 =~ /\.gz/) {
            open(IN1, "gzip -dc $r1 |") || die "could not open $r1 \n";
        }
        else {
            open(IN1, $r1) || die "could not open $r1 \n";
        }
        if($r2 =~ /\.gz/) {    
            open(IN2, "gzip -dc $r2 |") || die "could not open $r2 \n";
        }   
        else { 
            open(IN2, $r2) || die "could not open $r2 \n";
        }
        while($notMatchCutLine)  {
            my $in1_name = <IN1>;
            my $in1_seq  = <IN1>;   
            my $in1_plus = <IN1>;
            my $in1_qual = <IN1>;
            my $in2_name = <IN2>;
            my $in2_seq  = <IN2>;   
            my $in2_plus = <IN2>;
            my $in2_qual = <IN2>;
            if(!defined($in1_name))  {
                last;
            }
            chomp($in1_name);
            chomp($in1_seq);
            chomp($in1_plus);
            chomp($in1_qual);
            chomp($in2_name);
            chomp($in2_seq);
            chomp($in2_plus);
            chomp($in2_qual);
			my $in1_name_sub=$in1_name;
			$in1_name_sub=~s/\/1$/ 1/;
            my $qual = $in1_qual . $in2_qual;
            my $seq = $in1_seq . $in2_seq;
            my @quals = split //, $qual;
            $total_read_num += 2;
            $total_read_bases += length($seq);
            $gc_num += ($seq =~  tr/cgCG/cgCG/);
            $total_atcg_num += ($seq=~ tr/atcgATCG/atcgATCG/);
            $n_num += ($seq=~ tr/nN/nN/);
            foreach my $q(@quals) {
                $quals{$q}++;
            }
            print OUT1 join("\n",$in1_name,$in1_seq,$in1_plus,$in1_qual),"\n";
            print OUT2 join("\n",$in2_name,$in2_seq,$in2_plus,$in2_qual),"\n";
			#print $in1_name."\n";
            $notMatchCutLine=0 if($in1_name_sub eq $cut_read);
        }
    }
	close OUT1;close OUT2;
#	`md5sum $raw_dir/$sample\_R1.fastq.gz > $raw_dir/$sample\_R1.fastq.gz.md5`;
#	`md5sum $raw_dir/$sample\_R2.fastq.gz > $raw_dir/$sample\_R2.fastq.gz.md5`;
	&cal_md5("$raw_dir/$sample\_R1.fastq.gz","$raw_dir/$sample\_R2.fastq.gz");

    $avg_read_length = int($total_read_bases/$total_read_num *100)/100;
    $n_rate = int($n_num/$total_read_bases*100000000)/1000000;
    $gc_content = int($gc_num/$total_read_bases*10000)/100;
    foreach (sort keys %quals) {
        if((ord($_) - $qformat) >= 20) {
            $Q20_base += $quals{$_};
        }
        if((ord($_) - $qformat) >= 30) {
            $Q30_base += $quals{$_};
        }
    }
    $Q20_rate = int($Q20_base/$total_read_bases * 10000)/100;
    $Q30_rate = int($Q30_base/$total_read_bases * 10000)/100;
#    $hash{'header'} = "Raw_Read_Number\tRaw_Bases\tRaw_Avg_Read_Length\tRaw_N_num\tRaw_N_rate\tRaw_GC_number\tRaw_GC_content\tRaw_ATCG_number\tRaw_Q20_number\tRaw_Q20_rate\tRaw_Q30_number\tRaw_Q30_rate";
    my $summary = "$total_read_num\t$total_read_bases\t$avg_read_length\t$n_num\t$n_rate\t$gc_num\t$gc_content\t$total_atcg_num\t$Q20_base\t$Q20_rate\t$Q30_base\t$Q30_rate";
    return ($summary);
}
sub SeqStat_OUTPUT  {
    my ($sample, $rawsummary, $trimsummary, $DestDir) = @_;
    my $output = $DestDir . "/" . $sample .".summary";
    open(OUT, ">$output") || die "could not open $output \n";
    my @rawsummary = split /\t/, $rawsummary;
    my @trimsummary = split /\t/, $trimsummary;
    my $useful_read_rate = int($trimsummary[0]/$rawsummary[0]*10000)/100;
    my $useful_base_rate = int($trimsummary[1]/$rawsummary[1]*10000)/100;
    print OUT "Sample\t";
    print OUT "Raw_Read_Number\tRaw_Bases\tRaw_Avg_Read_Length\tRaw_N_num\tRaw_N_rate\tRaw_GC_number\tRaw_GC_content\tRaw_ATCG_number\tRaw_Q20_number\tRaw_Q20_rate\tRaw_Q30_number\tRaw_Q30_rate\t";
    print OUT "Trimmed_Read_Number\tTrimmed_Bases\tTimmed_Avg_Read_Length\tTrimmed_N_num\tTrimmed_N_rate\tTrimmed_GC_number\tTrimmed_GC_content\tTrimmed_ATCG_number\tTrimmed_Q20_number\tTrimmed_Q20_rate\tTrimmed_Q30_number\tTrimmed_Q30_rate\tUseful_read\%\tUseful_bases\%\n";
    print OUT $sample, "\t", $rawsummary, "\t", $trimsummary, "\t", $useful_read_rate, "\t", $useful_base_rate, "\n";
}

sub cal_md5{

	my @files=@_;
	foreach my $file (@files) {
		my $name=basename($file);
		my $dir=dirname($file);
		print $dir,"\t",$name,"\n","cd $dir && md5sum $name >$name.md5\n";
		system("cd $dir && md5sum $name >$name.md5");
	}
}
