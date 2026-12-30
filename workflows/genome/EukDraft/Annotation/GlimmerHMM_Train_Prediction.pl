#!perl -w
use strict;
use Bio::SeqIO;
if(@ARGV != 4) {
    print "perl GlimmerHMM_Train_Prediction.pl  Genome  Gene_List Augustus_Gff3  Output \n";
    exit;
}
my ($genome, $genelist, $augustus_gff3, $output) = @ARGV;
my $screened_gff3 = GFF3_Screen($genelist, $augustus_gff3);
my $glimmerHMM_gff3 = Augustus2GlimmerHMM($screened_gff3);
my $size=`ls -lh $glimmerHMM_gff3`;
my $train = GlimmerHMM_Train($glimmerHMM_gff3, $genome);
GlimmerHMM_Prediction($train, $genome, $output);
sub GlimmerHMM_Prediction {
    my ($train, $genome, $output) = @_;
    my $cpu = 25;
    my $sleep = 5;
    my $in = Bio::SeqIO->new(-file => "$genome", -format => "fasta");
    my @files;
    my $cmd = $output . ".sh";
    while(my $seq = $in->next_seq()) {
        my $id = $seq->id;
        my $out = Bio::SeqIO->new(-file => ">$id", -format => "fasta");
        $out->write_seq($seq);
        push @files, $id;
    }
    my $num = 0;
    my @gff;
    open(OUT, ">$cmd") || die $!;
    foreach (@files) {
        $num++;
        my $out = $_ . ".gff3";
        push @gff, $out;
        if($num % $cpu == 0) {
            print OUT "/PERSONALBIO/work/genome/g00/software/biosoftware/glimmer/GlimmerHMM/bin/glimmerhmm_linux_x86_64 $_ $train -f -g > $out \n";
        }
        else {
            print OUT "/PERSONALBIO/work/genome/g00/software/biosoftware/glimmer/GlimmerHMM/bin/glimmerhmm_linux_x86_64 $_ $train -f -g > $out \n";
        }
    }
    close OUT;
    system("sh $cmd");
    for(my $i = 0; $i < @gff; $i++) {
        if(!(-s $gff[$i])) {
            sleep 20;
            $i--;
        }
    }
    #system("cat @gff > $output");
    system("cat  $gff[0] > $output");
    foreach my $x (1..$#gff){
        system("cat  $gff[$x] >> $output");
    }
}
sub GlimmerHMM_Train {
    my ($ann, $dna) = @_;
    my $train = "Train";
    my $in = Bio::SeqIO->new(-file => $dna, -format => "fasta");
    my $sorted = $dna . ".sorted";
    my $out = Bio::SeqIO->new(-file => ">$sorted", -format => "fasta");
    my %seqs;
    while(my $seq = $in->next_seq) {
        $seqs{$seq->id} = $seq;
    }
    open(IN, $ann) || die $!;
    my %hash;
    while(<IN>) {
        chomp;
        next if(/^$/);
        my @temp = split /\t+/;
        if(!(exists $hash{$temp[0]}) && (exists $seqs{$temp[0]})) {
            $out->write_seq($seqs{$temp[0]});
            $hash{$temp[0]} = '';
        }
    }
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/glimmer/GlimmerHMM/train/trainGlimmerHMM $sorted $ann -d $train -v 500");
    return ($train);
}
sub Augustus2GlimmerHMM {
    my ($input) = @_;
    my $output = $input . "_glimmerHMM.gff3";
    open(IN, $input) || die $!;
    open(OUT, ">$output") || die $!;
    my %genes;
    while(<IN>) {
        chomp;
        my @temp = split /\t/;
        my %hash;
        my @eight = split /\;/, $temp[8];
        foreach my $e(@eight) {
            my ($k, $v) = split /\=/, $e;
            $hash{$k} = $v;
        }
        my $tid = $hash{'Parent'};
        my $seqid = $temp[0];
        my $start;
        my $end;
        if($temp[2] eq 'CDS' || $temp[2] eq 'start_codon' || $temp[2] eq 'stop_codon') {
            if($temp[6] eq '+') {
                $start = $temp[3];
                $end = $temp[4];
            }
            else {
                $start = $temp[4];
                $end = $temp[3];
            }
            if(defined($genes{$seqid}->{$tid}->{'start_codon'}) && !defined($genes{$seqid}->{$tid}->{'end_codon'})) {
                if($temp[2] eq 'CDS') {
                    if(defined($genes{$seqid}->{$tid}->{'CDS'})) {
                        $genes{$seqid}->{$tid}->{'CDS'} = $genes{$seqid}->{$tid}->{'CDS'} . "\;" . $start . "\:" . $end;
                    }
                    else {
                        $genes{$seqid}->{$tid}->{'CDS'} =  $start . "\:" . $end;
                    }
                }
                elsif($temp[2] eq 'stop_codon') {
                    my @seqs = split /\;/, $genes{$seqid}->{$tid}->{'CDS'};
                    my $last = pop @seqs;
                    my ($st_cod, $e_cod) = split /\:/, $last;
                    $e_cod = $end;
                    $last = $st_cod . ":" . $e_cod;
                    push @seqs, $last;
                    foreach (@seqs) {
                        my ($start, $end) = split /\:/, $_;
                        print OUT $seqid, "\t", $start, "\t", $end, "\n";
                    }  
                    print OUT "\n";
                }  
            }
            elsif(!defined($genes{$seqid}->{$tid}->{'start_codon'}) && defined($genes{$seqid}->{$tid}->{'end_codon'})) {
                if($temp[2] eq 'CDS') {
                    if(defined($genes{$seqid}->{$tid}->{'CDS'})) {
                        $genes{$seqid}->{$tid}->{'CDS'} = $start . "\:" . $end . "\;" . $genes{$seqid}->{$tid}->{'CDS'};
                    }
                    else {
                        my ($st_cod, $e_cod) = split /\:/, $genes{$seqid}->{$tid}->{'end_codon'};
                        $genes{$seqid}->{$tid}->{'CDS'} =  $start . "\:" . $e_cod;                    
                    }
                }
                elsif($temp[2] eq 'start_codon') {
                    my @seqs = split /\;/, $genes{$seqid}->{$tid}->{'CDS'};
                    foreach (@seqs) {
                        my ($start, $end) = split /\:/, $_;
                        print OUT $seqid, "\t", $start, "\t", $end, "\n";          
                    }
                    print OUT "\n";                
                }            
            }
            elsif(!defined($genes{$seqid}->{$tid}->{'start_codon'}) && !defined($genes{$seqid}->{$tid}->{'end_codon'})) {
                if($temp[2] eq 'start_codon') {
                    $genes{$seqid}->{$tid}->{'start_codon'} = $start . "\:" . $end;
                }
                else {
                    $genes{$seqid}->{$tid}->{'end_codon'} = $start . "\:" . $end;
                }
            }
        }
    }
    return $output;
}
sub GFF3_Screen {
    my ($list, $gff3) = @_;
    my $output = $list . ".gff3";
    open(IN, $list) || die $!;
    open(OUT, ">$output") || die $!;
    my %lists;
    while(<IN>) {
        chomp;
        my @temp = split /\s+/;
        $lists{$temp[0]} = '';
        my $t_id = $temp[0] . ".t1";
        $lists{$t_id} = '';
    }
    close IN;
    open(IN, $gff3) || die $!;
    while(<IN>) {
        chomp;
        next if(/^Query_name/);
        my %hash;
        my @temp = split /\t/;
        my @tmp = split /\;/, $temp[8];
        foreach (@tmp) {
            my ($k, $v) = split /\=/;
            $hash{$k} = $v;
        }
        my $id;
        if($temp[2] eq 'gene') {
            $id = $hash{'ID'};
        }
        elsif($temp[2] eq 'start_codon') {
            $id = $hash{'Parent'};
        }
        elsif($temp[2] eq 'stop_codon') {
            $id = $hash{'Parent'};
        }
        elsif($temp[2] eq 'CDS') {
            $id = $hash{'Parent'};
        }
        elsif($temp[2] eq 'transcript') {
            $id = $hash{'Parent'};
        }
        else {
            next;
        }
        if(exists $lists{$id}) {
            print OUT $_, "\n";
        }
    }
    close IN;
    close OUT;
    return ($output);
}
