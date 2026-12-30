#!perl -w
use strict;
use Bio::SeqIO;
if(@ARGV != 4) {
    print "perl SNAP_Train.pl  Genome  Gene_List  Augustus_Gff3  Output \n";
    exit;
}
my ($genome, $genelist, $augustus_gff3, $output) = @ARGV;
my $screened_gff3 = GFF3_Screen($genelist, $augustus_gff3);
my $SNAP_gff3 = Augustus2SNAP($screened_gff3);
my $size=`ls -lh $SNAP_gff3`;
my %SNAP_train = SNAP_Screen($SNAP_gff3, $genome);
SNAP_Train_Prediction($output, $genome, %SNAP_train);
sub SNAP_Train_Prediction {
    my ($output, $genome, %SNAP_train) = @_;
    my $output_hmm = $output . ".hmm";
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/fathom $SNAP_train{'ann'} $SNAP_train{'dna'} -categorize 1000");
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/fathom uni.ann uni.dna -export 1000 -plus");
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/forge export.ann export.dna");
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/hmm-assembler.pl $SNAP_train{'dna'} . > $output_hmm");
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/snap $output_hmm $genome >$output");
    my $gff = $output . ".gff3";
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/zff2gff3.pl $output > $gff");
}
sub SNAP_Screen {
    my ($ann, $dna) = @_;
    my %result;
    my $in = Bio::SeqIO->new(-file => $dna, -format => "fasta");
    my $sorted = $dna . ".sorted";
    $result{'dna'} = $sorted;
    my $out = Bio::SeqIO->new(-file => ">$sorted", -format => "fasta");
    my %seqs;
    while(my $seq = $in->next_seq) {
        $seqs{$seq->id} = $seq;
    }
    open(IN, $ann) || die $!;
    while(<IN>) {
        chomp;
        if(/^>/) {
            my $seq = $_;
            $seq =~ s/^>//;
            $out->write_seq($seqs{$seq}) if exists $seqs{$seq};
        }
    }
    my $ann_list = $ann . ".list";
    system("/PERSONALBIO/work/genome/g00/software/biosoftware/SNAP/SNAP/fathom $ann $sorted -validate | grep 'OK' | awk '{print \$2}' > $ann_list");
    open(IN, $ann_list) || die $!;
    my %list;
    while(<IN>) {
        chomp;
        $list{$_}  = '';
    }
    close IN;
    open(IN, $ann) || die $!;
    my $ann_snap = $ann . ".gff3";
    open(OUT, ">$ann_snap") || die $!;
    while(<IN>) {
        chomp;
        if(/^\>/) {
            print OUT $_, "\n";
        }
        else {
            my @temp = split /\s+/;
            if(exists $list{$temp[3]}) {
                print OUT $_, "\n";
            }
        }
    }
    close IN;
    close OUT;
    $result{'ann'} = $ann_snap;
    return(%result);
}
sub Augustus2SNAP {
    my ($input) = @_;
    my $output = $input . ".SNAP.gff3";
    open(IN, $input) || die $!;
    open(OUT, ">$output") || die $!;
    my %seqs_id;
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
        if(!(exists $seqs_id{$temp[0]})) {
            print OUT "\>$temp[0]\n";
            $seqs_id{$temp[0]} = '';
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
                    $last = $st_cod . ":" . $end;
                    push @seqs, $last;
                    my $cds = join "\;", @seqs;
                    if(@seqs >= 2) {
                        my $first = shift @seqs;
                        $first =~ s/\:/ /; 
                        my $last = pop @seqs;
                        $last =~ s/\:/ /;
                        print OUT "Einit $first $tid\n";
                        if(@seqs!=0) {
                            foreach my $ex (@seqs) {
                                $ex =~ s/\:/ /;
                                print OUT "Exon $ex $tid\n";
                            }
                        }
                        print OUT "Eterm $last $tid\n";
                    }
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
                    if(@seqs >= 2) {
                        my $first = shift @seqs;
                        $first =~ s/\:/ /;
                        my $last = pop @seqs;
                        $last =~ s/\:/ /;
                        print OUT "Einit $first $tid\n";
                        if(@seqs!=0) {
                            foreach my $ex (@seqs) {
                                $ex =~ s/\:/ /;
                                print OUT "Exon $ex $tid\n";
                            }
                        }
                        print OUT "Eterm $last $tid\n";
                    }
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
        next if(/^#/);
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
