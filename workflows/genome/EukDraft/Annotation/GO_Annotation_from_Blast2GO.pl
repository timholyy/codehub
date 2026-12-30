#!perl -w
use strict;
if(@ARGV != 2)  {
    print "perl GO_Annotation_from_Blast2GO.pl Input Prefix \n";
    exit;
}
print "GO annotation from blast2go Version 1.0\n";
print "GO annotation from blast2go started at ", `date`;
my ($input, $prefix) = @ARGV;
my %go_annotation = GO_annot($input);
my $go_slim = $go_annotation{'GO_slim'};
delete $go_annotation{'GO_slim'};
my $go_slim_tmp = MaptoSlim($go_slim);
my @go_stat = gostat($go_slim_tmp);
$go_annotation{'go_stat'} = \@go_stat;
OUTPUT($prefix, %go_annotation);
print "GO annotation from blast2go ended at ", `date`;
sub GO_annot {
    my ($go_input) = @_; 
    open(GOIN, $go_input) || die "$go_input";
    my $GO_slim = $go_input . ".goslim.GAF";
    my %ec_annotation;
    my %go_annotation;
    while(<GOIN>)  {
        chomp;
        if(/EC:/)  {
            my ($gene_id, $ec_id) = split /\t+/;
            if(exists $ec_annotation{$gene_id})  {
                $ec_annotation{$gene_id} = $ec_annotation{$gene_id} . ";" . $ec_id;
            }
            else  {
                $ec_annotation{$gene_id} = $ec_id;
            }
            next;
        }
        my ($gene_id, $go_id) = split /\t+/;
        if(exists $go_annotation{$gene_id})  {
            if(!($go_annotation{$gene_id}->{'go_id'} =~ /$go_id/i))   {
                $go_annotation{$gene_id}->{'go_id'} =  $go_annotation{$gene_id}->{'go_id'} . ";" . $go_id;
            }
        }
        else  {
            $go_annotation{$gene_id}->{'go_id'} = $go_id;
        }
    }
    close GOIN;
    open(OUT1, ">$GO_slim") || die $!;
    foreach (sort keys %go_annotation)  {
        my @temp = split /;/, $go_annotation{$_}->{'go_id'};
        foreach my $go_id(@temp)  {
            print OUT1 "Ensembl\t$_\t$_\t\t$go_id\t\t\t\t\t\t\t\t\t\t\t\t\n";
        }
    }
    close OUT1;
	my %GO_annotation;
	$GO_annotation{'ec_num'} = \%ec_annotation;
	$GO_annotation{'GO_slim'} = $GO_slim;
	$GO_annotation{'go_annotation'} = \%go_annotation;
    return %GO_annotation;
}
sub MaptoSlim  {
	print "Map2Slim started at ", `date`;
    my ($input) = @_;
    my $go_slim_tmp = $input . ".go_slim.tmp";
    system("/PERSONALBIO/work/genome/g00/software/local/bin/map2slim -t -c /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/GO_Anotation/goslim_generic.obo /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Annotation/GO_Anotation/gene_ontology_ext.obo $input > $go_slim_tmp");
    print "Map2Slim ended at ", `date`;
    return($go_slim_tmp);
}
sub gostat  {
    print "GO statistics started at ", `date`;
    my ($input) = @_;
	my @go_stat;
    open(IN, $input) || die $!;
    while(<IN>)  {
        chomp;
        if(tr/\(/\(/ == 1)  {
            if(/^\s(GO:\d+)\s([^\t]+)\s\(.*\)\t+(\d+)\t+(\d+)\t+([^\t]+)/)  {
                push @go_stat, "$1\t$2\t$3\t$5";
            }
            if(/^\s\s(GO:\d+)\s([^\t]+)\s\(.*\)\t+(\d+)\t+(\d+)\t+([^\t]+)/)  { 
                push @go_stat, "$1\t$2\t$4\t$5";
            }
        }
        if(tr/\(/\(/ == 3)  {
            if(/^\s(GO:\d+)\s([^\t]+\s\(.*\).*?)\s\(.*\)\t+(\d+)\t+(\d+)\t+([^\t]+)/)  {
                push @go_stat, "$1\t$2\t$3\t$5";
            }
            if(/^\s\s(GO:\d+)\s([^\t]+\s\(.*\).*?)\s\(.*\)\t+(\d+)\t+(\d+)\t+([^\t]+)/)  { 
                push @go_stat, "$1\t$2\t$4\t$5";
            }
        }
    }
    print "GO statistics ended at ", `date`;
	return @go_stat;
}
sub OUTPUT  {
    print "OUTPUT started at ", `date`;
    my ($prefix, %GO_annotation) = @_;
	my $go_annotation = $GO_annotation{'go_annotation'};
	my $ec_annotation = $GO_annotation{'ec_num'};
	my $go_stat = $GO_annotation{'go_stat'};
	my $go_annotation_out = $prefix . ".go_annotation";
	my $ec_annotation_out = $prefix . ".ec_num";
	my $go_summary = $prefix . ".go_summary";
	open(OUT1, ">$go_summary") || die "could not open $go_summary \n";
	print OUT1 "GO Slim\tGO Slim Name\tGene Number\tClass\n";
	open(OUT2, ">$ec_annotation_out") || die "could not open $ec_annotation_out \n";
	print OUT2 "Gene ID\tEC number\n";
	open(OUT3, ">$go_annotation_out") || die "could not open $go_annotation_out \n";
	print OUT3 "Gene ID\tGO ID\n";
	foreach (@$go_stat)  {
	    print OUT1 $_, "\n";
	}
	close OUT1;
	foreach (sort keys %$go_annotation)  {
	    print OUT3 $_, "\t", $$go_annotation{$_}->{'go_id'}, "\n";
	}
	close OUT3;
	foreach (sort keys %$ec_annotation)  {
	    print OUT2 $_, "\t", $$ec_annotation{$_}, "\n";
	}
	close OUT2;
	print "OUTPUT ended at ", `date`;
}
