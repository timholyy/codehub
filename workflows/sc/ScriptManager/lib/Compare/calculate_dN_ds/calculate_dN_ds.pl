#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use Bio::SeqIO;
use Data::Dumper;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path getcwd);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();

my $orthomcl_path = $PATH_IN_ENV->{'orthomcl'};
my $muscle = $PATH_IN_ENV->{'muscle'};
my $yn00 = $PATH_IN_ENV->{'yn00'};

my ($in,$out_dir,$compare);
GetOptions(
        "help|?" =>\&USAGE,
	"i:s"=>\$in,
        "o:s"=>\$out_dir,
	"compare:s"=>\$compare,
);
&USAGE unless ($in && @ARGV);
$out_dir ||=".";
$out_dir=abs_path($out_dir);
mkdir $out_dir unless (-d $out_dir);
mkdir $out_dir."/tmp" unless (-d $out_dir."/tmp");
my $cur_dir=`pwd`;
chomp($cur_dir);

my %in_file;
map { $in_file{(split /:/,$_)[0]} = abs_path((split /:/,$_)[1]) } @ARGV;
my @species=map {(split /:/,$_)[0]} @ARGV;
chdir $out_dir;

#product compare pair
my @pairs;
if($compare){
        open COMPARE,$compare or die $!;
        while(<COMPARE>){
                chomp;
                my @c=split /\t/;
                push @pairs,join("_vs_",@c);
		mkdir $out_dir."/tmp/".join("_vs_",@c) unless (-d $out_dir."/tmp/".join("_vs_",@c));
        }
}else{
        my $num=scalar @species;
        foreach my $i (1..(2**$num)){
                my $tmp=$i;
                my @comb;
                foreach my $j (1..$num){
                        push @comb,$j-1 if($tmp & 1);
                        $tmp=$tmp >> 1;
                }
                if(scalar @comb==2){
			my $pair=join("_vs_",$species[$comb[0]],$species[$comb[1]]);
                        push @pairs,$pair;
			mkdir $out_dir."/tmp/".$pair unless (-d $out_dir."/tmp/".$pair);
                }
        }
}

#read DNA seq
my %seq;
foreach my $species (@species){
	die "ERROR: species name $species length is large than 9!\n" if (length($species)>9);
	`$orthomcl_path/orthomclAdjustFasta $species $in_file{$species} 1`;
	my $fa = Bio::SeqIO->new(-file => "$out_dir/$species.fasta", -format => "fasta");
	while(my $seq = $fa->next_seq) {
        	my $id = $seq->id;
		my ($s, $n) = split /\|/, $id;
        	$seq{$species}{$n} = $seq;
        }
}

#calculate dN/dS
open IN,$in or die $!;
my $head=<IN>;
chomp $head;
my (undef,@order)=split /\t/,$head;
open OUT,">$out_dir/orthogroups.dN_dS";
print OUT "Group\t".join("\t",@pairs),"\n";
my %positive;
while(<IN>){
	chomp;
	my ($group,@genes)=split /\t/;
	my %genes;
        map {$genes{$order[$_]}=$genes[$_]} (0..$#order);
	print OUT $group;
	foreach my $pair (@pairs){
		my ($species1,$species2)=split /_vs_/,$pair;
		if (grep {$genes{$_} eq "-"} ($species1,$species2)){
			print OUT "\t-";
			next;
		}
		mkdir "$out_dir/tmp/$pair/$group/" unless (-d "$out_dir/tmp/$pair/$group/" );
		my $outfa = Bio::SeqIO->new(-file => ">$out_dir/tmp/$pair/$group/ortholog.fa", -format => "fasta");
		map{ $outfa->write_seq($seq{$_}{$genes{$_}}) } ($species1,$species2);

		#multiple align
		`$muscle -in $out_dir/tmp/$pair/$group/ortholog.fa -out $out_dir/tmp/$pair/$group/ortholog.aln -quiet`;

		#create physout file for yn00
		&create_physout("$out_dir/tmp/$pair/$group/ortholog.aln","$out_dir/tmp/$pair/$group/ortholog.physout");

		#run yn00
        	`cp $Bin/yn00.ctl $out_dir/tmp/$pair/$group/`;
		chdir "$out_dir/tmp/$pair/$group/";
        	`$yn00 yn00.ctl`;
		my ($dN,$dS);
		if(open DN,"2YN.dN"){
			my @dn=<DN>;
			$dN=(split /\s+/,$dn[2])[1];
			$dN=~s/-// if $dN eq "-0.0000";
			close DN;
		}else{
			print "Warning: Cannot find $out_dir/tmp/$pair/$group/2YN.dN!\n";
		}
		if(open DS,"2YN.dS"){
                	my @ds=<DS>;
			$dS=(split /\s+/,$ds[2])[1];
			$dS=~s/-// if $dS eq "-0.0000";
                	close DS;
		}else{
			print "Warning: Cannot find $out_dir/tmp/$pair/$group/2YN.dS!\n";
		}
		
		if($dN && $dS){
			my $ratio;
			if($dS ==0 && $dN ==0){
				$ratio="-";
			}elsif($dS ==0 && $dN !=0){
				$ratio="Inf";
			}else{
				$ratio=sprintf("%.4f",$dN/$dS);
			}
			$positive{$pair} .=$genes{$species1}."\n" if (($dS==0 && $ratio eq "Inf") or ($dS !=0 &&  $ratio > 1));
                	print OUT "\t$ratio($dN/$dS)";
        	}else{
                	print "Warning: Cannot find dN/dS result for Group $group of $pair!\n";
                	print OUT "\t-";
        	}
	}
	print OUT "\n";
}
close IN;
close OUT;

foreach my $pair (@pairs){
	open LIST,">$out_dir/$pair.positive_gene";
	print LIST $positive{$pair};
	close LIST;
}
chdir $cur_dir;
`Rscript $Bin/dN_dS_distribution.r $out_dir/orthogroups.dN_dS $out_dir`;
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

##########################################
## sub 
##########################################

#create physout file for codeml:
# 1. replace stop codon with '---'; 
# 2. sequence length is a multiple of three
sub create_physout{
	my ($infile,$outfile)=@_;
	my %fasta;
	my $file = Bio::SeqIO->new(-file => "$infile", -format => "fasta");
        while(my $seq = $file->next_seq()) {
                my $id = $seq->id;
                my $seqstr = $seq->seq;
                my ($s, $n) = split /\|/, $id;
                $fasta{$s} = $seqstr;
        }

	#sequence length is a multiple of three
	my @length=map {length($fasta{$_})} keys %fasta;
	my $l=(sort @length)[0] - (sort @length)[0] % 3;
	map { $fasta{$_}=substr($fasta{$_},0,$l) } keys %fasta; 

	#replace stop codon
	for (my $i =0; $i < $l; $i +=3 ){
		foreach my $ID (keys %fasta){
	        	my $codon = substr($fasta{$ID}, $i, 3 );
			substr($fasta{$ID}, $i, 3, '---' ) if ($codon =~ m/TAG|TGA|TAA/i);
	        }
	}

	#print physout format
	open PHY,">$outfile";
	print PHY scalar(keys %fasta)." ".$l."\n";
	foreach my $ID (keys %fasta){
		if (length($ID)<=9){
			print PHY sprintf("%-10s",$ID)." ";
		}else{
			die "ERROR: species name $ID length is large than 9!\n";
		}
		print PHY $fasta{$ID}."\n";
	}
	close PHY;
}

sub USAGE{
        my $usage=<<"USAGE";
Usage:perl $0 -i one2one_orthogroups.txt TaxonA:cdsA.fa TaxonB:cdsB.fa [-o outputdir]
Description:calculate dN/dS of each pair of ortholog 
Options:
        -i <file>	ortholog group file of all species, forecd
        -o <dir>	output directory,optional,default "."
	-compare <file>	specify species pairs to compare, two species name separated by tab each line
        -h|help help

USAGE
        print$usage;
        exit;
}
