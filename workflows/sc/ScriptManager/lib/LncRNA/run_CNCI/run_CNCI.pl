#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use FindBin qw($Bin $Script);
use Cwd qw(abs_path);
my $BEGIN_TIME=time();

my ($in,$out_dir,$species);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out_dir,
        "i:s"=>\$in,
        "s:s"=>\$species,
);
&USAGE unless ($in && $out_dir);
$out_dir=abs_path($out_dir);

mkdir $out_dir unless(-d $out_dir);
mkdir $out_dir."/split" unless (-d $out_dir."/split");

#split fasta into separated files
#my @split_file;
#local $/=">";
#open IN,$in or die $!;
#while(<IN>){
#	chomp;
#	s/>//g;
#	next if /^$/;
#	my ($id,@seq)=split /\n/;
#	$id=~s/\s.*//g;
#	push @split_file,$out_dir."/split/".$id;
#	my $seq=join("",@seq);
#	my $i=0;
#	open R, ">"."$out_dir/split/$id".".txt";
#        print R ">".$id."\n";
#        while($i<length($seq)){
#                my $seq=substr($seq,$i,50);
#                $i=$i+50;
#                print R "$seq\n";
#        }
#        close R;
#}
#close IN;
#local $/="\n";

open SH,">$out_dir/CNCI.sh";
#foreach my $file (@split_file){
if  ($species eq "plant"){
	print SH "python $Bin/CNCI_package/CNCI.py -f $in -o $out_dir/split/all.result -p 24 -m pl \n";}
else{
	print SH "python $Bin/CNCI_package/CNCI.py -f $in -o $out_dir/split/all.result -p 8 \n";}

#}
close SH;

`cp -r $Bin/CNCI_package $out_dir`;
my $cur_dir=`pwd`;
chomp($cur_dir);
chdir $out_dir;
`sh CNCI.sh`;
chdir $cur_dir;
`cat $out_dir/split/*result/CNCI.index |grep -v 'Transcript ID' > $out_dir/CNCI.txt`;

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

##########################################
## sub USAGE
##########################################
sub USAGE{
        my $usage=<<"USAGE";
Description:Use CNCI to predict coding potential of fasta sequence
Usage:perl $0 -i potential_lncRNA.fasta [-o outdir]
Options:
        -i <file>       a fasta file of potential lncRNA, forecd
        -o <dir>        outdir, optional, default "./"
        -h|help help
USAGE
        print$usage;
        exit;
}
