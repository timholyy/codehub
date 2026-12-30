#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename;

my ($in,$out);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$out,
        "i:s"=>\$in,
);
&USAGE unless ($in && $out);

open IN,$in or die $!;
open OUT,">$out";
my %gtf;
my $last_id;
while(<IN>){
        chomp;
        my @c=split /\t/;
        my ($id)=$_=~ /gene_id \"(\S+)\"/;
        my ($name)=$_=~ /gene_name \"(\S+)\"/;
        if($last_id && $id ne $last_id){
                print OUT join("\t",$gtf{"chr"},"perl","gene",$gtf{"start"},$gtf{"end"},".",$gtf{"strand"},".","gene_id \"$last_id\"; gene_name \"$gtf{'name'}\";")."\n".$gtf{"line"};
                $gtf{"line"}='';
                $gtf{"start"}=undef;
                $gtf{"end"}=undef;
        }
        $gtf{"chr"}=$c[0];
        $gtf{"start"}=$c[3] if !$gtf{"start"} or $gtf{"start"} > $c[3];
        $gtf{"end"}=$c[4] if !$gtf{"end"} or $gtf{"end"} < $c[4];
        $gtf{"strand"}=$c[6];
        $gtf{"name"}=$name;
        $gtf{"line"}.=$_."\n";
        $last_id=$id;
}
print OUT join("\t",$gtf{"chr"},"perl","gene",$gtf{"start"},$gtf{"end"},".",$gtf{"strand"},".","gene_id \"$last_id\"; gene_name \"$gtf{'name'}\";")."\n".$gtf{"line"};

sub USAGE {
        my $usage=<<"USAGE";
usage:perl $0 -i in.gtf -o out.gtf
Description:add gene type according other type to a gtf
Options:
        -o <dir>        out file,forced
        -i <file>       gtf file,forced
        -h|help help
USAGE
        print $usage;
        exit;
}
