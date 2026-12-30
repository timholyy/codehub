#!/usr/bin/perl -w
use strict;
use FindBin;

#输入文件1： motif_detail_S.txt；输入文件2：motif_fold_S.txt；输入3：输入/输出路径
my $in = shift @ARGV;
my $fold = shift @ARGV;
my $filepath = shift @ARGV;

open my $fh, $in or die "Cannot open $in\n";
my ($name,$seq,%hash);
while (<$fh>) {
	chomp;
	if ($_ =~ /[A-Z]/) {
		if ($_ =~ /\.+/) {
		$name = $_;
	}else{
		$hash{$name}++; 
	}
	}
}
close $fh;

my @array = split /\./, $in;
my $out = $array[0]."_count.txt";
open my $fh_out, ">$out" or die "Cannot write to $out\n";
map{
	print $fh_out "$_\t$hash{$_}\n";
}keys %hash;

my $cmd = "Rscript $FindBin::RealBin/motif_graph.R $filepath $out $fold";
&process_cmd($cmd);

sub process_cmd {
    my ($cmd) = @_;

    unless ($cmd) {
        die "Error, no cmd specified";
    }
    
    print STDERR "CMD: $cmd\n";
    
    my $ret = system($cmd);
    
    if ($ret) {
        die "Error, cmd: $cmd died with ret: $ret";
    }
    
    return;

}