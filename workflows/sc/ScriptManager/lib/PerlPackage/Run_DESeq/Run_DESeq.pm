package PerlPackage::Run_DESeq::Run_DESeq;

use strict;
use warnings;
use Exporter;
use FindBin qw($Bin);
use File::Basename qw(basename);
use PerlPackage::Command_or_log::Command_or_log;

our @ISA = qw(Exporter);
our @EXPORT = qw(run_DESeq);
our @EXPORT_OK = qw(run_DESeq);
our $VERSION = 1.00;

sub run_DESeq{
	my ($read_count,$group,$out_dir,$contrast,$log)=@_;

	mkdir $out_dir."/Run" unless (-d $out_dir."/Run" );
        mkdir $out_dir."/DESeq" unless (-d $out_dir."/DESeq" );
	mkdir $out_dir."/LOG" unless (-d $out_dir."/LOG" );
	init_sh_dir($out_dir."/LOG");
	init_log($log);

	my @contrast;
	if($contrast){
		@contrast=&read_contrast($contrast);
	}else{
		@contrast=&make_contrast($group,"$out_dir/Run/default_contrast.txt");
		$contrast="$out_dir/Run/default_contrast.txt";
	}
	my $command="rm -rf $out_dir/Run/default && nohup run_DE_analysis.pl --matrix $read_count --method DESeq --min_rowSum_counts 1 --samples_file $group --output $out_dir/Run/default --contrasts $contrast > $out_dir/LOG/deseq.log && cp $out_dir/Run/default/*results $out_dir/DESeq";
        exec_command($command);

	#check all contrast result, uncompleted contrast use local fit-type
	my $prefix=basename($read_count);
        my @unfinish=grep { !-f "$out_dir/Run/default/$prefix.$_.DESeq.DE_results" } @contrast;
        if(@unfinish){
                WARN("Default parameter of DESeq failed for ".join(" ",@unfinish).", local fit-type will be tried.");

                open CON,">$out_dir/Run/local_contrast.txt";
                map {my $con =$_; $con=~ s/_vs_/\t/ ; print CON $con,"\n" } @unfinish;
                close CON;

                $command="rm -rf $out_dir/Run/local && nohup run_DE_analysis.pl --matrix $read_count --method DESeq --min_rowSum_counts 1 --samples_file $group --output $out_dir/Run/local --DESEQ_fitType local --contrasts $out_dir/Run/local_contrast.txt > $out_dir/LOG/deseq_local.log && cp $out_dir/Run/local/*results $out_dir/DESeq";
                exec_command($command);

		#check twice
		my @unfinish_local=grep { !-f "$out_dir/Run/local/$prefix.$_.DESeq.DE_results" } @unfinish;
                ERROR("DESeq analysis of ".join(" ",@unfinish_local)." was unfinished ,please try it by yourself!") if(@unfinish_local);
        }

        my @DE_result=map { "$out_dir/DESeq/$prefix.$_.DESeq.DE_results"} @contrast;
	return @DE_result;
}

sub read_contrast{
	my ($contrast)=@_;
	
        my @contrast;
        open CON,$contrast or die $!;
        @contrast=<CON>;
        chomp @contrast;
        @contrast =map {s/\t/_vs_/;$_ } @contrast;
        close CON;
	return @contrast;
}

sub make_contrast{
	my ($group,$contrast)=@_;

	my @contrast;
        open GROUP,$group or die $!;
        my @lines=<GROUP>;
        chomp @lines;
        my %count;
        my @group=grep { ++$count{ $_ } < 2 } map {(split /\t/)[0] } @lines;
        close GROUP;

        open CON,">$contrast";
        my $num=scalar @group;
        foreach my $i (1..(2**$num)){
        	my $tmp=$i;
                my @comb;
                foreach my $j (1..$num){
                	push @comb,$j-1 if($tmp & 1);
                        $tmp=$tmp >> 1;
                }
                if(scalar @comb==2){
                        push @contrast,join("_vs_",$group[$comb[0]],$group[$comb[1]]);
                        print CON join("\t",$group[$comb[0]],$group[$comb[1]])."\n";
                }
        }
	close CON;
	return @contrast;
}
