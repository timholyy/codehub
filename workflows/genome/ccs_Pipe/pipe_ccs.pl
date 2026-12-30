#!/usr/bin/perl -w
#use strict;
use Getopt::Long;

my ($subread,$subreadpbi,$samplename,$chunk,$boll,%switch)= &parse_Params();
my $script_dir="/PERSONALBIO/work/genome/g00/Pipeline/ccs_Pipe";
open(OUT,">log_ccs");

#prepare 
my $cmd_mkdir="mkdir -p 1_RawData 2_HiFiRead  PBS_log";
system("$cmd_mkdir");
&LOG(OUT,$cmd_mkdir);

if(1){
	my $cmd_ln1="ln -sf ${subread} 1_RawData/${samplename}.subreads.bam";
	my $cmd_ln2="ln -sf ${subreadpbi} 1_RawData/${samplename}.subreads.bam.pbi";
	system("$cmd_ln1");
	system("$cmd_ln2");
	&LOG(OUT,$cmd_ln1);
	&LOG(OUT,$cmd_ln2);
}

#RawStst
if ($switch{"rawstat"} eq "T") {
	my $cmd_rawstat="echo -e  \'\#\!/bin/bash\\ncd  1_RawData\;sh ${script_dir}/bamStat.sh ${samplename}.subreads.bam ${samplename} subreads && touch rawstat.Done\' |sbatch -o \$(pwd)/PBS_log/rawstat-${samplename}.%j.o  -e \$(pwd)/PBS_log/rawstat-${samplename}.%j.e  -n 1 -c 8  -p Batch2";
	system("$cmd_rawstat");
	&LOG(OUT,$cmd_rawstat);
	my $cmd_md5="echo -e \'\#\!/bin/bash\\ncd  1_RawData\; md5sum ${samplename}.subreads.bam >${samplename}.subreads.bam.md5 && touch RawbamMD5.Done\' |sbatch -o \$(pwd)/PBS_log/md5-${samplename}.%j.o  -e \$(pwd)/PBS_log/md5-${samplename}.%j.e  -n 1 -c 1  -p Batch2";
	system("$cmd_md5");
	&LOG(OUT,$cmd_md5);
}

#CCS
if ($switch{"ccs"} eq "T") {
	foreach my $x (1..${chunk}){
		my $cmd_ccs="echo -e \'\#\!/bin/bash\\ncd 2_HiFiRead\;sh ${script_dir}/ccs.sh ${subread} ${x} ${chunk} && touch movie.ccs.${x}.Done\' |sbatch -o \$(pwd)/PBS_log/md5-${samplename}.%j.o  -e \$(pwd)/PBS_log/md5-${samplename}.%j.e  -n 1 -c 1  -p Batch2";
		system("$cmd_ccs");
		&LOG(OUT,$cmd_ccs);
	}
}

#merge
my @file_ccs;
my @file_chunk;
foreach my $x (1..$chunk){
	my $y1="2_HiFiRead/movie.ccs.${x}.Done";
	my $y2="movie.ccs.${x}.bam";
	push(@file_ccs,$y1);
	push(@file_chunk,$y2);
}

my $str_chunk=join(" ",@file_chunk);
if ($switch{"mergebam"} eq "T") {
	&wait_arr(\@file_ccs,30);
	my $cmd_mergebam="echo -e \'\#\!/bin/bash\\ncd  2_HiFiRead\; samtools merge -@ 8  ${samplename}.ccs.bam $str_chunk  && touch MergeBam.Done\' |sbatch -o \$(pwd)/PBS_log/mergeBam-${samplename}.%j.o  -e \$(pwd)/PBS_log/mergeBam-${samplename}.%j.e  -n 1 -c 8  -p Batch2";
	system("$cmd_mergebam");
	&LOG(OUT,$cmd_mergebam);
}

#ccsStat
if ($switch{"ccsstat"} eq "T") {
	&wait_f("2_HiFiRead/MergeBam.Done",30);
	my $cmd_ccsstat="echo -e \'\#\!/bin/bash\\ncd  2_HiFiRead\; sh ${script_dir}/bamStat.sh ${samplename}.ccs.bam ${samplename} ccs && touch ccsStat.Done\' |sbatch -o \$(pwd)/PBS_log/ccsStat-${samplename}.%j.o  -e \$(pwd)/PBS_log/ccsStat-${samplename}.%j.e  -n 1 -c 8  -p Batch2";
	system("$cmd_ccsstat");
	&LOG(OUT,$cmd_ccsstat);
}


close(OUT);
###########################SUB####################################
sub parse_Params {
	my($subread,$subreadpbi,$samplename,$chunk,$boll,%hash);
	GetOptions(
		"i=s"=>\$subread,
		"n=s"=>\$samplename,
		"c=s"=>\$chunk,
		"s=s"=>\$boll,
		);
	my $usage=<<"USAGE";
Usage:
	perl pipe_ccs.pl -i 1_RawData/m64154_211019_033643.subreads.bam  -n  XXX -c 20 -s TTTT

	-i    <subread file>    subread file  bam format 
	-n    <samplename>      samplename
	-c    <chunk>           <optional> chunk number,default 20  divide into 20 ccs subprecess
	-s    <string>          <optional> default:TTTT rawstat->ccs->mergebam->ccsstat
USAGE
	unless ( $subread && -f $subread && $samplename){
		print $usage;
		exit;
	}
	unless (-f "${subread}.pbi"){
		print "[Error]:${subread}.pbi does not exits!\n\n";
		print $usage;
		exit;
	}
	$subreadpbi="${subread}.pbi";
	$subread=get_realpath($subread);
	$subreadpbi=get_realpath($subreadpbi);
	$chunk||=20;
	$boll||="TTTT";
	my $len=length($boll);
	if ($len != 4) {
		print $usage;
		print "illegal -s :must be like TTTT";
		exit;
	}
	my @a=split("",$boll);
	my @b=("rawstat","ccs",,"mergebam","ccsstat");
	foreach my $x (0..$#b) {
		$hash{$b[$x]}=$a[$x];
		print "$b[$x]->$a[$x]\n";
	}
	return($subread,$subreadpbi,$samplename,$chunk,$boll,%hash);
}

sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}

sub LOG {
	my $OUT=$_[0];
	my $info=$_[1];
	my $nowtime=&GetTime();
	print $OUT "[$nowtime]\t$info\n";
}

sub wait_arr {
	my $file=$_[0];
	my $time=$_[1];
	$time||=60;
	my $count=-1;
	while( $count != $#$file ){
		$count=-1;
		foreach $x (@$file){
			if(-e $x){
				$count++;
			}
		}
		sleep ($time);
	}
}

sub wait_f {
	my $file=$_[0];
	my $time=$_[1];
	$time||=60;
	$file=get_realpath($file);
	while( ! -e $file){
		sleep ($time);
	}
}


sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d:%02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
sub sbatch_cmd {
        my $cmd=shift;
	my $name=shift;
	my $queue=shift;
	my $n=shift;
	my $c=shift;
	my $src="echo -e '\#\!/bin/bash\\n $cmd'|sbatch -o \$(pwd)/PBS_log/${name}.%j.o  -e \$(pwd)/PBS_log/${name}.%j.e  -n $n -c $c  -p $queue";
        return $src;
}

