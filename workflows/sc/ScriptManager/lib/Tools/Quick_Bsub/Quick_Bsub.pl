#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

use ScriptManager;
#use lib dirname(__FILE__);
#use Quick_Bsub;
use Tools::Quick_Bsub::Quick_Bsub;



my $BEGIN_TIME=time();
my $version="1.0.0";

my ($fIn, $dOut, $cpu, $node, $name, $queue, $memory,$sleep_time) = Command_option();

if (defined $sleep_time) {
	$Tools::Quick_Bsub::Quick_Bsub::bsub_sleep_time = $sleep_time;
}

# use quick_bsub method of Quick_Bsub.pm
quick_bsub(
	in => $fIn,
	outdir => $dOut,
	cpu => $cpu, 
	node => $node, 
	name => $name, 
	queue => $queue, 
	memory => $memory
);

print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";

#######################################################################################
=head2  Command_option
 Title   : Command_option
 Usage   : my ($fIn,$fOut,$cpu,$node,$name,$queue) = &Command_option();
 Function: Get options from command line,return the input file and directory for output
 Return  : information for qsub
 Args    : Null
=cut
sub Command_option{
	my ($fIn, $dOut, $cpu, $node, $name, $queue, $clust, $memory,$sleep_time);

	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2015.08.07
       Usage:
		Options:
		-i <file>	input file,xxx format,forced
		-o <file>	output file,optional
		-p <int>	threads used in qsub 
		-node <string>	qsub used node or number of node
		-name <string>	bsub jobid
		-q <string>	bsub queue
		-m <string>	bsub memory limit
		-h		help
USAGE

	GetOptions(
		"help|?" =>\&USAGE,
		"o:s"=>\$dOut,
		"i:s"=>\$fIn,
		"p:s"=>\$cpu,
		"node:s"=>\$node,
		"name:s"=>\$name,
		"q:s"=>\$queue,
		"m:s"=>\$memory,
		"s:s"=>\$sleep_time,
#		"list:s"=>\$clust,
	) or &USAGE;

	unless ( $fIn || defined $clust ){
		print $usage;
		exit;
	}

	if(defined $clust){
		&running_job() ;
		exit;
	}

	return ($fIn, $dOut, $cpu, $node, $name, $queue, $memory,$sleep_time);
}


