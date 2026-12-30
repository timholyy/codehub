#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
my ($fIn,$fOut,$cpu,$node,$name,$queue)=&Command_option();
my $host=`hostname`;
chomp $host;
my $wd=`pwd`;
chomp $wd;
#if ($host ne "mgmt" && $host ne "node6") {
#	`ssh node6 \"cd $wd &&perl $0 -o $fOut -i $fIn -p $cpu -node $node -name $name -q $queue &\"`;
#	exit;
#}
my $getime=&GetTime();
$fOut.="/$name\_$getime";
mkdir $fOut unless(-d $fOut);
#######################################################################################
my %pbs=&creat_pbs($fIn,$fOut,$cpu,$node,$queue,$name);
my %job_id=&qsub_pbs(%pbs);
#######################################################################################
my ($failed_job,$xx)=&check_pbs(\%job_id ,\%pbs);
mkdir $fOut."/pbs_log" unless(-d $fOut."/pbs_log");
foreach my $job (keys %job_id) {
	$job=~s/(\d+).*/$1/;
	` mv *$job $fOut/pbs_log`  if($job);
}
open LOG,">$fOut/failed_cmd";
open ERR,">$fOut/failed_erro";
open OUT,">$fOut/failed_out";
foreach my $job (keys %$failed_job) {
	next unless($job);
	print LOG $job,"\t",$pbs{$job_id{$job}{"id"}},"\n";
	$job=~s/(\d+).*/$1/;
	print ERR `cat $fOut/pbs_log/*.e$job`;
	print OUT `cat $fOut/pbs_log/*.o$job`;
}
close LOG;
open LOG,">$fOut/run.info";
my %times=%$xx;
foreach my $job (keys %times) {
	my $turn=$job_id{$job}{"id"};
	print LOG $job,"\t",$turn,"\n";
	my $Q_time=0;
	if ($times{$job}{"Q"}{"start"} && $times{$job}{"Q"}{"end"} ) {
		$Q_time=$times{$job}{"Q"}{"end"}-$times{$job}{"Q"}{"start"};
	}
	my $H_time=0;
	if ($times{$job}{"H"}{"start"} && $times{$job}{"H"}{"end"}) {
		$H_time=$times{$job}{"H"}{"end"}-$times{$job}{"H"}{"start"};
	}
	my $R_time=0;
	if ($times{$job}{"R"}{"start"} && $times{$job}{"R"}{"end"}) {
		$R_time=$times{$job}{"R"}{"end"}-$times{$job}{"R"}{"start"};
	}
	print LOG "Q:\t",$Q_time,"\n";
	print LOG "H:\t",$H_time,"\n";
	print LOG "R:\t",$R_time,"\n";
}
#######################################################################################
#print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################
# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
=head2  Command_option
 Title   : Command_option
 Usage   : my ($fIn,$fOut,$cpu,$node,$name,$queue) = &Command_option();
 Function: Get options from command line,return the input file and directory for output
 Return  : information for qsub
 Args    : Null
=cut
sub Command_option{
	my ($fIn,$fOut,$cpu,$node,$name,$queue,$clust);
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
		-name <string>	qsub jobid
		-q <string>	qsub queue
		-list <NA> list information
		-h		help
USAGE
	GetOptions(
					"help|?" =>\&USAGE,
					"o:s"=>\$fOut,
					"i:s"=>\$fIn,
					"p:s"=>\$cpu,
					"node:s"=>\$node,
					"name:s"=>\$name,
					"q:s"=>\$queue,
					"list:s"=>\$clust,
					) or &USAGE;
	unless ( $fIn || defined $clust ){
		print $usage;
		exit;
	}
	if(defined $clust){
		&running_job() ;
		exit;
	}
	$queue||="Batch1";
	$cpu||=1;
	$node||=1;
	$fOut||="./quick_qsub";
	mkdir $fOut unless(-d $fOut);
	my $shell_name=basename($fIn);
	$name||="$shell_name";
	my @argument=($fIn,$fOut,$cpu,$node,$name,$queue);
	return @argument;
}
sub running_job{
	my $qnode=`qnodes`;
	my @qnodes=split "\n",$qnode;
	my $node;
	my $num_node;
	my %nodes;
	$nodes{"free"}=[];
	$nodes{"not free"}=[];
	foreach my $hang (@qnodes) {
		if ($hang=~/^(\w+)/) {
			$node=$1;$num_node++;
		}elsif ($hang=~/state = (\S+)/) {
			my $statue=$1;
			$statue = "not free" if($statue ne "free");
			push @{$nodes{$statue}},$node;
		}elsif ($hang=~/np = (\d+)/) {
			$nodes{"np"}+=$1;
		}
	}
	print "Total nodes number in cluster: ",$num_node,"\n";
	print "Free nodes : ",scalar(@{$nodes{"free"}}),"\n";
	for (my $i=0;$i<scalar(@{$nodes{"free"}}) ;$i++) {
		print $nodes{"free"}[$i],"\t";
		print "\n" if($i == 9);
	}
	print "\n";
	print "Not free nodes:",scalar(@{$nodes{"not free"}}),"\n";
	for (my $i=0;$i<scalar(@{$nodes{"not free"}}) ;$i++) {
		print $nodes{"not free"}[$i],"\t";
		print "\n" if($i == 9);
	}
	print "\n";
	print "Total threads in cluster : ",$nodes{"np"},"\n";
	my $qstat=`qstat`;
	chomp $qstat;
	my $t=0;
	my %job;
	my %user;
	my $total_job;
	my @qstats=split "\n",$qstat;
	for (my $i=2;$i<@qstats ;$i++) {
		my @tags=split /\s+/,$qstats[$i];
#		print $tags[0],"\t",$tags[4],"\n";
		if ($tags[4] eq "Q" || $tags[4] eq "R" || $tags[4] eq "H") {
			$job{$tags[4]}{$tags[0]}=1;
			$user{$tags[2]}++;
			$total_job++;
		}
	}
	my %notice;
	my $Q_np=0;
	foreach my $key (keys %{$job{"Q"}}) {
		my $qstatf=`qstat -f $key`;
		my ($job_node,$job_np)=$qstatf=~/Resource_List.nodes = (\w+):ppn=(\d+)/m;
		$Q_np+=$job_np;
		if ($job_node !~/node/ && $job_node > 1) {
			$notice{$key}=$job_node;
		}
	}
	my $H_np=0;
	foreach my $key (keys %{$job{"H"}}) {
		my $qstatf=`qstat -f $key`;
		my ($job_node,$job_np)=$qstatf=~/Resource_List.nodes = (\w+):ppn=(\d+)/m;
		$H_np+=$job_np;
		if ($job_node !~/node/ && $job_node > 1) {
			$notice{$key}=$job_node;
		}
	}
	my $R_np=0;
	foreach my $key (keys %{$job{"R"}}) {
		my $qstatf=`qstat -f $key`;
		my ($job_node,$job_np)=$qstatf=~/Resource_List.nodes = (\w+):ppn=(\d+)/m;
		$R_np+=$job_np;
		if ($job_node !~/node/ && $job_node > 1) {
			$notice{$key}=$job_node;
		}
	}
	print "Free threads number:\t",$nodes{"np"}-$R_np,"\n";
	print "Total jobs in queue :",$total_job,"\n";
	print "Number of job for each user:\n";
	foreach my $key (keys %user) {
		print $key,"\t",$user{$key},"\n";
	}
	print "Job statue:\n";
	print "R:\t",scalar(keys %{$job{"R"}}),"\ttotal_np:\t",$R_np,"\n";
	print "Q:\t",scalar(keys %{$job{"Q"}}),"\ttotal_np:\t",$Q_np,"\n";
	print "H:\t",scalar(keys %{$job{"H"}}),"\ttotal_np:\t",$H_np,"\n";
	print "\n\n";
	if (%notice) {
		print "MPI jobs:",join(";",keys %notice),"\n";
	}
}
=head2  creat_pbs
 Title   : creat_pbs
 Usage   : my %pbs= &creat_pbs($sh,$fOut,$cpu,$node,$queue,$name);
 Function: Split command in input file,Creat pbs for each line of the command file,
 Return  : Hash contains path to all pbs file 
 Args    : shell file,output directory,cpu number,node info,queue info,job name
=cut
sub creat_pbs{
	my ($sh,$fOut,$cpu,$node,$queue,$name)=@_;
	my %hash;
	my $t=1;
	if (-f $sh) {
		open IN,$sh or die $!;
		while (<IN>) {
			chomp $_;
			next if($_=~/^$/||$_=~/^\#/);
			open PBS,">$fOut/$t.pbs";
			print PBS "#PBS -N $name\n#PBS -l nodes=$node:ppn=$cpu\n#PBS -q $queue\nhostname\ncd \$PBS_O_WORKDIR\n";
			print PBS "$_&&touch $fOut/$t.finish";
			close PBS;
			$hash{$t}="$fOut/$t.pbs";
			$t++;
		}
	}else{
		open PBS,">$fOut/$t.pbs";
		print PBS "#PBS -N $name\n#PBS -l nodes=$node:ppn=$cpu\n#PBS -q $queue\nhostname\ncd \$PBS_O_WORKDIR\n";
		print PBS "$sh&&touch $fOut/$t.finish";
		close PBS;
	}
	return %hash;
}
=head2  qsub_pbs
 Title   : qsub_pbs
 Usage   : my %job_id = &qsub_pbs(%pbs);
 Function: Use qsub to run each pbs file,get each pbs job id
 Return  : Hash contain all pbs job id
 Args    : %pbs
=cut
sub qsub_pbs{
	my %run_pbs=@_;
	my %job_id;
	foreach my $key (sort{$a<=>$b} keys %run_pbs) {
		my $jobid=`qsub $run_pbs{$key}`;
		chomp $jobid;
		$jobid=~s/(\S+).*/$1/;
		$job_id{$jobid}{"start"}=time();
		$job_id{$jobid}{"id"}=$key;
	}
	return %job_id;
}
=head2  check_pbs
 Title   : check_pbs
 Usage   : my %failed = &check_pbs(\%job_id,\%pbs);
 Function: Check each job
 Return  : Hash contain pbs which maybe failed
 Args    : %failed
=cut
sub check_pbs{
	my %job_id=%{$_[0]};
	my %pbs=%{$_[1]};
	my $t=1;
	my %times;
	while ($t) {
		my $qstat=`qstat`;
		chomp $qstat;
               	unless($qstat){ 
                        print "qstat faild,will try again 20s later\n";
                        sleep 20;
                        next;  
               	}

		next unless($qstat =~/^Job ID/);
		my $t=0;
		my @qstats=split "\n",$qstat;
		for (my $i=2;$i<@qstats ;$i++) {
			my @tags=split /\s+/,$qstats[$i];
#			print $tags[0],"\t",$tags[4],"ok\n";
			if (exists $job_id{$tags[0]} && ($tags[4] eq "Q" || $tags[4] eq "R" || $tags[4] eq "H")) {
				$t=1;
				if ($times{$tags[0]}{$tags[4]}{"start"}) {
					$times{$tags[0]}{$tags[4]}{"end"}=time();
				}else{
					$times{$tags[0]}{$tags[4]}{"start"}=$job_id{$tags[0]}{"start"};
				}
			}
		}
		sleep 30;
		last if(!$t);
	}
	my %failed;
	foreach my $run (keys %pbs) {
		my $finish=$pbs{$run};
		$finish=~s/.pbs$/.finish/;
#		print $finish,"\n";
		foreach my $job (keys %job_id) {
			next unless($job_id{$job}{"id"} eq $run);
			unless(-f $finish){
				$failed{$job}=$pbs{$run};
			}

		}
	}
	return \%failed,\%times;
}
sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
################################################################################################################
