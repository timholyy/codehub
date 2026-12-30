package Tools::Quick_Bsub::Quick_Bsub;
#package Quick_Bsub;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Cwd qw(abs_path getcwd);
use Data::Dumper;

our @ISA = qw(Exporter); 
our @EXPORT = qw(quick_bsub);
our @EXPORT_OK = qw(quick_bsub );

our $bsub_sleep_time=10;
=head2  quick_bsub
Description: main method of this package
Usage: my @jobs = quick_bsub($opt{"in"}, $opt{"outdir"}, $opt{"cpu"}, $opt{"node"}, $opt{"queue"}, $opt{"name"}, $opt{"memory"});
=cut
sub quick_bsub {
	my %opt = @_;

	confess "opt in is not offered!" if !$opt{"in"};
	confess $opt{"in"}." is not a file!" if ! -f $opt{"in"};
	
	# initial variables
	$opt{"in"} = abs_path($opt{"in"});
	$opt{"queue"} ||="psnpublic";
	$opt{"cpu"} ||=1;
	$opt{"node"} ||=1;
	$opt{"memory"} ||="8G";
	$opt{"name"} ||= basename($opt{"in"});

	$opt{"outdir"} ||="./quick_bsub";
	mkdir $opt{"outdir"} unless(-d $opt{"outdir"});
	$opt{"outdir"} .= "/$opt{'name'}\_".GetTime();
	mkdir $opt{"outdir"} unless(-d $opt{"outdir"});
	mkdir $opt{"outdir"}."/job_log" unless(-d $opt{"outdir"}."/job_log");
	print $bsub_sleep_time,"\n";
	my @jobs = createJobFile($opt{"in"}, $opt{"outdir"}, $opt{"cpu"}, $opt{"node"}, $opt{"queue"}, $opt{"name"}, $opt{"memory"});

	@jobs = submitJob(@jobs);

	@jobs = checkJob(\@jobs, $opt{"name"}, $opt{"outdir"});

	my @head = ("State", "CPU time", "Max Memory", "Average Memory", "Total Requested Memory", "Max Processes", "Max Threads", "Run time", "Turnaround time");
	open CMD,">$opt{'outdir'}/failed_cmd";
	open SUM, ">$opt{'outdir'}/job_summary";
	print SUM join("\t", "JobID", @head), "\n";
	foreach my $job (@jobs) {
		#print Dumper($job);
		print CMD $job->{"cmd"}, "\n" if $job->{"summary"}{"State"} ne "done";
		print SUM join("\t", $job->{"id"}, map { $job->{"summary"}{$_} || "-" } @head), "\n";
	}
	close CMD;
	close SUM;

	return @jobs;
}

=head2  createJobFile
Description: Split command in input file,Creat job file for each line of the command file,
Usage: my @jobs = createJobFile($in, $outdir, $cpu, $node, $queue, $name, $memory);
=cut
sub createJobFile{
	my ($in, $outdir, $cpu, $node, $queue, $name, $memory)=@_;

	my @jobs;
	open IN, $in or die $!;
	my $i = 0;
	while (<IN>) {
		chomp $_;
		next if($_=~/^\s*$/||$_=~/^\#/);

		open LSF, ">$outdir/$i.lsf";
		print LSF "#BSUB -J $name\n".
						"#BSUB -o $outdir/job_log/$name.%J.o\n".
						"#BSUB -e $outdir/job_log/$name.%J.e\n".
						"#BSUB -q $queue\n".
						"#BSUB -R span[hosts=1]\n".
						"#BSUB -n $cpu\n".
						"#BSUB -M $memory\n".
						"hostname && $_ && touch $outdir/$i.finish";
		close LSF;

		push @jobs, { jobfile =>"$outdir/$i.lsf", cmd => $_, index => $i };
		$i++;
	}
	close IN;

	return @jobs;
}

=head2  submitJob
Description: Use bsub to submit each job file,get each job id
Usage: my @jobs = submitJob(@jobs);
=cut
sub submitJob{
	my @jobs = @_;

	foreach my $job (@jobs) {
		my $bsub = `bsub < $job->{"jobfile"}`;

		if ($bsub!~/Job \<\d+\>/m) {
			print STDERR "[WARNING] Job $job->{'jobfile'} didnt submit!\n";
			$job->{"summary"}{"State"} = "not submit";
			next;
		}

		my ($jobid) = $bsub =~/Job <(\d+)>/m;
		#print $jobid;
		$job->{"id"} = $jobid;
		sleep $bsub_sleep_time;
	}

	return @jobs;
}

=head2  checkJob
Description: Check each job
Usage: my @jobs = checkJob( \@jobs, $name, $outdir );
=cut
sub checkJob{
	my @jobs = @{$_[0]};
	my $name = $_[1];
	my $outdir = $_[2];

	my %undone = map { $_->{"id"} => $_->{"index"} }  (grep { !$_->{"summary"}{"State"} } @jobs);
	while (%undone) {
		foreach my $id (keys %undone) {
			if (-f "$outdir/job_log/$name.$id.e" && -f "$outdir/job_log/$name.$id.o") {
				$jobs[$undone{$id}]->{"summary"} = getSummary("$outdir/job_log/$name.$id.o");
				delete $undone{$id};
			}
		}
		sleep 30;
	}

	return @jobs;
}

=head2  getSummary
Description: get run summary of a job
Usage: my %summary = getSummary( $jobOutfile );
=cut
sub getSummary{
	my $out = $_[0];

	my %summary;
	my $breakLine = 0;
	my $flag = 0;
	open OUT, "$out" or die $!;
	while(<OUT>){
		chomp;
		next if /^$/;

		if(/^----/){
			$breakLine ++;
			$flag = 1 if $breakLine==2;
			next;
		}
		if(/Resource usage summary/){
			$flag = 2;
			next;
		}
		if(/The output \(if any\) follows/){
			$flag = 3;
			last;
		}

		# if meeting break line twice, record the state
		if($flag == 1){
			if(/Successfully completed/){
				$summary{"State"} = "done";
			}elsif(/TERM_OWNER: job killed by owner/){ # it will exit with code 130, so skip this line, and record the next line
				next;
			}elsif(/Exited with exit code (\d+)/){
				$summary{"State"} = "exitcode ".$1;
			}else{
				$summary{"State"} = $summary{"State"} ? $summary{"State"}."\n".$_ : $_;
			}
		}elsif($flag == 2){
			my ($item, $value) = $_ =~ /(\w+\s+\w+)\s+:\s+([\d\.\-]+)\s*/;
			$summary{$item} = $value;
		}
	}
	close OUT;

	return \%summary;
}

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_%02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}
