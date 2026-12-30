#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use File::Basename qw(basename);
my $BEGIN_TIME=time();

my ($in, $group, $contrast, $outdir);
GetOptions(
    "help|?" =>\&USAGE,
    "i:s" => \$in,
    "g:s" =>\$group,
    "c:s" =>\$contrast,
    "o:s"=>\$outdir,
);
&USAGE unless ($in && $group);
$outdir ||= ".";
mkdir $outdir unless (-d $outdir);
mkdir "$outdir/tmp" unless -d "$outdir/tmp";
unlink "$outdir/run.log" if -f "$outdir/run.log"; # clear the run.log file

my @contrast = $contrast ? readContrast($contrast) : createContrast($group);
$contrast = writeContrast("$outdir/tmp/default_contrast.txt", \@contrast);

my $cmd = "rm -rf $outdir/tmp/default".
	" && nohup $PATH_IN_ENV->{'run_DE_analysis.pl'}".
	" --matrix $in".
	" --samples_file $group".
	" --contrasts $contrast".	
	" --output $outdir/tmp/default".		
	" --method DESeq".
	" --min_rowSum_counts 1".
	" > $outdir/tmp/deseq_default.log";
	#" && cp $outdir/tmp/default/*results $outdir";
logger($cmd);
`$cmd`;

#check all contrast result, uncompleted contrast use local fit-type
my $prefix = basename($in);
my @unfinish = grep { !-f "$outdir/tmp/default/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results" } @contrast;
if(@unfinish){
        logger("Default parameter of DESeq failed for ".join(" ", map { "$_->[0]_vs_$_->[1]" } @unfinish).", local fit-type will be tried.");
        warn "Default parameter of DESeq failed for ".join(" ", map { "$_->[0]_vs_$_->[1]" } @unfinish).", local fit-type will be tried.";

        $contrast = writeContrast("$outdir/tmp/local_contrast.txt", \@unfinish);

        $cmd = "rm -rf $outdir/tmp/local".
					" && nohup $PATH_IN_ENV->{'run_DE_analysis.pl'}".
					" --matrix $in".
					" --samples_file $group".	         
					" --contrasts $contrast".	  
					" --output $outdir/tmp/local".	                					              					       					
					" --method DESeq".
					" --min_rowSum_counts 1".
					" --DESEQ_fitType local".
					" > $outdir/tmp/deseq_local.log";
	#				" && cp $outdir/tmp/local/*results $outdir";
		logger($cmd);
        `$cmd`;
	my $cmd2 = "cp  $outdir/tmp/local/*results $outdir && \\cp  -f $outdir/tmp/default/*results $outdir";
		logger($cmd2);
	`$cmd2`;

		#check twice
		my @unfinish_local = grep { !-f "$outdir/tmp/local/$prefix.$_->[0]_vs_$_->[1].DESeq.DE_results" } @unfinish;

		if(@unfinish_local){
			my $msg = "DESeq analysis of ".join(" ", map { "$_->[0]_vs_$_->[1]" } @unfinish_local)." was unfinished ,please try it by yourself!";
			logger($msg);
	        die $msg;
		}
}else{
	my $cmd2 = "cp   $outdir/tmp/default/*results $outdir";
        logger($cmd2);
        `$cmd2`;	
}

#rename basemeanA and basemeanB in DESeq Result

foreach my $con(@contrast) {
	my $deseqfile="$outdir/$prefix.$con->[0]_vs_$con->[1].DESeq.DE_results";
	my $cmd="sed -i '1s/baseMeanA/baseMean_$con->[0]/;1s/baseMeanB/baseMean_$con->[1]/;1s/foldChange\\t/foldChange($con->[1]\\/$con->[0])\\t/' $deseqfile" ;
	`$cmd `;
	logger($cmd);
}



sub readContrast{
	my $contrast=$_[0];
	
    my @contrast;
    open CON, $contrast or die $!;
    @contrast = <CON>;
    close CON;

    chomp @contrast;
    @contrast = map { [ split /\t/ ]  } @contrast; # s/\t/_vs_/; $_
	return @contrast;
}

sub createContrast{
	my $group =$_[0];

	my @group;
	if(-f $group){
	    open GROUP, $group or die $!;
	    my @lines=<GROUP>;
	    close GROUP;
	    chomp @lines;

	    #duplicate
	    my %count;
	    @group = grep { ++$count{ $_ } < 2 } map {(split /\t/)[0] } @lines; 
	}elsif(ref($group) eq "HASH"){
		@group = keys %{$group}; 
	}

	my @contrast;
    my $num = scalar @group;
    foreach my $i (1..(2**$num)){
    	my $tmp=$i;
        my @comb;
        foreach my $j (1..$num){
        	push @comb, $j-1 if($tmp & 1);
                $tmp=$tmp >> 1;
        }
        push @contrast, [ $group[$comb[0]], $group[$comb[1]] ] if(scalar @comb==2);
    }
	return @contrast;
}

sub writeContrast{
	my $outfile = $_[0];
	my @contrast = @{$_[1]};

    open CON, ">$outfile";
    map { print CON join("\t", $_->[0], $_->[1]), "\n" } @contrast;
	close CON;

	return $outfile;
}

sub logger {
	my $msg = $_[0];

	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst) = localtime(time());
	my $curTime = sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);

	open LOG, ">>$outdir/run.log";
	chomp $msg;
	print LOG "[$curTime] $msg\n";
	close LOG;
}

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -i  read_count -g group.txt  -o outdir [-c contrast.txt]
Options:
	-i <file>	read_count, forced
	-g <file>	group.txt, forced
	-c <file>	contrast.txt, optional, if not offered, a contrast file will be created from group file
	-o <dir>	out directory, optional, default ./
	-h|help         help
USAGE
        print $usage;
        exit;
}
