package Command_or_log;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Log::Log4perl qw(get_logger);

use Tools::Quick_Bsub::Quick_Bsub;
use Tools::gydocker_run::gydocker_run;

our @ISA = qw(Exporter); 
our @EXPORT = qw( initLog setLogMDC INFO WARN ERROR FATAL GetTime validateFile execCommand printCommand);
our @EXPORT_OK = qw( initLog setLogMDC INFO WARN ERROR FATAL GetTime validateFile execCommand printCommand);


my $logger;

## Description: use Log::Log4perl to initial a logger,
## with two appenders: logfile, screen.
## The logfile will print log at info, command, warn, 
## error level, while screen at warn, error level. 
## parameter: logfile => logfile path
sub initLog{
	my $logfile=$_[0];

	# The command level is a custom level
	Log::Log4perl::Logger::create_custom_level("COMMAND", "WARN");

	my $conf;
	if($logfile){
		# use level filter for screen appender to accept only warn and error
		# level messages, because the default level of different appender 
		# of a logger must be the same.
		$conf = qq(
        	log4perl.rootLogger    = INFO, Screen, Logfile

			log4perl.filter.M1               = Log::Log4perl::Filter::LevelRange
			log4perl.filter.M1.LevelMin      = WARN
			log4perl.filter.M1.LevelMax      = FATAL
			log4perl.filter.M1.AcceptOnMatch = true

        	log4perl.appender.Screen           = Log::Log4perl::Appender::Screen
        	log4perl.appender.Screen.stderr    = 0
        	log4perl.appender.Screen.layout    = Log::Log4perl::Layout::PatternLayout
        	log4perl.appender.Screen.layout.ConversionPattern = [%p] %m%n
			log4perl.appender.Screen.Filter   = M1

	        log4perl.appender.Logfile          = Log::Log4perl::Appender::File
        	log4perl.appender.Logfile.filename = $logfile
        	log4perl.appender.LOG.mode         = append
        	log4perl.appender.Logfile.layout   = Log::Log4perl::Layout::PatternLayout
        	log4perl.appender.Logfile.layout.ConversionPattern = [%d{yyyy-MM-dd HH:mm:ss}][%X{module}][%p] %m%n
        	);
	}else{
            $conf = qq(
                    log4perl.rootLogger    = WARN, Screen
                    log4perl.appender.Screen           = Log::Log4perl::Appender::Screen
                    log4perl.appender.Screen.stderr    = 0
                    log4perl.appender.Screen.layout    = Log::Log4perl::Layout::PatternLayout
                    log4perl.appender.Screen.layout.ConversionPattern = [%p] %m%n
            );
	}
	Log::Log4perl->init(\$conf);
	$logger = Log::Log4perl::get_logger("");
}

sub setLogMDC{
	my %opt = @_;
	map { Log::Log4perl::MDC->put($_, $opt{$_}) } keys %opt;
}

## Description: print info level message to logger
## Parameter: message string
sub INFO {
	$logger->info($_[0]) if $logger;
}

## Description: print warn level message to logger
## Parameter: message string
sub WARN {
	$logger->warn($_[0]) if $logger;
}

## Description: print error level message to logger
## Parameter: message string
sub ERROR {
	$logger->error($_[0]) if $logger;
}

## Description: print error level message to logger
## Parameter: message string
sub FATAL {
	$logger->logconfess($_[0]);
}

## Description: return a string with format like
##	'year_month_day_hour_min_sec'
sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_%02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}


## Description: check if file exist, if any one
## of them is absent, ERROR and exits
## Parameter:
##	first option => an array ref or an array containing file path to be check
sub validateFile{
	my @files= ref($_[0]) eq "ARRAY" ? @{$_[0]} : @_;
	my @absent = grep { !-f $_ } @files;
	confess "The following files don't exist, please check: \n".join("\n", @absent) if @absent; 
}


## Description: execute commands passed by an array or a string
## Parameter: 
##	first option => a command string or an array ref to commands
##	shScriptName => shell script name
##	p => cpu number
##	node => node name
##	queue => job queue
##	memory => memory limit for lsf
sub execCommand{
	my $command = shift;
	my %opt=@_;
	$opt{"p"} ||=1;
	
	my @commands;
	ref($command) eq 'ARRAY' ? @commands = @{$command} : push @commands, $command;
	map{ $logger->command($_) } @commands;

	if($opt{'submit'}){
		mkdir $opt{'shScriptDir'} unless -d $opt{'shScriptDir'}; 
	    	open SH, ">$opt{'shScriptDir'}/$opt{'shScriptName'}.sh";
		print SH join("\n",@commands),"\n";
	    	close SH;

		if($CUR_SERVER eq "yz1" or $CUR_SERVER eq "yz2" or $CUR_SERVER eq "yz3"){
			my @jobs;
			if($opt{'gydocker'}){
				# write submit command into log for reuse
				my $submitCmd = "perl $SCRIPT_PATH->{'Tools-gydocker_run'} -i $opt{'shScriptDir'}/$opt{'shScriptName'}.sh -o $opt{'shScriptDir'}".
						" -image $opt{'image'} -p $opt{'p'}".
						( $opt{'memory'} ? " -m $opt{'memory'}" : "");
				$logger->command($submitCmd);

				# use quick_qsub to submit job
				@jobs = gydocker_run(
				        in => "$opt{'shScriptDir'}/$opt{'shScriptName'}.sh",
				        image => $opt{'image'},
				        outdir => $opt{'shScriptDir'},
				        cpu => $opt{'p'},
				        memory => $opt{'memory'}
				);
			}else{
				# write submit command into log for reuse
				my $submitCmd = "perl $SCRIPT_PATH->{'Tools-Quick_Bsub'} -i $opt{'shScriptDir'}/$opt{'shScriptName'}.sh -o $opt{'shScriptDir'}".
				" -p $opt{'p'}".
				( $opt{'node'} ? " -node $opt{'node'}" : "").
				( $opt{'queue'} ? " -q $opt{'queue'}" : "").
				( $opt{'memory'} ? " -m $opt{'memory'}" : "");
				$logger->command($submitCmd);

				# use quick_qsub to submit job
				@jobs = quick_bsub(
				        in => "$opt{'shScriptDir'}/$opt{'shScriptName'}.sh",
				        outdir => $opt{'shScriptDir'},
				        cpu => $opt{'p'},
				        node => $opt{'node'},
				        queue => $opt{'queue'},
				        memory => $opt{'memory'}
				);
			}


			# error if not done
			my @failed = grep { $_->{"summary"}{"State"} ne "done" } @jobs;
			confess "The following commands are not done: \n\t".join("\n\t", map { $_->{"cmd"} } @failed) if @failed;
		}else{
		    	my $submitCmd = "perl $SCRIPT_PATH->{'Tools-Quick_Qsub'} -i $opt{'shScriptDir'}/$opt{'shScriptName'}.sh -o $opt{'shScriptDir'}".
					" -p $opt{'p'}".
					( $opt{'node'} ? " -node $opt{'node'}" : "").
					( $opt{'queue'} ? " -q $opt{'queue'}" : "");
			$logger->command($submitCmd);
		    	`$submitCmd`;
		}

	}else{
		my @failed = grep{ system($_) !=0 } @commands;
		confess "The following commands are not done: \n\t".join("\n\t", @failed) if @failed;
	}

=pod
	# return 0 for all not done, 1 for all done, 2 for partially done
	my @shOutDir = glob "$opt{'shScriptDir'}/$opt{'shScriptName'}.sh_*";
	if(@shOutDir==1){
		my @finish = grep { -f "$shOutDir[0]/$_.finish" } (1..@commands);
		return @finish == @commands ? 1 : @finish == 0 ?  0 : 2; 
	}elsif(@shOutDir>1){
		WARN("The out directory number for $opt{'shScriptDir'}/$opt{'shScriptName'}.sh is more than 1, couldn't judge if it is finished!");
		return 1;
	}else{
		return 0;
	}
=cut
}

## Description: print commands passed by an array or a string
## Parameter: 
##	first option => a command string or an array ref to commands
##	second option => a file to print command
sub printCommand{
	my $command = shift;
	my %opt = @_;
	$opt{"mode"} ||= "w";
	confess "The mode of printCommand method should be 'w' or 'a'!" if ! grep { $opt{"mode"} eq $_ } ("w", "a");

    open OUT, ($opt{"mode"} eq "w" ? ">$opt{'out'}" : ">>$opt{'out'}") or die $!;
    my @commands;
    ref($command) eq 'ARRAY' ? @commands = @{$command} : push @commands, $command;

    print OUT "### $opt{'shScriptName'} ###\n";
	print OUT join("\n", @commands),"\n\n";
	close OUT;

	return 1;
}
1;
