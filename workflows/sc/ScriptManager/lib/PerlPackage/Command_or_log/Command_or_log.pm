package PerlPackage::Command_or_log::Command_or_log;

use strict;
use warnings;
use ScriptManager;
use Exporter;
use Carp qw(cluck);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use lib dirname(__FILE__);
use Log::Log4perl qw(get_logger);

our @ISA = qw(Exporter); 
our @EXPORT = qw(init_all GetTime init_log INFO WARN ERROR init_sh_dir exec_command check_result check_result_warn $desc_dir);
our @EXPORT_OK = qw(GetTime init_log INFO WARN ERROR init_sh_dir exec_command check_result check_result_warn $quick_qsub);

our $quick_qsub;
if($CUR_SERVER eq "yz1" or $CUR_SERVER eq "yz2"){
	$quick_qsub=$SCRIPT_PATH->{"Tools-Quick_Bsub"};
}else{
	$quick_qsub=$SCRIPT_PATH->{"Tools-Quick_Qsub"};
}

my $sh_dir;
my $command_file;
my $file_logger;
my $screen_logger;

## Description: a shortcut for init_sh_dir and init_log
## Parameter: sh_dir => directory path to put commands script
##	logfile => logfile path
sub init_all {
	my %cfg;
	while((my $key=shift) && (my $value=shift)){
		$cfg{$key}= ref($value) eq "SCALAR"? $$value:$value;
	}
	init_sh_dir($cfg{"sh_dir"}) if $cfg{"sh_dir"};
	if($cfg{"command_file"}){
                $command_file=$cfg{"command_file"};
        	open COM,">$command_file" if $command_file;
        }
	init_log($cfg{"logfile"});
}

## Description: specify a directory to put commands script
## Parameter: first position arg => directory name
sub init_sh_dir{
        $sh_dir=$_[0];
        mkdir $sh_dir unless (-d $sh_dir);
}

## Description: use Log::Log4perl to generate two logger: 
##	one for logfile, one for screen
## parameter: logfile => logfile path
## Note: Log::Log4perl has 6 levels for messages, we just 
##	need info, warn, error, logfile logger uses info, 
##	warn, error, screen logger use warn, error
sub init_log{
	my $logfile=$_[0];
	my $log_conf = qq(
		log4perl.logger.Command_or_logs    = WARN, Screen
		log4perl.appender.Screen           = Log::Log4perl::Appender::Screen
		log4perl.appender.Screen.stderr    = 0
		log4perl.appender.Screen.layout    = Log::Log4perl::Layout::PatternLayout
		log4perl.appender.Screen.layout.ConversionPattern = %p: %m%n
	);
	$log_conf.= qq(
		log4perl.logger.Command_or_logf    = INFO, Logfile
                log4perl.appender.Logfile          = Log::Log4perl::Appender::File
                log4perl.appender.Logfile.filename = $logfile
                log4perl.appender.LOG.mode         = append
                log4perl.appender.Logfile.layout   = Log::Log4perl::Layout::PatternLayout
                log4perl.appender.Logfile.layout.ConversionPattern = [%d{yyyy-MM-dd HH:mm:ss}] %p: %m%n
	) if $logfile;
	Log::Log4perl->init(\$log_conf);
	$file_logger = Log::Log4perl::get_logger("Command_or_logf") if $logfile;
	$screen_logger=Log::Log4perl::get_logger("Command_or_logs");
}


## Description: print info level message to logger
## Parameter: message string
sub INFO {
	return 1 if $command_file;
	$file_logger->info($_[0]) if $file_logger;
	$screen_logger->info($_[0]);
}

## Description: print warn level message to logger
## Parameter: message string
sub WARN {
	return 1 if $command_file;
	$file_logger->warn($_[0]) if $file_logger;
	$screen_logger->warn($_[0]);
}

## Description: print error level message to logger
## Parameter: message string
sub ERROR {
	return 1 if $command_file;
	$file_logger->error_die($_[0]) if $file_logger;
	$screen_logger->error_die($_[0]);
}

## Description: return a string with format like
##	'year_month_day_hour_min_sec'
sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_%02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}


## Description: execute commands passed by an array
##	or a string
## Parameter: 
##	first option => a command string or an array 
##			ref to commands
##	sh_name => shell script name
##	p => cpu number
##	node => node name
sub exec_command{
	my $content=shift;
	my %opt=@_;
	$opt{"p"} ||=1;
	
        my @commands;
        (ref($content) eq 'ARRAY')?(@commands=@{$content}):(push @commands,$content);
	map{ INFO($_) } @commands;
	
	if($command_file){
		print COM join("\n",@commands),"\n\n";
		return 1;
	}

	if($opt{"sh_dir"}){
		init_sh_dir($opt{"sh_dir"});
	}
	if($opt{"sh_name"}){
        	open SH,">$sh_dir/".$opt{"sh_name"}.".sh";
		print SH join("\n",@commands),"\n";
        	close SH;
        	my $qsub_command="perl $quick_qsub -i $sh_dir/$opt{'sh_name'}.sh -o $sh_dir/ -p $opt{'p'}";
		$qsub_command.=" -node $opt{'node'}" if $opt{'node'};
		INFO($qsub_command);
        	`$qsub_command`;
	}else{
		map{ `$_` } @commands;
	}
}


## Description: check results of exec_command, if 
##		result is absent, execute commans again
## Parameter:
##	first option => a hash ref whose keys are 
##			result to be checked,and 
##			values are commands to get 
##			thre result
##	sh_name => shell script name
##	p => cpu number
##	node => node name
sub check_result{
	my $ref=shift;
	my %result=%$ref;

	return 1 if $command_file;
        INFO("Checking result ".join(" ", keys %result));
	my @commands;
	my %unfinish;
	foreach my $result (keys %result){
		my @unfinish = grep { !-f $_ } (split /\n/,$result);
		if(@unfinish){
			map { $unfinish{$_} = $result } @unfinish ;
			push @commands,$result{$result};
		}		
	}
        if(keys %unfinish){
                WARN("Fail to find result ".join(" ",keys %unfinish)."! Commands as following will start.");
                exec_command(\@commands,@_); #@_ will be spread as %opt in exec_command
                map { delete $unfinish{$_} if -f $_ } keys %unfinish;
                if(keys %unfinish ){
			my %count;
                        WARN("Still fail to find result ".join(" ", keys %unfinish)."! Please check your parameter or use commands as following to try again.\n".join("\n",grep { ++$count{ $result{$unfinish{$_}} } < 2 } keys %unfinish));
                        return 0;
                }else{
                        INFO("All completed!");
                        return 1;
                }
        }else{
                INFO("All completed!");
                return 1;
        }
}

## Description: check results of exec_command, if 
##              result is absent, only warn
## Parameter:
##      first option => a hash ref whose keys are 
##                      result to be checked,and 
##                      values are commands to get 
##                      thre result
sub check_result_warn{
        my %result=%{$_[0]};

	return 1 if $command_file;
        INFO("Checking result ".join(" ", keys %result));
	my @commands;
        my %unfinish;
        foreach my $result (keys %result){
                my @unfinish = grep { !-f $_ } (split /\n/,$result);
                if(@unfinish){
                        map { $unfinish{$_} = $result } @unfinish ;
                        push @commands,$result{$result};
                }
        }
	
        if(keys %unfinish){
                WARN("Fail to find result ".join(" ", keys %unfinish)."! Please check your parameter or use commands as following to try again.\n".join("\n",@commands));
                return 0;
        }else{
                INFO("All completed!");
                return 1;
        }
}

1;
