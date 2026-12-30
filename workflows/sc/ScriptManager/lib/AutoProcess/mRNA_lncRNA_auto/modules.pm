package modules;

use strict;
use warnings;
use threads;
use Exporter;
use Carp qw(confess);
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

#use PerlPackage::Command_or_log::Command_or_log;

use lib dirname(__FILE__);
use Command_or_log;
use modules::Base;
use modules::DE;
use modules::Enrichment;
use modules::Expression;
use modules::Interaction;
use modules::lncRNATarget;
use modules::MapQC;
use modules::novelLncRNA;
use modules::Structure;

our @ISA = qw(Exporter);
our @EXPORT = qw(callModuleMethod);
our @EXPORT_OK = qw(callModuleMethod);

my $categories = {
	Base => $modules::Base::modules,
	DE => $modules::DE::modules,
	Enrichment => $modules::Enrichment::modules,
	Expression => $modules::Expression::modules,
	Interaction => $modules::Interaction::modules,
	lncRNATarget => $modules::lncRNATarget::modules,
	MapQC => $modules::MapQC::modules,
	novelLncRNA => $modules::novelLncRNA::modules,
	Structure => $modules::Structure::modules,
};

## use config of module in category to create a module object
## object attributes:
##	first arg => category name
##	second arg => module name
##	third arg => method of module
sub callModuleMethod {
	my $categoryName = shift;
	my $moduleName = shift;
	my $method = shift;

	confess "No such category $categoryName!" if ! $categories->{$categoryName};
	confess "No such module $moduleName!" if !$categories->{$categoryName}->{$moduleName};

	my $obj = new(
		"modules",
		category=>$categoryName, 
		name =>$moduleName, 
		config=>$categories->{$categoryName}->{$moduleName},
	);

	# record the actual opts and argv
	$obj->{"input"}={
		opts =>$_[0],
		argv => $_[1]
	};

	return $obj->{$method} ? $obj->{$method}($obj, @_) : $obj->$method(@_);
}

## create a module object
## object attributes:
##	name => module name
##	category => category name
##	config => config in category
sub new {
	my $class = shift;
	my %opt = @_;

	my $self = { 
		opts=>{
			o=> {type=>"dir", help_text => "outdir", default => "."},
			cmdOut => {type=>"file", help_text=>"specify a file to print commands, without any command executed"},
			runLog => {type=>"file", help_text=>"specify a log file"},
			#checkLog => {type=>"file", help_text=>"specify a check log file"},
			item_id => {type=>"str", help_text=> "specify item id for pbs job id, optional, default submit time", default=> GetTime() },
			submit => {type=>"bool", help_text=>"forcedly submit all commands to pbs in module"},
			shScriptPrefix => {type=>"str", help_text=>"specify a prefix for shell script for quick_qsub, default %default", default => $opt{"name"}},
			#shScriptDir => {type=>"dir", help_text=>"specify a directory to store shell script for quick_qsub, default outdir/quick_qsub"},
			jobCPU => {type=>"dir", help_text=>"specify cpu for pbs/lsf, default the cpu offered in quick_qsub"},
			jobNode => {type=>"dir", help_text=>"specify Node for pbs/lsf, default the node offered in quick_qsub"},
			jobQueue => {type=>"dir", help_text=>"specify queue for pbs/lsf, default the queue offered in quick_qsub"},
		}
	};

	$self->{"name"} = $opt{"name"};
	$self->{"category"} = $opt{"category"};

	foreach my $key (keys %{$opt{"config"}}){
		if($self->{$key} && ref($self->{$key}) eq "HASH"){
			map { $self->{$key}{$_} = $opt{"config"}{$key}{$_} } keys %{ $opt{"config"}{$key} };
		}else{
			$self->{$key} = $opt{"config"}{$key};
		}
	}
	bless $self, $class;
	return $self;
}

## check opts of a module
## the private method of module object
sub checkOpts {
	my $self = shift;
	my %opts = %{$_[0]};
	my @argv = @{$_[1]};

	#INFO( "checking opts and argv of $self->{'name'} ...");

	my @errors;
	foreach my $opt (keys %{$self->{"opts"}}){
		# no matter whether cmdOut is true, required options should be checked
		push @errors, "Opt $opt is not offered!" if $self->{"opts"}{$opt}{"required"} && ! $opts{$opt};

		# check the existence of file and directory only when cmdOut is true
		if(!$opts{"cmdOut"}){
			push @errors, "The -$opt $opts{$opt} file doesn't exist!" if $self->{"opts"}{$opt}{"required"} && $self->{"opts"}{$opt}{"type"} eq "file" && $opts{$opt} && ! -f $opts{$opt};
			push @errors, "The -$opt $opts{$opt} directory doesn't exist!" if $self->{"opts"}{$opt}{"required"} && $self->{"opts"}{$opt}{"type"} eq "dir" && $opts{$opt} && ! -d $opts{$opt};
		}
	}
	push @errors, "position argv is not offered!" if $self->{"argv"} && @argv ==0;

	confess join("\n", @errors) if @errors;

    #INFO( "check opts and argv of $self->{'name'} done.");
}

## Assign default value to opts of a module
## if no value is offered
## the private method of module object
sub assignDefaultToOpts {
	my $self = shift;
	my %opts = %{$_[0]};

	foreach my $opt (keys %{$self->{"opts"}}){
		next unless $self->{"opts"}{$opt}{"default"};
		$opts{$opt} = $opts{$opt} || $self->{"opts"}{$opt}{"default"};
	}
	$opts{"shScriptDir"} ||= "$opts{'o'}/quick_qsub";
	return \%opts;
}

## run modules
## the private method of module object
sub run {
	my $self = shift;
	my $opts = $_[0];
	my $argv = $_[1];

    # check opts of self
	$self->checkOpts($opts, $argv); 

	$opts = $self->assignDefaultToOpts($opts);

	# forcedly create outdir before call module subroutine of module object
	`mkdir -p $opts->{'o'}` unless -d $opts->{'o'} || $opts->{"cmdOut"};

	#call module subroutine of module object
	$self->{"module"}($self, $opts, $argv); 
}

## Description: a controller to decide which method will be called for command
## Parameter: 
##	first option => a module object
##	shScriptDir => specify a directory to store shell script for quick_qsub, default outdir/quick_qsub
##	shScriptPrefix => specify a prefix for shell script for quick_qsub, default module name
##	cmdName => command name, a module may have several commands, assign a name for qsub shell name
##	submit => decide whether to submit this job to pbs/lsf
##	p => cpu number
##	node => node name
sub commandController{
	my $self = shift;
	my $command = shift;
	my %opt = @_;

	if(!$self->{'input'}{'opts'}{'cmdOut'}){
		execCommand($command, 
			shScriptDir => "$self->{'input'}{'opts'}{'shScriptDir'}", 
			shScriptName => "$self->{'input'}{'opts'}{'item_id'}.".$self->{'input'}{'opts'}{'shScriptPrefix'}.( $opt{'cmdName'} ? "-".$opt{'cmdName'} : "" ), 
			submit => defined($self->{'input'}{'opts'}{"submit"}) ? $self->{'input'}{'opts'}{"submit"} : $opt{'submit'},
			p => $opt{'p'},
			queue => $opt{'queue'},
			memory => $opt{'memory'},
			gydocker => $opt{'gydocker'},
			image => $opt{'image'}
		);
	}else{
		printCommand($command, 
			out=>$self->{'input'}{'opts'}{"cmdOut"}, 
			mode=>"a", 
			shScriptName=> $self->{'input'}{'opts'}{'shScriptPrefix'}.( $opt{'cmdName'} ? "-".$opt{'cmdName'} : "" )
		);		
	}

}

## Description: check if file exist, if any one of them is absent, ERROR and exits
## Parameter:
##	first option => an array ref or an array containing file path to be check
sub checkInterFile{
	my $self = shift;

	# don't check file if the cmdOut opt is specified
	return if $self->{'input'}{'opts'}{"cmdOut"};

	validateFile(@_);
}

## Description: check if file exist, if any one of them is absent, ERROR and exits
## Parameter:
##	first option => an array ref or an array containing file path to be check
sub checkResultIndex{
	my $self = shift;
	my %item = %{ $_[0] };
	my %checkIndex = %{ $_[1] };

	my $error;
	foreach my $index (keys %item){

		my %state;
		foreach my $item (keys %{$item{$index}}){
			if($item{$index}{$item}){
				if($checkIndex{$index}{"reverse"}){
					if( defined $checkIndex{$index}{"error"} && $item{$index}{$item} > $checkIndex{$index}{"error"} ){
						$state{$item}{"value"} = $item{$index}{$item};
						$state{$item}{"state"} ="error";
						$error++;
					}elsif( defined $checkIndex{$index}{"warn"} && $item{$index}{$item} > $checkIndex{$index}{"warn"}){
						$state{$item}{"value"} = $item{$index}{$item};
						$state{$item}{"state"} ="warn";
					}
				}else{
					if( defined $checkIndex{$index}{"error"} && $item{$index}{$item} < $checkIndex{$index}{"error"} ){
						$state{$item}{"value"} = $item{$index}{$item};
						$state{$item}{"state"} ="error";
						$error++;
					}elsif( defined $checkIndex{$index}{"warn"} && $item{$index}{$item} < $checkIndex{$index}{"warn"}){
						$state{$item}{"value"} = $item{$index}{$item};
						$state{$item}{"state"} ="warn";
					}
				}
			}else{
				$state{$item}{"value"} = "undef";
				$state{$item}{"state"} = "undef";
			}
		}

		if(keys %state){
			open LOG, ">>".$self->{'input'}{'opts'}{"checkLog"};
			print LOG "---------------------------------------------------------------\n";
			my $cmpSign = $checkIndex{$index}{"reverse"} ? ">" : "<";
			print LOG "$index\t";
			print LOG "error : ", $cmpSign, $checkIndex{$index}{"error"}, "    " if $checkIndex{$index}{"error"}; 
			print LOG "warn : ", $cmpSign, $checkIndex{$index}{"warn"}, "\n" if $checkIndex{$index}{"warn"}; 
			print LOG "---------------------------------------------------------------\n";

			print LOG join("\t", "item", "value", "state"), "\n";
			foreach my $item (keys %state){
				print LOG join("\t", $item, $state{$item}{"value"}, $state{$item}{"state"}), "\n";
			}
			print LOG "\n";
			close LOG;
		}
	}

	confess "CHECK ERROR: some check index are abnormal, please see $self->{'input'}{'opts'}{'checkLog'}!" if $error;
}
1;
