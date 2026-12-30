#################################################
##  package name: optparse
##  description: set and check options dependency relationship, create usage
##  author: jianjie
##  date: 2017.11.6
##  version: 1.0
#################################################

package PerlPackage::optparse::optparse;

use strict;
use warnings;
use ScriptManager;
use Getopt::Long;
use Data::Dumper;
use Carp qw(cluck);
use Exporter;

our @ISA = qw(Exporter);
our @EXPORT = qw(new add_opt set_argv accept_opt add_alt add_depend add_depend_alt print_usage set_opt_usage_format);
our @EXPORT_OK = qw(new add_opt set_argv accept_opt add_alt add_depend add_depend_alt print_usage set_opt_usage_format);
our $VERSION = 1.0;

my $help;

## create a optparse object
## object attributes:
##	opt => opt accept from GetOptions,when accept_opt is called, ARGV will be added
##	argv => parameter about ARGV
##	alt => ref to alt relationship arrays
##	usage => usage for print, the only paramter can be accepted while new
sub new {
	my $class = shift;

    	my $self = {
        	 opt=>{ help=>{ getopt_str =>"help|h" ,acceptor=>\$help, alias => "help|h", help_text=>"show help info",format=>["help_text"] }},
    	};
	$self->{"usage"}=$_[1] if($_[0] eq "usage");
	bless $self, $class;
	return $self;
}

## opt paramter:
##	getopt_str => string used in GetOptions
##	alias => alias name of option
##	acceptor => variable to accept option value
##	forced => 1 stands for necessary, 0 for optional
##	default => default value
##	help_text => help info used in print_usage
##	type_tip => option type,like <file>, <dir>, <str>, <int>
##      depend => ref to depend relationship arrays
##      depend_alt => ref to depend_alt relationship arrays
##	format => an array containing one or more of help_text, depend, depend_alt, forced, default to be print in option usage
##      context => a string instead of default option usage
sub add_opt{
	my $self=shift;
	
	my %opt;
	my $getopt_str=shift;
	my $acceptor=shift;
	my($name)=$getopt_str=~/([^:=]+)[:|=]?.*/;
	if($name=~/\|/){
		my @alias=split /\|/,$name;
		$opt{"alias"}=$name;
		$name=$alias[0];
	}
	die "ERROR:option should not be named as \@ARGV!\n" if $name eq "\@ARGV";
	$opt{"getopt_str"}=$getopt_str;
	$opt{"acceptor"}=$acceptor;
	while(@_){
		my $key=shift;
		my $value=shift;
		$opt{$key}=$value;
	}

	my @format=("help_text", "depend", "depend_alt", "forced", "default");
	$opt{"format"}=\@format unless $opt{"format"};

	$self->{"opt"}{$name}=\%opt;
}

## argv parameter:
##	name => a name instead of @ARGV
##	min_limit => minimal number of  @ARGV
##      default => default value,scalar or array
##	help_text => help info used in print_usage
sub set_argv{
	my $self=shift;

	my %opt;
	while(@_){
                my $key=shift;
                my $value=shift;
                $opt{$key}=$value;
        }
        $self->{"argv"}=\%opt;
}

## alternative relationship
## at least one of alt group must be given
## if a member of alt group is an array, them all of the array elements must be given
sub add_alt{
	my $self=shift;

	my @alt=@_;
	push @{$self->{"alt"}},\@alt;
}

## dependency relationship
## former group stands for demand side
## later group stands for requested side, all of later group must be given
## if a member of later group is an array, them at least one of the array element must be given
sub add_depend{
	my $self=shift;

	my $former=shift;
	my $later=shift;
	my @f_arr;
	my @l_arr;
	ref($former) eq "ARRAY"? @f_arr=@$former : push @f_arr,$former;
	ref($later) eq "ARRAY"? @l_arr=@$later : push @l_arr,$later;
	
	my @absent;
	foreach my $opt (@f_arr){
		if($self->{"opt"}{$opt}){
			push @{$self->{"opt"}{$opt}{"depend"}},\@l_arr;
		}else{
			push @absent,$opt;
		}
	}
	die "ERROR: ".join(", ",@absent)." don't exist in opt!\n" if @absent;
}

## alternative dependency relationship 
## former group stands for demand side
## later group stands for requested side, at least one of later group must be given
## if a member of later group is an array, them all of the array element must be given
sub add_depend_alt{
        my $self=shift;

        my $former=shift;
        my $later=shift;
        my @f_arr;
	my @l_arr;
	ref($former) eq "ARRAY"? @f_arr=@$former : push @f_arr,$former;
        ref($later) eq "ARRAY"? @l_arr=@$later : push @l_arr,$later;
       
	my @absent; 
	foreach my $opt (@f_arr){
                if($self->{"opt"}{$opt}){
                        push @{$self->{"opt"}{$opt}{"depend_alt"}},\@l_arr;
                }else{
                        push @absent,$opt;
                }
        }
        die "ERROR: ".join(", ",@absent)." don't exist in opt!\n" if @absent;
                #push @{$self->{"depend_alt"}}, {$former => \@arr};
}

sub set_usage{
	my $self=shift;
	
	$self->{"usage"}=$_[0];
}

## use GetOptions to accept options 
## then validate relationships
sub accept_opt{
	my $self=shift;

	my %opts=%{$self->{"opt"}};
	my %argv;
	%argv=%{$self->{"argv"}} if $self->{"argv"};
	my $return=validate_opt(\%opts);
	if($return){
		print STDERR $return;
		print_usage($self);
	}

	$return=validate_argv(\%argv);
        if($return){
                print STDERR $return;
                print_usage($self);
        }

	my $ARGV_acceptor;
	$argv{"name"} ? ( $opts{$argv{"name"}}{"acceptor"}=\$ARGV_acceptor ) : ( $opts{"\@ARGV"}{"acceptor"}=\$ARGV_acceptor );
	$ARGV_acceptor=1 if @ARGV;

	if($self->{"alt"}){
		my @alt_group=@{$self->{"alt"}};
		foreach my $alt_group (@alt_group){
			my $return=validate_alt(\%opts,$alt_group);
		        if($return){
		                print STDERR $return;
                		print_usage($self);
			}
		}
	}

	foreach my $opt (keys %opts){
		next unless $opts{$opt}{"depend"};
		my $return=validate_depend($opt,\%opts);
		if($return){
       			print STDERR $return;
               	        print_usage($self);
               	}
	}

        foreach my $opt (keys %opts){
		next unless $opts{$opt}{"depend_alt"};
        	my $return=validate_depend_alt($opt,\%opts);
                if($return){
                	print STDERR $return;
                        print_usage($self);
                }
        }
}

sub validate_opt{
	my %opts=%{$_[0]};

	#call GetOptions
	my @GetOptions;
	map { push @GetOptions, $opts{$_}{'getopt_str'};push @GetOptions, $opts{$_}{'acceptor'} } keys %opts;
	GetOptions(@GetOptions);
	return "help info is comming.\n\n" if $help;
	return "No option is given!\n\n" unless grep { ${$opts{$_}{"acceptor"}} } keys %opts;

	#validate
	my @absent_opts;
	foreach my $opt (keys %opts){
		${$opts{$opt}{"acceptor"}} = defined ${$opts{$opt}{"acceptor"}} ? ${$opts{$opt}{"acceptor"}} : $opts{$opt}{"default"} if $opts{$opt}{"default"};
		push @absent_opts,$opt if($opts{$opt}{"forced"} && !${$opts{$opt}{"acceptor"}}); #notice: if acceptor was not undef before call accept_opt
	}
	
	return "ERROR: ".join(", ",@absent_opts)." option must be given!\n\n" if(@absent_opts);
}

sub validate_argv{
	my %argv=%{$_[0]};

	my $argv_name=$argv{"name"}?$argv{"name"}:"argvs";
	return "ERROR: number of $argv_name is less than minimal limit $argv{'min_limit'}!\n\n"if($argv{"min_limit"} && @ARGV < $argv{"min_limit"});

	if($argv{"default"} && @ARGV==0){
		if(ref($argv{"default"}) eq "ARRAY"){
			@ARGV=@{$argv{"default"}};
		}else{
			push @ARGV,$argv{"default"};
		}
	}
}

sub validate_alt{
	my %opts=%{$_[0]};
	my @alt=@{$_[1]};

	my @print_alt;
        my $exist=0;
        foreach my $a (@alt){
        	if(ref($a) eq "ARRAY"){
                	push @print_alt,"(".join(" and ", @$a ).")";
                        $exist++ unless grep { !${$opts{$_}{"acceptor"}} } @$a;
                }else{
                        push @print_alt,$a;
                        $exist++ if ${$opts{$a}{"acceptor"}};
                }
        }
	return "ERROR: none of ".join(", ",@print_alt)." is given!\n\n" if $exist ==0;
}

sub validate_depend{
	my $opt=$_[0];
	my %opts=%{$_[1]};

	if( ${$opts{$opt}{"acceptor"}} ){
                my @print_depend;
                my $inexist=0;
                foreach my $depend_arr (@{$opts{$opt}{"depend"}}){
			foreach my $d (@$depend_arr){
                        	if(ref($d) eq "ARRAY"){
                        	        push @print_depend,"(".join(" or ", @$d ).")";
                        	        $inexist++ unless grep { ${$opts{$_}{"acceptor"}} } @$d;
                       		}else{
                                	push @print_depend,$d;
                                	$inexist++ if !${$opts{$d}{"acceptor"}};
                        	}
			}
                }
		return "ERROR: at least one of ".join(" and ",@print_depend)." is not given, -$opt need all of them!\n\n" if $inexist;
	}
}

sub validate_depend_alt{
	my $opt=$_[0];
        my %opts=%{$_[1]};

	#print Dumper(%opts)."\n";
        if( ${$opts{$opt}{"acceptor"}} ){
		my @print_alt;
		my $exist=0;
		foreach my $arr (@{$opts{$opt}{"depend_alt"}}){
			foreach my $a(@$arr){
				if(ref($a) eq "ARRAY"){
					push @print_alt,"(".join(" and ", @$a ).")";
					$exist++ unless grep { !${$opts{$_}{"acceptor"}} } @$a;
				}else{
					push @print_alt,$a;
					$exist++ if ${$opts{$a}{"acceptor"}};
				}
			}
		}
        	return "ERROR: none of ".join(" or ",@print_alt)." is not given, -$opt need at least one of them!\n\n" if $exist==0;
        }
}

sub print_usage{
	my $self=$_[0];

	my %opts=%{$self->{"opt"}};
        my %argv;
	%argv=%{$self->{"argv"}} if$self->{"argv"};

	my $argv_name=$argv{"name"}?$argv{"name"}:"argvs";
	my $usage=$self->{"usage"}?"Usage: ".$self->{"usage"}."\n":"Usage: perl $0 <$argv_name> [options]\n";
	$usage.="Options:\n";
	$usage.="\t<$argv_name>\t$argv{'help_text'}\n" if($argv{"help_text"});

	my %group;
	my @global;
	foreach my $opt (keys %opts){
		if( ref($opts{$opt}{"group"}) eq "ARRAY"){
			map { push @{$group{$_}},{$opt=>$opts{$opt}} } @{$opts{$opt}{"group"}};
		}elsif($opts{$opt}{"group"}){
			push @{$group{$opts{$opt}{"group"}}},{$opt=>$opts{$opt}};
		}else{
			push @global,{$opt => $opts{$opt}};
		}
	}

	map { $usage.=&create_opt_usage($_,"\t") } @global;

	foreach my $group (keys %group){
		$usage.="\n\t$group Options:\n";
		map { $usage.=&create_opt_usage($_,"\t\t") } @{$group{$group}};
	}
	print $usage;
	exit;
}

sub create_opt_usage{
	my %opt=%{$_[0]};
	my $tab=$_[1];

        my ($opt)=keys %opt;
        
	my $usage=$opt{$opt}{"alias"} ? $tab."-".$opt{$opt}{"alias"} : "$tab-$opt";
        $usage.=" <$opt{$opt}{'type_tip'}>" if $opt{$opt}{'type_tip'};

	return $usage.$tab.$opt{$opt}{"context"}."\n" if $opt{$opt}{"context"};
	
	my %usage;
        $usage{"help_text"} =$opt{$opt}{'help_text'} if $opt{$opt}{'help_text'};

	if($opt{$opt}{'depend'}){
		my @print_depend;
                foreach my $depend_arr (@{$opt{$opt}{"depend"}}){
			map { ref($_) eq "ARRAY" ? (push @print_depend,"(".join(" or ", @$_ ).")"):(push @print_depend,$_) } @$depend_arr;
                }
                $usage{"depend"}="need ".join(" and ",@print_depend);
	}

	if($opt{$opt}{'depend_alt'}){
                my @print_depend_alt;
                foreach my $depend_alt_arr (@{$opt{$opt}{"depend_alt"}}){
                        map { ref($_) eq "ARRAY" ? (push @print_depend_alt,"(".join(" and ", @$_ ).")"):(push @print_depend_alt,$_) } @$depend_alt_arr;
                }                $usage{"depend_alt"}="need ".join(" or ",@print_depend_alt);
        }

        $usage{"forced"} =$opt{$opt}{'forced'}?"forced":"optional";
        $usage{"default"} ="default ".$opt{$opt}{'default'} if $opt{$opt}{'default'};

	my @format=@{$opt{$opt}{"format"}};
        $usage.=$tab.join(", ", map { $usage{$_} } grep { $usage{$_} } (@{$opt{$opt}{"format"}}))."\n";

	return $usage;
}

## alternative foramt choice:
##	format => an array containing one or more of help_text, depend, depend_alt, forced, default to be print in option usage
##	context => a string instead of default option usage
## the first parameter is the option to be set, if the first parameter is "all options" ,then all opts will be set
sub set_opt_usage_format{
	my $self=shift;
	my $opt=shift;
	
	while(@_){
                my $key=shift;
                my $value=shift;
		next unless $key eq "format" or $key eq "context";
		if(ref($opt) eq "ARRAY"){
			map { $self->{"opt"}{$_}{$key}=$value } @$opt;
		}elsif($opt eq "all options"){
			map { $self->{"opt"}{$_}{$key}=$value } keys %{$self->{"opt"}};
		}else{
			$self->{"opt"}{$opt}{$key}=$value;
		}
        }
}

1;
