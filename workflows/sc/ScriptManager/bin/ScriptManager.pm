#################################################
##  package name: ScriptManager
##  description: manage script 
##  author: jianjie
##  date: 2018.11.9
##  version: 1.0.0
#################################################
package ScriptManager;

use strict;
use warnings;
use File::Basename;
use FindBin qw($Bin);
use Data::Dumper;
use lib './';
use JSON;
use Carp qw(cluck);
use Exporter;

our @ISA = qw(Exporter);
our @EXPORT = qw($LIB_DIR $SCRIPT_PATH $PATH_IN_ENV $ALL_SERVER $CUR_SERVER);
our @EXPORT_OK = qw($BASE_DIR $LIB_DIR $SCRIPT_PATH $PATH_IN_ENV $ALL_SERVER $CUR_SERVER);
our $VERSION = '1.0.0';

my $BASE_DIR = dirname(dirname(__FILE__));
my $CFG_DIR = "$BASE_DIR/cfg";
our $LIB_DIR = "$BASE_DIR/lib";
our $CUR_SERVER = getCurServer();
our $ALL_SERVER = getAllServer();
our $SCRIPT_PATH = getScriptPath();
our $PATH_IN_ENV = readScriptCfg();
#print Dumper($SCRIPT_PATH); 
#print $UID."\n";

sub getScriptPath {
        open JSON, $CFG_DIR."/scripts.json" or die $!;
        my @lines=<JSON>;
        my $json=join('',@lines);
        close JSON;
        my $scriptManagerCfg = from_json($json);

        my %path;
        foreach my $category (keys %$scriptManagerCfg){
		foreach my $script (keys %{$scriptManagerCfg->{$category}}){
			$path{$category."-".$script} = "$LIB_DIR/$category/$script/".$scriptManagerCfg->{$category}{$script}{"mainScriptName"}
		}
	}
        return \%path;
}

sub getAllServer{
	open JSON, $CFG_DIR."/servers.json" or die $!;
        my @lines=<JSON>;
        my $json=join('',@lines);
        close JSON;
        my $serverCfg = from_json($json);

        my @allServer = keys %$serverCfg;
        return \@allServer;
}

sub getCurServer{
        open JSON, $CFG_DIR."/servers.json" or die $!;
        my @lines=<JSON>;
        my $json=join('',@lines);
        close JSON;
        my $serverCfg = from_json($json);

	foreach my $server (keys %$serverCfg){
		if($serverCfg->{$server}{"active"}){
			return $server;
		}
	}
}

sub readScriptCfg{
	my %pathInEnv;
	if(-f "$Bin/script.json"){
		open JSON, "$Bin/script.json" or die $!;
	        my @lines=<JSON>;
	        my $json=join('',@lines);
	        close JSON;
		my $scriptCfg = from_json($json);
		if($scriptCfg->{"main"}{"pathInEnv"}{$CUR_SERVER}){
			foreach my $name (keys %{$scriptCfg->{"main"}{"pathInEnv"}{$CUR_SERVER}}){
				$pathInEnv{$name} = $scriptCfg->{"main"}{"pathInEnv"}{$CUR_SERVER}{$name}
			}
		}
	}
    	return \%pathInEnv;
}
