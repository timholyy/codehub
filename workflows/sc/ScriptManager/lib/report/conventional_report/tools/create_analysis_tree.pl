#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);
use File::Basename;
use Data::Dumper;
use Write_json;
use IniHash;

my ($indir,$cfg,$var_ini,$out);
GetOptions(
        "help|h" =>\&USAGE,
	"i:s"=>\$indir,
	"cfg:s"=>\$cfg,
	"v|var_ini:s"=>\$var_ini,
        "o:s"=>\$out,
);
&USAGE unless ($cfg && $var_ini);

$indir ||=".";
$out ||="analysis_tree.json";
$indir=~s/\/$//;

# handle cfg
my %cfg=%{ ReadINI ($cfg, {allowmultiple=>1,case=>"sensitive"})};
my %skip=%{ compile_skip(\%cfg) };

#handle variable_cfg.ini
my %var_ini=%{ ReadINI ($var_ini, {allowmultiple=>1,case=>"sensitive"})};
map {   my $key=$_;
	my $value=$var_ini{"variable"}{$_};
        delete $var_ini{"variable"}{$_};
        $var_ini{"variable"}{$value}=$key} keys %{$var_ini{"variable"}};


my %array=%{$var_ini{"array"}};
delete $var_ini{"array"};
my @order;
if($cfg{"REPLACE"}{"order"}){
	@order=split /,/,$cfg{"REPLACE"}{"order"};
}else{
	@order=keys %{$cfg{"REPLACE"}};
}
foreach my $key (@order){
	map { push @{$var_ini{"array"}},{$_=>$key} } split /,/, $array{$key};
}

#iter indir
my @tmp;
my %result=(name=>".",children=>\@tmp);
foreach my $key (keys %{$var_ini{"variable"}}){
	my %no_dup;
	my $node={name=>"\$".$var_ini{"variable"}{$key}};
	read_dir($indir."/".$key, $node, \%no_dup);
	push @{$result{"children"}}, $node;
	#print Dumper(%result);
}

open OUT,">$out";
print OUT write_json(\%result);
close OUT;


##########################
sub read_dir {
	my $dir=$_[0];
	my $node=$_[1];
	my %no_dup=%{$_[2]};

	opendir DIR,$dir or die "[ERROR] Can't open dir $dir!\n";
	my @children= grep !/^\.\.?$/, readdir DIR;
	foreach my $child (@children){
		my $cur_path=$dir."/".$child;
		next if $skip{"equal"}{$cur_path};
		next if grep { $cur_path=~/$_/ } keys %{$skip{"match"}};

		my ($no_dup_path, $replace_tag, $variable)=&replace_var($cur_path);
		next if($no_dup{$no_dup_path});
		next if $variable;
		#print $no_dup_path."\n";
                $no_dup{$no_dup_path}=1;

		my $subnode={name=>basename($no_dup_path)};
		push @{$node->{"children"}},$subnode;
		#$subnode->{"report"}{"replace_tag"}=$replace_tag if $replace_tag;
		if(-f $cur_path){
			$subnode->{is_file}=1;
			$subnode->{"report"}{"replace_tag"}=$replace_tag if $replace_tag;
		}
		if(-d $cur_path){
			read_dir($cur_path,$subnode,\%no_dup);
		}
	}
	close DIR;
}

sub compile_skip{
        my %cfg=%{$_[0]};

	my %skip;
	my @equal;
	my @match;
        if(ref($cfg{"SKIP"}{"equal"}) eq "ARRAY"){
                @equal=@{$cfg{"SKIP"}{"equal"}};
        }else{
                push @equal,$cfg{"SKIP"}{"equal"};
        }
        if(ref($cfg{"SKIP"}{"match"}) eq "ARRAY"){
                @match=@{$cfg{"SKIP"}{"match"}};
        }else{
                push @match,$cfg{"SKIP"}{"match"};
        }

        foreach my $pattern (@equal ){
                $skip{"equal"}{$indir."/".$pattern}=1;
        }
        foreach my $pattern (@match){
		$pattern=~s/\./\\./g;
                $pattern=~s/\*/.+/g;
                $skip{"match"}{qr/$pattern/}=1;
        }
	#print Dumper(%skip);
        return \%skip;
}

sub replace_var{
	my $str=$_[0];

	my $variable='';
	my $replace_tag;
	foreach my $key (keys %{$var_ini{"variable"}}){
		$variable="\$".$var_ini{"variable"}{$key} if $str=~/\/$key$|^$key$/;
		$str=~s/\/$key$|^$key$/\$$var_ini{"variable"}{$key}/ if $str=~/\/$key$|^$key$/;
	}

        foreach my $hash(@{$var_ini{"array"}}){
               	my ($key)=keys %$hash;
                if($str=~/$key/){
                     	$str=~s/$key/\@$hash->{$key}/g;
			$replace_tag=$hash->{$key};
                        last;
                }
        }
	return ($str,$replace_tag,$variable);
}

sub USAGE{
        my $usage=<<"USAGE";

Usage:
	perl $0 -i indir -o analysis_tree.json -cfg create_file_handle.ini -v variable_cfg.ini
Description:
	create analysis_tree.json by a given folder's structure

Options:
            -i   <dir>	inputdir,optional, default "./"
            -o   <file> outfile, optional, default "analysis_tree.json"
          -cfg   <file>	specify some rules when walking through indir, 
	                   e.g. $Bin/create_analysis_tree.ini,forced
    -v|var_ini   <file> variable_cfg.ini, forced
       -h|help          help

USAGE
        print$usage;
        exit;
}
