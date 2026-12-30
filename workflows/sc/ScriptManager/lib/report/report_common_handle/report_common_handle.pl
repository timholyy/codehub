#!/usr/bin/perl -w
use strict;
use utf8;
use ScriptManager;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use File::Path;
use open ":encoding(utf8)", ":std";
use JSON;
use IniHash;
use Getopt::Long;
use Data::Dumper;

my ($outdir, $indir, $report_src_dir, $r_cfg, $rs_cfg, $var_ini, $c);
GetOptions(
        "help|h" =>\&USAGE,
        "o:s"=>\$outdir,
        "i:s"=>\$indir,
	"var_ini|v:s"=>\$var_ini,
	"report_src_dir|r:s"=>\$report_src_dir,
	"r_cfg:s"=>\$r_cfg,
	"rs_cfg:s"=>\$rs_cfg,
	"c:s"=>\$c,
        ) ;
&USAGE unless ($var_ini && $report_src_dir);

$indir ||=".";
$outdir||="./report";
$r_cfg ||=$report_src_dir."/config/report_config.ini";
$rs_cfg ||=$report_src_dir."/config/report_system_config.json";

## read variable ini and report config
my %vars=%{ ReadINI ($var_ini, {allowmultiple=>1,case=>"sensitive"})};
foreach my $key (keys %{$vars{"array"}}){
	my @arr=split /,/, $vars{"array"}{$key};
	$vars{"array"}{$key}=\@arr;
}
foreach my $key (keys %{$vars{"variable"}}){
        $vars{"variable"}{$key}=$indir."/".$vars{"variable"}{$key};
}

$vars{"variable"}{"out_dir"}=$outdir;
$vars{"variable"}{"report_src_dir"}=$report_src_dir;

## load r_cfg from file
my %r_cfg=%{ load_r_cfg($r_cfg) };

## parse rs_cfg file
my %rs_cfg = %{ parse_json($rs_cfg) };
#print Dumper($f_hash);

## handle result
my @byhand;
mkdir $outdir unless(-d $outdir);
#$rs_hash->{"result_handle"}[0] is "report" dir, as $outdir
traversal_result_handle(\%r_cfg, $rs_cfg{"result_handle"}[0]->{"children"},$outdir);

#write tables.js
write_tables_js(\%r_cfg, $rs_cfg{"tables_js"});
`cp $report_src_dir/*.pdf report` ;

if($report_src_dir eq "/Business/psn_company/t01/public/ScriptManager/lib/report/conventional_report/report_src/noref"){
  `tar -zcf report.tar.gz report/report.html report/images report/static/ report/result/1_RNASeq_Pretreat/FastQC/` ;
}else{
  `tar -zcf report.tar.gz report/report.html report/images report/static/ report/result/02_FastQC/` ;
}
print STDERR "\n[END] Please copy the following files and directories by yourself:\n";
print STDERR join("\n",@byhand),"\n";
################################################
## sub
################################################
# description: parse json file
# parameter: json file
sub parse_json{
	open JSON,$_[0] or die $!;
	my @lines=<JSON>;
	my $json=join('',@lines);
	close JSON;
	return from_json($json);
}

# description: parse r_cfg and return a hash of 
#	chapters and sections that appear in 
#	report
# parameter: r_cfg file
sub load_r_cfg{
	my $r_cfg=$_[0];

	my %tmp=%{ ReadINI ($r_cfg, {allowmultiple=>1,case=>"sensitive"})};
	delete $tmp{"Global"};
	delete $tmp{"Appendixqs"};
	my %r_cfg;
	foreach my $part (keys %tmp){
	        my %ch=%{$tmp{$part}};
	        foreach my $ch (keys %ch){
	                if($ch{$ch}){
	                        map { $r_cfg{$_} =1} (split /,/, $ch{$ch});
	                }
	                $r_cfg{$ch}=1;
	        }
	        $r_cfg{$part}=1;
	}
	return \%r_cfg;
}

# description: traversal result handle part of rs_cfg to handle the analysis result
# parameter: 
# 	children: subdirs of parent
# 	parent: current directory
sub traversal_result_handle{
	my %r_cfg=%{$_[0]};
	my @children=@{$_[1]};
	my $parent=$_[2];
	
	foreach my $child (@children){
        	if((!$child->{"outline_id"} || ($child->{"outline_id"} && $r_cfg{$child->{"outline_id"}}))){
        		my @method=("copy","gzip","xlsx","dexlsx");
        		if(grep { $child->{"handle"}{$_} } @method ){
				my $method = (grep { $child->{"handle"}{$_} } @method )[0];
				map { mkpath($_, 0, 0755) unless -d $_ } (&replace_cfg_var($parent));
        		        my @path=&replace_cfg_var($child->{"handle"}{$method}."\t".$parent."/".$child->{'name'});
        			foreach my $path (@path){
                			my ($from,$to)=split /\t/,$path;
					&{\&{"handle_".$method}}($from,$to,$child->{"is_file"});
        			}
			}elsif($child->{"handle"}{"byhand"}){
        			my $dir=(&replace_cfg_var( $parent ))[0];
        			my @path=&replace_cfg_var( $child->{"name"} );
        			push @byhand,$dir.":\n".join("\n",@path)."\n";
			}
        	}
	        &traversal_result_handle(\%r_cfg, $child->{"children"}, $parent."/".$child->{'name'}) if $child->{"children"};
	}
}

sub handle_copy{
	my $from=$_[0];
	my $to=$_[1];
	my $is_file=$_[2];

	if($is_file){
		`cp $from $to`;
	}else{
               	my $parent=dirname($to);
               	if(!-d $to && basename($from) eq basename($to)){
               		`cp -r $from $parent`;
               	}elsif(!-d $to && basename($from) ne basename($to)){
			my $from_basename=basename($from);
               		`cp -r $from $parent && mv $parent/$from_basename $to`;
               	}
	}
}

sub handle_gzip{
        my $from=$_[0];
        my $to=$_[1];
        my $is_file=$_[2];

	if($is_file){
               	`gzip -c $from > $to` unless -f $to;
	}else{
		`tar zcf $to -C $from .` unless -f $to;
	}
}

sub handle_xlsx{
	my $from=$_[0];
	my $to=$_[1];

        `perl $SCRIPT_PATH->{'Tools-write_excel'} -i $from -o $to` unless -f $to;
}

sub handle_dexlsx{
        my $from=$_[0];
        my $to=$_[1];

        `perl $SCRIPT_PATH->{'Tools-write_excel'} -i $from -o $to -deseq` unless -f $to;
}

# description: collect tables from indir and print in outfile
# parameter:
# 	r_cfg: r_cfg
# 	cfg: tables_js part of rs_cfg
# 	out: output file, default $outdir/static/js/tables.js
sub write_tables_js{
	my %r_cfg=%{$_[0]};
	my @entries=@{$_[1]};

	mkpath("$outdir/static/js", 0, 0755) unless -d "$outdir/static/js";
	open OUT,">$outdir/static/js/tables.js";
	print "[INFO] Writing tables into $outdir/static/js/tables.js...\n";
	my $pdf_info=<<"PDF_INFO";
var tables = function(){ /*
[pdf]
项目名称:
委托单位:
制定日期:

PDF_INFO
	print OUT $pdf_info;

	foreach my $entry (@entries){
	        next unless ($_[0] && $r_cfg{$entry->{"outline_id"}}) || !$_[0];
	        my $str;

		#add head
	        if($entry->{"handle"}{"head"}){
			$str=join("\t", @{ $entry->{"handle"}{"head"}} )."\n";
		}

	        my @files=&replace_cfg_var ($entry->{"handle"}{"source"} );
	        foreach my $file (@files){
	                if($file=~/.gz/ && open TABLE,"gunzip -c $file|"){
	                        last;
	                }elsif(open TABLE,$file){
	                        last;
	                }else{
	                        warn "[WARNING] Can't open $file\n";
        	        }
        	}
        	die "[ERROR] Can't open any file of ".join(", ",@files).".\n" unless fileno TABLE;

        	my $rownum=0;
        	while(<TABLE>){
        	        chomp;
        	        if($entry->{"id"} eq "project_info"){
        	                s/\£¨(\w+.*\w+)\£©/\£¨<i>$1<\/i>\£©/ if /ÎïÖÖÃû/;
        	        }
			#select specified columns
        	        if($entry->{"handle"}{"colnum"}){
        	                my @c=split /\t/;
        	                $str.=join("\t", map { $c[$_] } @{$entry->{"handle"}{"colnum"}} )."\n";
        	        }else{
        	                $str.=$_."\n";
        	        }
			#count row number and stop if rownum is specified
        	        $rownum++;
        	        last if $entry->{"handle"}{"rownum"} && $rownum==$entry->{"handle"}{"rownum"};
        	}
        	close TABLE;
        	print OUT "[".$entry->{"id"}."]\n".$str."\n";
	}

	#write replace obj that will be handle by base.js
	print OUT "[replace_obj]\n";
	foreach my $key (keys %{$vars{"array"}}){
	        print OUT $key."=".join(",",@{$vars{"array"}{$key}})."\n";
	}
	print OUT "*/ };\n";

	close OUT;
}

sub replace_cfg_var{
	my $string=$_[0];

	map {$string=~s/\$$_/$vars{"variable"}{$_}/g if $string=~/\$$_/ } keys %{$vars{"variable"}};
	my @return;
	if($string=~/@/){
		foreach my $key (keys %{$vars{"array"}}){
			if($string=~/\@$key/){
				map {my $s=$string;
					$s=~s/\@$key/$_/g;
					push @return,$s } @{$vars{"array"}{$key}};
			}
		}
	}else{
		push @return,$string;
	}

	return @return;
}

sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -v variable_cfg.ini -r report_src_dir [-i inputdir -o outputdir -r_cfg report_config.ini -rs_cfg report_system_config.json ]
Options:
        -i <dir>		input directory, containing all analysis results, optional, default "./"
        -o <dir>        	output directory, optional, default "./report"
        -v|var_ini <file>	config file with relative path to your usual result storage path, forced
	-r|report_src_dir <dir>	report templete directory, contain static files and configs, forced
	-r_cfg <file>	report config file, optional, default use report_src_dir/config/report_config.ini
	-rs_cfg <file>	report system config file, optional, default use report_src_dir/config/report_system_config.json
        -h|help         help
USAGE
        print $usage;
        exit;
}
