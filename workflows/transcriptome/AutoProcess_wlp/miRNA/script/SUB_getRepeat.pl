#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;

my ($dir_arf,$dir_config,$dir_repeat,$repeat);
my ($Project_ID,$linux_sys);
GetOptions(
                "ID=s"=>\$dir_arf,
                "CD=s"=>\$dir_config,
                "OD=s"=>\$dir_repeat,
                "DB=s"=>\$repeat,

                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys
            );



my $usage=<<"USAGE";
	Usage:
	$0 -ID <dir_arf> -CD <dir_config> -OD <dir_repeat> -DB <repeat> -P <Project_ID> -IP <linux_sys>
		<-ID> dir for sample.arf
		<-CD> dir for config
		<-OD> out for repeat
		<-DB> gga_repeat.database

		<-P> Project_ID
		<-IP> 240,YZ1 or YZ2
USAGE

die $usage unless($dir_arf and $dir_config and $dir_repeat and $repeat);
#my $piRBase="/home/R05/Database/piRNA/piRBase/gallus/piR_GalGal5.database";

$linux_sys=$linux_sys||"240";

#------------------- script ------------------------------------
my ($dir_smallscript);
if($linux_sys eq "240"){
	$dir_smallscript="/home/R05/bin/miRNA/201901/script";
}
if($linux_sys eq "YZ2"){
	$dir_smallscript="$Bin";
}

#=====================================================================
#                     Main
#=====================================================================
my $tmp_command="\n";

my $name_list=&NAME_LIST("$dir_config/config");
my %name_list=%{$name_list};
foreach my $name (sort(keys %name_list)) {
	#out: $name_repeat_annotation.txt,$name_repeat_type_unique.summary,$name_repeat_type_total.summary
	$tmp_command.="perl $dir_smallscript/sRNA_repeat_annotation.pl $dir_arf/$name.arf $repeat $dir_repeat/$name \n\n";

	$tmp_command.="Rscript $dir_smallscript/sRNA_plot_repeat_type_distribution.R $dir_repeat/$name\_repeat_type_unique.summary $dir_repeat/$name\_unique \n\n";

	$tmp_command.="Rscript $dir_smallscript/sRNA_plot_repeat_type_distribution.R $dir_repeat/$name\_repeat_type_total.summary $dir_repeat/$name\_total \n\n";
}
close R;

$tmp_command.="cat $dir_repeat/*_repeat_annotation.txt > $dir_repeat/repeat_annotation.txt\n\n";
$tmp_command.="cut -f 1 $dir_repeat/repeat_annotation.txt > $dir_repeat/used_id\n\n";


&OutDir("$dir_repeat/SH");
open R,">$dir_repeat/SH/$Project_ID.tmp_getRepeat.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_repeat/SH/$Project_ID.getRepeat.sh";
print R "sh $dir_repeat/SH/$Project_ID.tmp_getRepeat.sh";
close R;

#------------------- sub Function ------------------------------------
sub NAME_LIST{
	my $file=$_[0];

	my %name_list;
	open F,"$file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($name)=(split(/\t/,$_))[0];
		$name_list{$name}=1;
	}
	close F;
	return(\%name_list);
}

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system($sys)};
}


