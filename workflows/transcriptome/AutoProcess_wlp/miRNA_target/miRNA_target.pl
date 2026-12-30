#!/usr/bin/perl -w
use strict;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use Getopt::Long;
use Tie::File;

my ($Kind,$miRNA,$circRNA,$list_file,$Mlist_file,$dir_circRNA_miRNA,$Project_ID,$linux_sys,$sys_tmp);
GetOptions(
                "K=s"=>\$Kind,
                "S=s"=>\$miRNA,
                "T=s"=>\$circRNA,
                "L=s"=>\$list_file,
                "LM=s"=>\$Mlist_file,
                "OD=s"=>\$dir_circRNA_miRNA,
				
                "P=s"=>\$Project_ID,
                "IP=s"=>\$linux_sys,
                "TEST=s"=>\$sys_tmp

            );



my $usage=<<"USAGE";
	Usage:
	$0 -K <Kind> -S <miRNA> -T <target.fa> -L <list_file> -LM <miRNA_list_file> -OD <dir_circRNA_miRNA> [ -P <Project_ID> -IP <linux_sys> ]
		<-K> Plant or Animal
		<-S> miRNA.fa
		<-T> target.fa
		<-L> DEtarget_list, optional
		<-LM> miRNA_list, optional
		<-OD> target_miRNA

		<-P> Project_ID, default: test
		<-IP> 240,YZ1 or YZ2, default: YZ1

		<-TEST> default:Y, give N if U had miRanda or poRobot and just test other step 
USAGE

die $usage unless($Kind and $miRNA and $circRNA and $dir_circRNA_miRNA);
$list_file=$list_file||"-";
$Mlist_file=$Mlist_file||"-";
# $list_file
# $Mlist_file
$Project_ID=$Project_ID||"Test";
$linux_sys=$linux_sys||"YZ1";


#------------------- circRNA perl script ------------------------------------
my ($head_miRNA_target,$awk_target_choosemiRNA,$awk_target_chooseTarget);
if($linux_sys eq "YZ1"){
	$head_miRNA_target="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/miRNA_target_head";
	$awk_target_choosemiRNA="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/target_list1.awk";
	$awk_target_chooseTarget="/YZGROUP/personalbio/transcriptome/work/wanglp/bin/circRNA_201901/test/SH/SUB_circRNA_findcirc/target_list2.awk";
}
if($linux_sys eq "240"){
	$head_miRNA_target="/home/R05/bin/miRNA/201901/script/miRNA_target_head";
	$awk_target_choosemiRNA="/home/R05/bin/miRNA/201901/script/target_list1.awk";
	$awk_target_chooseTarget="/home/R05/bin/miRNA/201901/script/target_list2.awk";

}
if($linux_sys eq "YZ2"){
	$head_miRNA_target="$Bin/miRNA_target_head";
	$awk_target_choosemiRNA="$Bin/target_list1.awk";
	$awk_target_chooseTarget="$Bin/target_list2.awk";

}


#=====================================================================
#                     Main
#=====================================================================
#------------------- target predict ------------------------------------
&OutDir($dir_circRNA_miRNA);
print "$dir_circRNA_miRNA\n";
my $tmp_command="\n";

if($Kind eq "Plant"){
	$tmp_command.="cd $dir_circRNA_miRNA && psRobot_tar -s $miRNA -t $circRNA -o detail_target.txt\n\n";
	$tmp_command.="gzip $dir_circRNA_miRNA/detail_target.txt\n\n";
	$tmp_command.="gunzip -dc $dir_circRNA_miRNA/detail_target.txt.gz|grep '>' | sed 's/>//g' |sed 's/ .*\\t/\\t/g'|sed 's/ .*//g'|cat $head_miRNA_target - |gzip > $dir_circRNA_miRNA/miRNA_target.txt.gz\n\n";
}
if($Kind eq "Animal"){
	$tmp_command.="miranda $miRNA $circRNA -strict -quiet |gzip > $dir_circRNA_miRNA/detail_target.txt.gz\n\n";
	$tmp_command.="gunzip -dc $dir_circRNA_miRNA/detail_target.txt.gz | grep '>>' | sed 's/>>//g'|cut -f 1,2 |cat $head_miRNA_target - | gzip > $dir_circRNA_miRNA/miRNA_target.txt.gz\n\n";
}

my %tmp_cmd;
my $tmp_cmd;
if(($Mlist_file ne "-")and($Mlist_file ne "None")and($Mlist_file ne "none")and($Mlist_file ne "NONE")){
	$tmp_cmd=&LIST_FILE($Mlist_file,\%tmp_cmd,"miRNA");
	%tmp_cmd=%{$tmp_cmd};
}

$tmp_cmd=&LIST_FILE($list_file,\%tmp_cmd,"Target") if($list_file ne "-");
%tmp_cmd=%{$tmp_cmd};

foreach my $name (keys %tmp_cmd) {
	$tmp_command.="gunzip -dc $dir_circRNA_miRNA/miRNA_target.txt.gz ";
	foreach my $tmp (keys %{$tmp_cmd{$name}}) {
		$tmp_command.="$tmp";
	}
	$tmp_command.=" > $dir_circRNA_miRNA/$name.miRNA_target.txt\n\n";
}



&OutDir("$dir_circRNA_miRNA/SH");
print "$dir_circRNA_miRNA/SH\n";
open R,">$dir_circRNA_miRNA/SH/$Project_ID.tmp_Target.sh";
print R "$tmp_command\n";
close R;

open R,">$dir_circRNA_miRNA/SH/$Project_ID.Target.sh";
print R "sh $dir_circRNA_miRNA/SH/$Project_ID.tmp_Target.sh";
close R;

=cut
if($list_file ne "-"){
	open F,"$list_file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my ($name,$file_list)=split("\t",$_);
		$tmp_command.="gunzip -dc $dir_circRNA_miRNA/miRNA_target.txt.gz | awk -f $awk_target_chooseTarget $file_list - > $dir_circRNA_miRNA/$name.miRNA_target.txt\n";
	}
	close F;
}
=cut

#------------------- sub Function ------------------------------------

sub OutDir{
	my $out_dir=$_[0];
	my $sys;
	if(-e $out_dir){
	#	$sys="rm -r $out_dir";
	}
	$sys.="\n mkdir -p $out_dir";
	unless(-e $out_dir){system($sys)};
}

sub LIST_FILE{
	my $list_file=$_[0];
	my %tmp_cmd=%{$_[1]};
	my $type=$_[2];

	open F,"$list_file";
	while (<F>) {
		next if(/^\#/);
		next unless(/\S/);
		chomp;
		my $tmp_command;
		my ($name,$file_list)=split("\t",$_);
	#	tie my @array, 'Tie::File', $file_list or die "$!";
	#	unless(@array){
	#		print "[ SKIP ]$file_list is empty\n\n";
	#		next;
	#	}

		$tmp_command.=" | awk -f $awk_target_choosemiRNA $file_list -" if($type eq "miRNA");
		$tmp_command.=" | awk -f $awk_target_chooseTarget $file_list -" if($type eq "Target");
		$tmp_cmd{$name}{$tmp_command}=1;
	}
	close F;
	return(\%tmp_cmd);
}


