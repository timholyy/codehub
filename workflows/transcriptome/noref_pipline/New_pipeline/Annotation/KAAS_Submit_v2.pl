#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use LWP::UserAgent;  
use LWP::Simple;  
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fIn,$fOut,$mail,$org,$job,$seqtype);

GetOptions(
				"help|?" =>\&USAGE,
				"o:s"=>\$fOut,
				"seq:s"=>\$fIn,
				"seqType:s"=>\$seqtype,
				"mail:s"=>\$mail,
				"org:s"=>\$org,
				"key:s"=>\$job,
				) or &USAGE;
&USAGE unless ($fIn and $fOut and $mail);
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$seqtype||="nucl";
open (IN,$fIn) or die $!;
my @prot=<IN>;
#$/=">";
$job.=&GetTime();
my $sequence=join "",@prot;  
our $kegg_interation=0;
my $ko=&kaas("http://www.genome.jp/kaas-bin/kaas_main",$sequence,$mail,$org,$job,$seqtype);
open (OUT,">$fOut") or die $!;
print OUT $ko;

close IN;
close OUT;

#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################


sub kaas{
	my ($url,$sequence,$mail,$org,$job,$seqtype)=@_;
	return "kaas post or get failed,interation is more than 30 " if($kegg_interation > 30);
	my $browser=LWP::UserAgent->new; 
	print  "Start post\n";
	my $response="";
	if ($seqtype eq "prot") {
		$response=$browser->post($url,["prog"=>"GHOSTX",'uptype'=>"q_text","text"=>$sequence,"qname"=>$job,"mail"=>$mail,"dbmode"=>'manual',"org_list"=>$org,"way"=>"b","mode"=>"compute",]);  
	}elsif ($seqtype eq "nucl") {
		$response=$browser->post($url,["continue"=>1,"prog"=>"BLAST",'uptype'=>"q_text","text"=>$sequence,"peptide1"=>"n","qname"=>$job,"mail"=>$mail,"dbmode"=>'manual',"org_list"=>$org,"way"=>"b","mode"=>"compute",]);  
	}else{
		print "Unkown sequence type !    nucl for dna sequence , prot for protein sequence ";
	}
	my $ko;
	print  "Finish post\n";
	if($response->is_success){  
		print  "post success\n";
		my $xx=$response->content;
		print $xx,"\n";
		my @contents=split "\n",$xx;
		my $t=0;
		foreach my $line (@contents) {
			$t=1 if ($line=~/Automatic Annotation Server Ver/);
		}
		unless ($t) {
			print  "post did not successs,will try again half hour later\n";
			sleep 600;
			$kegg_interation++;
			$ko=&kaas($url,$sequence,$mail,$org,$job,$seqtype);
		}
	}else{  
		print "post did not successs,will try again half hour later\n";
		sleep 600;
		$kegg_interation++;
		$ko=&kaas($url,$sequence,$mail,$org,$job,$seqtype);
	}
	print "looking for kaas job id\n";
	my $user_url="http://www.genome.jp/kaas-bin/kaas_main?mode=user&mail=$mail";
	my $kaas_job=&kaas_get($user_url,$job);  
	print $kaas_job,"\n";
	my $ko_url="http://www.genome.jp/tools/kaas/files/dl/$kaas_job/query.ko";
	until ($ko) {
		$ko=get $ko_url;
	}
	return $ko;

}

sub kaas_get{
	my ($url,$key)=@_;
	my $content=get $url;  
	my $kaas_job;
	unless (defined $content) {
		print "can not get $url ,will try again 10 min later ";
		sleep 600;
		$kegg_interation++;
		$kaas_job=&kaas_get($url,$key);
	}
	my @lines=split "\n",$content;
	for (my $i=0;$i<@lines ;$i++) {
		next unless($lines[$i]=~/$key/);
		($kaas_job)=$lines[$i-2]=~/id=(\d+)/;
		my ($statue)=$lines[$i+2]=~/(\w+)$/;
		print $statue,"\t",`date`,"\n";
		if ($statue eq "failed") {
			die "kaas analysis failed ,connect shenl for help";
		}elsif ($statue eq "computing") {
			sleep 600;
			$kegg_interation++;
			$kaas_job=&kaas_get($url,$key);
		}elsif ($statue eq "complete") {
			return $kaas_job;
		}
		return $kaas_job;

	}
}


sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d_%02d_%02d_%02d_%02d_%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-seq <file>	input file,fasta format, must be protein sequence, forced

		-seqType <string> sequence type , prot or nucl ,defualt is nucl

		-key <string>	keywords for the job ,

		-mail <file>	email for results ,one email only do one job at the same time;

		-org <file>	    organism dataset ,can use find in kaas;

		-o <file>		output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
