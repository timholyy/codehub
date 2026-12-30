#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use XML::Simple;
use REST::Client;
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------

my $dOut="./PathwayDB/ko/";






open PATH,"$dOut/Pathway/ko";
my @pathway=<PATH>;





open TMP,">$dOut/coord_info";

mkdir $dOut."/KGML" unless(-d $dOut."/KGML");
my $redo_count=0;
my %no_kgml=("map01100"=>1,"map01010"=>1,"map01110"=>1,"map01120"=>1,"map01130"=>1,
			"map01060"=>1,"map01061"=>1,"map01062"=>1,"map01063"=>1,"map01064"=>1,
			"map01065"=>1,"map01066"=>1,"map01070"=>1,"map07011"=>1,"map07012"=>1,
			"map07013"=>1,"map07014"=>1,"map07015"=>1,"map07016"=>1,"map07017"=>1,
			"map07018"=>1,"map07019"=>1,"map07020"=>1,"map07021"=>1,"map07023"=>1,
			"map07024"=>1,"map07025"=>1,"map07026"=>1,"map07027"=>1,"map07028"=>1,
			"map07029"=>1,"map07030"=>1,"map07031"=>1,"map07032"=>1,"map07033"=>1,
			"map07034"=>1,"map07035"=>1,"map07036"=>1,"map07037"=>1,"map07038"=>1,
			"map07039"=>1,"map07040"=>1,"map07041"=>1,"map07042"=>1,"map07043"=>1,
			"map07044"=>1,"map07045"=>1,"map07046"=>1,"map07047"=>1,"map07048"=>1,
			"map07049"=>1,"map07050"=>1,"map07051"=>1,"map07052"=>1,"map07053"=>1,
			"map07054"=>1,"map07055"=>1,"map07056"=>1,"map07057"=>1,"map07110"=>1,
			"map07112"=>1,"map07114"=>1,"map07117"=>1,"map07211"=>1,"map07212"=>1,
			"map07213"=>1,"map07214"=>1,"map07215"=>1,"map07216"=>1,"map07217"=>1,
			"map07218"=>1,"map07219"=>1,"map07220"=>1,"map07221"=>1,"map07222"=>1,
			"map07223"=>1,"map07224"=>1,"map07225"=>1,"map07226"=>1,"map07227"=>1,
			"map07228"=>1,"map07229"=>1,"map07230"=>1,"map07231"=>1,"map07232"=>1,
			"map07233"=>1,"map07234"=>1,"map07235"=>1
			);
open TMP1,">coord_info";
foreach my $line (@pathway) {
	my ($path)=$line=~/(map\d+)/;

	my $client = REST::Client->new();
	my $page;
	if (exists $no_kgml{$path}) {
			$path=~s/map/ko/;
			eval{
				#$client = REST::Client->new();
		#		print "process http://rest.kegg.jp/get/$path/kgml\n";
				$client->GET("http://rest.kegg.jp/get/$path/conf");
				$page=$client->responseContent();
			};
			my @contexts=split "\n",$page;
			foreach my $line (@contexts) {
				my @tables=split "\t",$line;
				next unless($tables[1] =~/K\d{5}/);
				$tables[0]=~s/\(|\)//g;
				my @info=split /\s+/,$tables[0];
				my @orthlogs=$tables[1]=~/(K\d{5})/g;
				my $coord=$info[1];
				$coord.=",".$info[2] if($info[0] eq "rect");
				$info[0]="poly" if($info[0] eq "line");
				map{print TMP1 $path,"\t",$_,"\t",$info[0],"\t",$coord,"\n"}@orthlogs;
			
			}
			next;
	}
	$path=~s/map/ko/;
#	next if($path eq 'map01100' );
#	next if($path eq 'ko01010' );
#	next if($path eq 'map01110' );
#	next if($path eq 'map01120' );
#	next if($path eq 'map01130' );

	my $kgml_coord=&pass_path_kgml($path,$dOut."/KGML/$path");
	print $path,"\n" if(!defined $path);
	print TMP $kgml_coord;

}








#my $xml=XMLin("/home/R01/bin/tools/KEGG_HTML/Test/PathwayDB/ko/KGML/ko01200",KeyAttr => "id");
##print Dumper($xml);
##my %xml=%$xml;
##die;
#foreach my $id (keys %{$$xml{"entry"}}) {
#	next unless($xml->{"entry"}->{$id}->{"type"} eq "ortholog");
#	print $id,"\n" unless(defined $xml->{"entry"}->{$id}->{"name"});
##	print Dumper($xml->{"entry"}->{$id});
#	my @kegg=$xml->{"entry"}->{$id}->{"name"}=~/K\d{5}/g;
#	
#	my @graphics;
#	if (ref $xml->{"entry"}->{$id}->{"graphics"} eq "ARRAY") {
#		@graphics=@{$xml->{"entry"}->{$id}->{"graphics"}};
#	}elsif(ref $xml->{"entry"}->{$id}->{"graphics"} eq "HSAH"){
#		unshift @graphics,$xml->{"entry"}->{$id}->{"graphics"};
#	}
#		
#	foreach my $p (@graphics) {
#		my $coord='';
#		if ($p->{"type"} eq "rectangle") {
#			$coord=join(",",$p->{"x"},
#				$p->{"y"},
#				$p->{"width"},
#				$p->{"height"},);
#
#		}elsif ($p->{"type"} eq "line") {
#			$coord=$p->{"coords"};
#		}
#		map{print $_,"\t",$p->{"type"},"\t",$coord,"\n"}@kegg;
#	}
#		
#		
#}



sub pass_path_kgml{
	my ($kid,$file)=@_;
	if(! -s $file){print $file,"\n";return '';}
	my $xml=XMLin($file,KeyAttr => "id");
	#print Dumper($xml);
	#my %xml=%$xml;
	#die;
	my $result;
	foreach my $id (keys %{$$xml{"entry"}}) {
		next unless($xml->{"entry"}->{$id}->{"type"} eq "ortholog");
	#	print Dumper($xml->{"entry"}->{$id});
		my @kegg=$xml->{"entry"}->{$id}->{"name"}=~/K\d{5}/g;
		my @graphics;
		if (ref $xml->{"entry"}->{$id}->{"graphics"} eq "ARRAY") {
			@graphics=@{$xml->{"entry"}->{$id}->{"graphics"}};
		}elsif(ref $xml->{"entry"}->{$id}->{"graphics"} eq "HASH"){
			unshift @graphics,$xml->{"entry"}->{$id}->{"graphics"};
		}else{
			print $id,"no\n";

		}
			
		foreach my $p (@graphics) {
			my $coord='';
			if ($p->{"type"} eq "rectangle") {
				$p->{"type"}="rect";
				$coord=join(",",$p->{"x"}-($p->{"width"}-int($p->{"width"}/2)),
					$p->{"y"}-($p->{"height"}-int($p->{"height"}/2)),
					$p->{"x"}+int($p->{"width"}/2),
					$p->{"y"}+int($p->{"height"}/2),);

			}elsif ($p->{"type"} eq "line") {
				$coord=$p->{"coords"};
				$p->{"type"} = "poly";
			}
			map{$result.= join("",$kid,"\t",$_,"\t",$p->{"type"},"\t",$coord,"\n")}@kegg;
		}
	}
	return $result
}
sub pass_path_page{
	my $id=shift;
	$id=~s/map/ko/;
	my @lines=split "\n",shift @_;
	if ($lines[-1] !~/<\/html>/) {
		print STDERR "Warning: The page for pathway:$id is not end with </html> ,pleace check!"
	}
	my %info;
	foreach my $line (@lines) {
#		print $line,"\n";
		next unless($line=~/^<area shape=/ or $line=~/^<img src=/);
		if ($line=~/^<img/) {
			($info{"img"})=$line=~/<img src=\"(\S+)\"/;
			$info{"img"}="http://www.kegg.jp/".$info{"img"};
			next;
		}
		my @elements=$line=~/shape=(\S+)\s+coords=(\S+)\s+href=\"(.+?)\"/;
		if (scalar(@elements) < 3 ) {
			print STDERR "Warning:In path $id,line $line didnt match the pattern!!\n";
			next;
		}
		if ($elements[2]=~/K\d{5}/) {
			my @KOs=$elements[2]=~/(K\d{5})/g;
			map {$info{"coords"}{$_}{$elements[1]}=1;$info{"element"}.=join("\t",$id,$elements[0],$_,$elements[1])."\n";}@KOs;
			

		}
#		print join("\t",$id,@elements)."\n";
	}
	return %info;
}


#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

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
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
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
		-i1 <file>	read 1 file,fastq format,forced

		-i2 <file>	read 2 file,fastq format,forced

		-h		help

USAGE
	print $usage;
	exit;
}
