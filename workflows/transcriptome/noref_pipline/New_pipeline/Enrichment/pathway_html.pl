#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($fcolor,$path_db,$dOut,$path);

GetOptions(
				"help|?" =>\&USAGE,
				"c:s"=>\$fcolor,
				"k_db:s"=>\$path_db,
				"p:s"=>\$path,
				"o:s"=>\$dOut,
				) or &USAGE;
&USAGE unless ($fcolor and $path and $dOut );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
$path_db||=$Bin."/PathwayDB/ko";
#$org||="ko";

#my $org_path=$path_db."/Pathway/$org";
my $coord_db=$path_db."/coord_info";
my $html_area=$path_db."/html/area_info";
my $picture_path=$path_db;
my $pathwayTOKO=$path_db."/pathwayToKO";


open COLOR,"$fcolor" or die $!;
my %kegg_color;
my %kegg_gene;
my %color_gene;
while (<COLOR>){
	chomp $_;
	my @lines=split "\t",$_;
	$kegg_color{$lines[1]}{$lines[2]}=1;
	$color_gene{$lines[2]}{$lines[0]}=1;
	$kegg_gene{$lines[1]}{$lines[0]}=1;
}
close COLOR;

open COORD,"$coord_db" or die $!;
my %coord;
while (<COORD>) {
	chomp $_;
	next if($_=~/^$/);
	my @lines=split "\t",$_;
	$coord{$lines[0]}{$lines[3]}{"shape"}=$lines[2];
	map{$coord{$lines[0]}{$lines[3]}{"color"}{$_}=1}keys %{$kegg_color{$lines[1]}};
}
close COORD;

open AREA,"$html_area" or die $!;
my %area;
while (<AREA>) {
	chomp $_;
	my @lines=split "\t",$_;
	$area{$lines[0]}{$lines[3]}{"shape"}=$lines[2];
	$area{$lines[0]}{$lines[3]}{"kegg"}{$lines[1]}=1;
	$area{$lines[0]}{$lines[3]}{"href"}=$lines[4];
}
close AREA;

my $picture_dir=$dOut."/KEGG_Pathway_map";
mkdir $picture_dir unless (-d $picture_dir);

open ENRICH,$path or die $!;

my @pathways=<ENRICH>;
close ENRICH;
foreach my $pathway (@pathways) {
	chomp $pathway;
	$pathway=~s/[a-z]+(\d+)/$1/;
	my $picture=$picture_path."/map$pathway.png";
	open HTML,">$picture_dir/map$pathway.html";
	$pathway="ko".$pathway;
	open TMP,">$dOut/$pathway";
	foreach my $cd (keys %{$coord{$pathway}}) {
		map{print TMP join("\t",$coord{$pathway}{$cd}{"shape"},$cd,$_),"\n"}keys %{$coord{$pathway}{$cd}{"color"}};
	}
	close TMP;
	system("perl $Bin/modify_pic.pl -p $picture -m $dOut/$pathway -o $picture_dir");
	my $html=&creat_html($pathway,\%area,\%kegg_color,\%kegg_gene,\%color_gene);
	print HTML $html,"\n";
	close HTML;
}


sub creat_html{
	my ($path,$area_coord,$kegg_color,$kegg_gene,$color_gene)=@_;
	my $picture=$path.".png";
	$picture=~s/ko/map/;
	my $html_page=<<"HTML";
<html>
<head>
<meta http-equiv=\"content-type\" content=\"text/html; charset=utf-8\">
<title>$path</title>
<style type=\"text/css\">
<!--
area {cursor: pointer;}
-->
</style>
<script type=\"text/javascript\">
<!--
function showInfo(info) {
	obj = document.getElementById(\"result\");
	obj.innerHTML = \"<div style=\'cursor: pointer; position: absolute; right: 5px; color: \#000;\' onclick=\'javascript: document.getElementById(\\\"result\\\").style.display = \\\"none\\\";\' title=\'close\'>X</div>\" + info;
	obj.style.top = document.body.scrollTop;
	obj.style.left = document.body.scrollLeft;
	obj.style.display = \"\";
}
//-->
</script>
</head>
<body>
<map name=\"$path\">
HTML
#	print Dumper($$area_coord{$path});
	foreach my $coord (keys %{$$area_coord{$path}}) {
		my $info=$$area_coord{$path}{$coord};
		my $shape=$info->{"shape"};
		my $href=$info->{"href"};
		$href="http://www.genome.jp/".$href unless($href=~/^http/);
		$html_page.="<area shape='$shape' coords='$coord' href='$href' ";

		my $coord_line.="onmouseover='javascript: showInfo(\"<ul>";
		my %color_kegg;
		foreach my $k (sort keys %{$info->{"kegg"}}) {
			my @colors=keys %{$kegg_color->{$k}};
			foreach my $c (@colors) {
				foreach my $g (keys %{$kegg_gene{$k}}) {
					if (defined $color_gene{$c}{$g}) {
#						print $g,"\n";
						$color_kegg{$c}{$k}{$g}=1;
					}

				}
			}
		}
		foreach my $c (keys %color_kegg) {
			my $xx=$c;
			$xx=~s/\d+//;
			
			$coord_line.="<li style=\\\"color: ".$xx.";\\\"><ul>";
			foreach my $k (keys %{$color_kegg{$c}}) {
				$coord_line.="<li>".$k.": ".join(", ",keys %{$color_kegg{$c}{$k}})."</li>";;
			}
			$coord_line.="</ul></li>"
		}
		$coord_line.="</ul>\");' />\n";
		if (%color_kegg) {
			$html_page.=$coord_line;
		}else{
			$html_page.="/>\n";
		}

	}
	
	

	$html_page.="</map>\n<img src='./".$picture."' usemap='#$path' />\n";
	$html_page.='<div id=\'result\' style=\'position: absolute; width: 50%; border: 1px solid #000; background-color: #fff; filter: alpha(opacity=95); opacity: 0.95; font-size: 12px; padding-right: 20px; display: none;\' onmouseover="javascript: this.style.filter = \'alpha(opacity=100)\'; this.style.opacity = 1;" onmouseout="javascript: this.style.filter = \'alpha(opacity=95)\'; this.style.opacity = 0.95;"></div>';
	$html_page.="</body></html>";
	return $html_page;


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
		-c <file>	gene\\tKO\tcolor
		-p <file>	pathway id
		-o <dir>	out directory

		-h		help

USAGE
	print $usage;
	exit;
}
