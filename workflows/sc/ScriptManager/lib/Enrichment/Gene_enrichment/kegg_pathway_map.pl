#/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
my $BEGIN_TIME=time();
my $version="1.0.0";

######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($kegg,$dOut,$path_db,$title);
GetOptions(
		"help|?" =>\&USAGE,
                "kegg:s" =>\$kegg,
                "k_db:s"=>\$path_db,
                "title:s"=>\$title,
                "o:s"=>\$dOut,
                ) or &USAGE;
&USAGE unless (-f $kegg );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$dOut||="./";
$title||="Enrichment Result";
mkdir $dOut unless (-d $dOut  ) ;
my $tmp=$dOut."/".$title."_TMP";
print $tmp;
mkdir $tmp unless (-d $tmp) ;

$path_db||=$Bin."/PathwayDB/ko";

`less -S $kegg|cut -f11|sed '1d'|sed 's/;/\\n/g'|sed 's/|/)\\t/;s/)\$/\\tred/;/^-\$/d' > $tmp/kegg_color_red `;
`less -S $kegg|cut -f12|sed '1d'|sed 's/;/\\n/g'|sed 's/|/)\\t/;s/)\$/\\tgreen1/;/^-\$/d' > $tmp/kegg_color_green `;
`cat $tmp/kegg_color_green $tmp/kegg_color_red > $tmp/kegg_color `;


`cp $Bin/html_head $dOut/$title.KEGG_enrichment_map.html`;
open HTML, ">>$dOut/$title.KEGG_enrichment_map.html";
	
print HTML &kegg_index_html("$kegg","updown");

`cut -f 1 $kegg |sed '1d' > $tmp/pathway`;

my $kegg_html_command="perl $Bin/pathway_html.pl -p $tmp/pathway -k_db $path_db -c $tmp/kegg_color -o $tmp/";
print $kegg_html_command,"\n";
system($kegg_html_command);

print "cp -r $tmp/KEGG_Pathway_map/ $dOut\n";
system("cp -r $tmp/KEGG_Pathway_map/ $dOut/$title.KEGG_Pathway_map && [[ -d $tmp ]] && rm -rf $tmp ");

sub kegg_index_html{
	my ($enrich_file,$type)=@_;
	my $html="<table><caption style='font-weight: 900;'>$title</caption>\n";
	open EN,$enrich_file or die $!;
	while (<EN>) {
		chomp $_;
		next if($_=~/^\s*$/);
		my @lines=split "\t",$_;
		if ($type eq "updown") {
			pop @lines;#pop @lines;
		}else{
			pop @lines;
		}
		if ($_=~/^(Category)/||$_=~/^(PathwayID)/) {
			$html.="<tr><th>".join("</th><th>",@lines)."</th></tr>\n";
			next;
		}
#		print $_,"\n";
		my $mapid=$lines[0];
		$mapid=~s/^\D+/map/;
		$lines[1]="<a href='$title.KEGG_Pathway_map/$mapid.html' title='click to view map'>".$lines[1];
		$html.="<tr><td>".join("</td><td>",@lines)."</td></tr>\n";

	}
	close EN;
	$html.="</table>\n</body></html>\n";
	return $html;

}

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
	#��ȡ�ַ������еķ��򻥲����У����ַ�����ʽ���ء�ATTCCC->GGGAAT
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
Program Date:	2022.09.21
 Description:	
       Usage:
		Options:
		-kegg <file>	kegg_result
		-k_db <dir>	pathway dir
		-o <dir>	out directory
		-h		help

USAGE
	print $usage;
	exit;
}
