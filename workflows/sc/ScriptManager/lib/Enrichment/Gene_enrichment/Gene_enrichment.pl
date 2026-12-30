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
my ($anno,$list,$org,$path_db,$dOut,$up,$down);
my ($pairwise,$up_color,$down_color,$list_color,$list_head,$list_col)=("","red","green1","blue1","List",1);
GetOptions(
				"help|?" =>\&USAGE,
				"Annotation:s"=>\$anno,
				"title:s"=>\$pairwise,
				"l:s"=>\$list,
				"up:s"=>\$up,
				"down:s"=>\$down,
				"org:s"=>\$org,
				"k_db:s"=>\$path_db,
				"o:s"=>\$dOut,
				"up_color:s"=>\$up_color,
				"down_color:s"=>\$down_color,
				"list_color:s"=>\$list_color,
				"list_head:s"=>\$list_head,
				"list_col:s"=>\$list_col,
				) or &USAGE;
&USAGE unless (-f $anno and ( $list ||  $up ||  $down) );
if(defined $list &&($up||$down)){
	print "-up -down cant use with -l,they are for different analysis\n";
	&USAGE;


}
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
$dOut||="./";
mkdir $dOut unless (-d $dOut  ) ;
my $tmp=$dOut."/TMP";
mkdir $tmp unless (-d $tmp  ) ;


my %annotation=&Get_Annotation($anno);

my %list_hash=&process_list($list,\%annotation,$list_col);
my %up_hash=&process_list($up,\%annotation,$list_col);
my %down_hash=&process_list($down,\%annotation,$list_col);

if (! defined $list) {
	%list_hash=(%up_hash,%down_hash);
}


$list||="";
$up||="";
$down||="";

#################KEGG enrichment#####################
$path_db||=$Bin."/PathwayDB/ko";
$org||="ko";

#print Dumper(\%list_hash);
open LIST,">$tmp/kegg_list";
map {print LIST $_,"\n"}keys %list_hash;
close LIST;

open KEGG,">$tmp/kegg_ann";
map{print KEGG $_,"\t",$annotation{"KEGG"}{$_},"\n"}keys %{$annotation{"KEGG"}};
close KEGG;


my $kegg_enrichment_command="perl $Bin/kegg_enrich.pl -bg $tmp/kegg_ann -l $tmp/kegg_list -o $tmp -org $org -k_db $path_db -title $pairwise";
print $kegg_enrichment_command,"\n";
system($kegg_enrichment_command);

print "cp $tmp/";

open COLOR,">$tmp/kegg_color";

`cp $Bin/html_head $dOut/KEGG_enrichment_map.html`;
open HTML,">>$dOut/KEGG_enrichment_map.html";

if (-f $up || -f $down) {
	open KENRICH,"$tmp/kegg_step2" or die $!;
	open KOUT,">$dOut/KEGG_enrichment.xls";
	print KOUT join("\t","PathwayID","Pathway","Level1","Level2","Up_number","Down_number","DEG_number","total_number","Pvalue","FDR","Up_gene","Down_gene","URL"),"\n";
	while (<KENRICH>) {
		chomp $_;
		next if($_=~/^pathwayID/);
		my @lines=split "\t",$_;
		my ($up_sum,$down_sum,$up_gene,$down_gene,$up_ko,$down_ko)=&add_updown($lines[-1],\%up_hash,\%down_hash);
		my $path=$lines[0];$path=~s/\D+/ko/;
		my $url=`perl $Bin/GetMapPNG.pl -up $up_ko -down $down_ko -o $tmp -ko $path`;
		chomp($url);
		print KOUT join("\t",@lines[0,1,2,3],$up_sum,$down_sum,@lines[4,5,6,7],$up_gene,$down_gene,$url),"\n";
#		print KOUT join("\t",@lines[0,1,2,3],$up_sum,$down_sum,@lines[4,5,6,7],$up_gene,$down_gene,$up_ko,$down_ko,$url),"\n";
	}
	close KENRICH;close KOUT;
	
	print HTML &kegg_index_html("$dOut/KEGG_enrichment.xls","updown");
	
	map{my $name="";if(defined $annotation{"Name"}{$_}){$name="(".$annotation{"Name"}{$_}.")";};print COLOR $_,$name,"\t",$annotation{"KEGG"}{$_},"\t",$up_color,"\n" if(defined $annotation{"KEGG"}{$_})}keys %up_hash;
	map{my $name="";if(defined $annotation{"Name"}{$_}){$name="(".$annotation{"Name"}{$_}.")";};print COLOR $_,$name,"\t",$annotation{"KEGG"}{$_},"\t",$down_color,"\n" if(defined $annotation{"KEGG"}{$_})}keys %down_hash;

	
}else{
#	system("sed 's/\\tlist\\t/$list_head/' $tmp/kegg_step2 > $dOut/KEGG_enrichment.xls");
	
	open KENRICH,"$tmp/kegg_step2" or die $!;
	open KOUT,">$dOut/KEGG_enrichment.xls";
	print KOUT join("\t","PathwayID","Pathway","Level1","Level2","list_number","total_number","Pvalue","FDR","Gene","URL"),"\n";
	while (<KENRICH>) {
		chomp $_;
		next if($_=~/^pathwayID/);
		my @lines=split "\t",$_;
		my (undef,undef,$up_gene,undef,$up_ko,undef)=&add_updown($lines[-1],\%list_hash);
		my $path=$lines[0];$path=~s/\D+/ko/;
		my $url=`perl $Bin/GetMapPNG.pl -up $up_ko  -o $tmp -ko $path`;
		chomp($url);
		print KOUT join("\t",@lines[0,1,2,3,4,5,6,7],$up_gene,$url),"\n";
	}
	close KENRICH;close KOUT;
	print HTML &kegg_index_html("$dOut/KEGG_enrichment.xls","list");

	map{my $name="";if(defined $annotation{"Name"}{$_}){$name="(".$annotation{"Name"}{$_}.")";};print COLOR $_,$name,"\t",$annotation{"KEGG"}{$_},"\t",$list_color,"\n" if(defined $annotation{"KEGG"}{$_})}keys %list_hash;
}

close COLOR;

`cut -f 1 $dOut/KEGG_enrichment.xls |sed '1d' > $tmp/pathway`;

my $kegg_html_command="perl $Bin/pathway_html.pl -p $tmp/pathway -k_db $path_db -c $tmp/kegg_color -o $tmp/";
print $kegg_html_command,"\n";
system($kegg_html_command);


print "cp -r $tmp/KEGG_Pathway_map/ $dOut\n";
system("cp -r $tmp/KEGG_Pathway_map/ $dOut");


my $kegg_barplot_command="Rscript $Bin/kegg_pvalue_barplot.r $dOut/KEGG_enrichment.xls $dOut/";
print $kegg_barplot_command,"\n";
system($kegg_barplot_command);

#####################################################################################


###################################GO enrichment#############################
my $topgo_prepare_command='grep "GO:" '.$anno.' |perl -ne \'chomp $_;@a=split "\t",$_;@b=$_=~/(GO:\d{7})/g;print $a[0],"\t",join(",",@b),"\n"\' '." > $tmp/topGO.anno";
`$topgo_prepare_command`;
print $topgo_prepare_command,"\n";
$topgo_prepare_command="cat $up $list $down |cut -f $list_col|awk 'FNR==NR{a[\$1]=1}FNR<NR{if(a[\$1])print}' - $tmp/topGO.anno|grep \"GO:\" |cut -f 1 > $tmp/deg_with_go";
`$topgo_prepare_command`;
print $topgo_prepare_command,"\n";

my $topgo_command="Rscript $Bin/topGO.r $tmp/topGO.anno $tmp/deg_with_go $tmp/ $pairwise ";
print $topgo_command,"\n";
system($topgo_command);

if (-f $up ||-f $down) {
	open GONRICH,"$tmp/topGO_GenTable.tsv" or die $!;
	open GOUT,">$dOut/GO_enrichment.xls";
	print GOUT join("\t","Category","GO.ID","Term","Up","Down","DEG","Total","Pvalue","FDR","Up_Gene","Down_Gene"),"\n";
	while (<GONRICH>) {
		chomp $_;
		next if($_=~/\tGO.ID\t/);
		my @lines=split "\t",$_;
		my ($up_sum,$down_sum,$up_gene,$down_gene)=&add_updown($lines[7],\%up_hash,\%down_hash);
		print GOUT join("\t",@lines[0,1,2],$up_sum,$down_sum,@lines[3,4,5,6],$up_gene,$down_gene),"\n";
	}
	close GONRICH;
}else{
#	system("sed 's/\\tlist\\t/$list_head/' $tmp/topGO_GenTable.tsv > $dOut/GO_enrichment.xls");
	open GONRICH,"$tmp/topGO_GenTable.tsv" or die $!;
	open GOUT,">$dOut/GO_enrichment.xls";
	print GOUT join("\t","Category","GO.ID","Term","list","Total","Pvalue","FDR","Gene"),"\n";
	while (<GONRICH>) {
		chomp $_;
		next if($_=~/\tGO.ID\t/);
		my @lines=split "\t",$_;
		my (undef,undef,$up_gene,undef)=&add_updown($lines[7],\%list_hash);
		print GOUT join("\t",@lines[0,1,2,3,4,5,6],$up_gene),"\n";
	}
	close GONRICH;

}

print "cp $tmp/topGO_BP_top10.p* $tmp/topGO_MF_top10.p* $tmp/topGO_CC_top10.p* $dOut\n";
system("cp $tmp/topGO_BP_top10.p* $tmp/topGO_MF_top10.p* $tmp/topGO_CC_top10.p* $dOut");


my $go_barplot_command="Rscript $Bin/go_pvalue_barplot.r $dOut/GO_enrichment.xls $dOut/";
print $go_barplot_command,"\n";
system($go_barplot_command);

print "cp -r $tmp/*richfactor* $dOut\n";
system("cp -r $tmp/*richfactor* $dOut");

############################################################################################
sub kegg_index_html{
	my ($enrich_file,$type)=@_;
	my $html="<table><caption style='font-weight: 900;'>1. CK-VS-TSG</caption>\n";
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
		$lines[1]="<a href='KEGG_Pathway_map/$mapid.html' title='click to view map'>".$lines[1];
		$html.="<tr><td>".join("</td><td>",@lines)."</td></tr>\n";

	}
	close EN;
	$html.="</table>\n</body></html>\n";
	return $html;

}
sub process_list{
	if (! $_[0]) {
		return ();
	}
	my %anno=%{$_[1]};
	my $col=defined $_[2] ? $_[2]-1 : 0;
	open TMP,$_[0] or die $!;
	my %hash;
	while (<TMP>) {
		chomp $_;
		next if($_=~/^$/);
		next if(($.==1&&$_=~/^ID\t/)||$_=~/^Gene_id/i || $_=~/^name/i);
		my $id=(split "\t",$_)[$col];
		$hash{$id}{"Name"}=$id;
		$hash{$id}{"KEGG"}=$anno{"KEGG"}{$id} if(defined $anno{"KEGG"}{$id});
		if (defined $anno{"Name"}{$id}) {
			$hash{$id}{"Name"}.="(".$anno{"Name"}{$id}.")";
		}
	}
	close TMP;
	return %hash;
}


sub add_updown{
	my @genes=split ";",shift @_;
	my %up=%{$_[0]};
	my %down=%{$_[1]} if defined $_[1];
	my @up_genes;
	my @down_genes;
	my %up_ko;
	my %down_ko;
	foreach my $xx (@genes) {
		if (exists $up{$xx} && exists $down{$xx}) {
			die "gene:$xx is both in up and down\n";
		}
		if(exists $up{$xx}){
			push @up_genes,$up{$xx}{"Name"};
			$up_ko{$up{$xx}{"KEGG"}}=1 if defined $up{$xx}{"KEGG"};
		}
		if (exists $down{$xx}) {
			push @down_genes,$down{$xx}{"Name"};
#			print Dumper($down{$xx}),"\n";
			$down_ko{$down{$xx}{"KEGG"}}=1 if defined $down{$xx}{"KEGG"};
		}
		if (!exists $down{$xx} && !$up{$xx}) {
			print $xx,"\n";die;
		}
	}
#	print Dumper(\%down_ko);die;
	return (scalar(@up_genes),scalar(@down_genes),join(",",@up_genes)||"-",join(",",@down_genes)||"-",join(",",keys %up_ko)||"-",join(",",keys %down_ko)||"-");
}


sub Get_Annotation{
	my $infile=shift @_;
	my %hash;
	open ANNO,$infile or die $!;
	my $head=<ANNO>;
	chomp $head;
	my @heads=split "\t",$head;
	foreach my $i (0..$#heads){
		if($heads[$i] eq "KO"){
			$heads[$i]="KEGG";
		}
		if ($heads[$i] =~/^name/i||$heads[$i]=~/^symbol/i) {
			$heads[$i]="Name";
		}
	}
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		for (my $i=1;$i < @heads ;$i++) {
			print $i,"\t",$heads[$i],"\t",$_,"\n" if !defined $lines[$i];
			$hash{$heads[$i]}{$lines[0]}=$lines[$i] unless($lines[$i] eq '-' ||  $lines[$i] eq '');
		}
	}
	close ANNO;
	shift @heads;
	$hash{"head"}=\@heads;
	return %hash;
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
		-o <dir>			output directory
		-Annotation <file>	force
		-l <file>			gene list 
		-up <file>			up gene list
		-down <file>		down gene list
		-org <string>		3 letter for species
		-k_db <dir>			KEGG Database ,use default
		-up_color <string>	
		-down_color <string>	
		-list_head <string>	header for list in enrichment table	
		-list_col <int>  which col used in list/up/down
		-h		help

USAGE
	print $usage;
	exit;
}
