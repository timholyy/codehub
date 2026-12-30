#!/usr/bin/perl -w
use strict;
use warnings;
use ScriptManager;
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

my %config=&Command_option();
my $pathway=$config{"pathway"};
my $r = $config{"r"};
my $out_dir=$config{"out_dir"};
mkdir $out_dir unless(-d $out_dir);
$out_dir=&ABSOLUTE_DIR($out_dir);
my %annotation=&Get_Annotation($config{"annotation"});
my %kegg_anno=%{$annotation{"KEGG"}};
print scalar(keys %kegg_anno),"\n";
my $sum_gene=scalar(keys %kegg_anno);
my ($allkegg,$allPath,$levels,$all_num)=&KEGG_Pathway(\%kegg_anno);
open PAS,">$out_dir/pathway.txt";
print PAS $allPath,"\n";
close PAS;

if (-d $config{"deseq"}) {
	my @files=glob($config{"deseq"}."/*");
	foreach my $file (@files) {
		system "perl $0 -input $file -out_dir $out_dir -Annotation $config{annotation}  -pvalue $config{pvalue} -log2fc $config{log2fc} -r $config{r} -pathway $config{pathway}";
	}
}elsif (-f $config{"deseq"}) {
	my $deseq=basename($config{"deseq"});
	$deseq=~s/_DE_gene_for_enrichment//;
	mkdir "$out_dir/$deseq" unless(-d "$out_dir/$deseq");
	#`cp $config{"deseq"} $out_dir/$deseq/DESeq.$S1\_VS_$S2.xls`;
	#`sed -i \'s/baseMeanA/$S1/\' $out_dir/$deseq/DESeq.$S1\_VS_$S2.xls && sed -i \'s/baseMeanB/$S2/\' $out_dir/$deseq/DESeq.$S1\_VS_$S2.xls`;
	#`sed -i \'s/foldChange/foldChange\\($S2\\/$S1\\)/\' $out_dir/$deseq/DESeq.$S1\_VS_$S2.xls`;
	open LOG,">$out_dir/$deseq/log";
	print LOG "Now  do  the enrichment of  ",$config{"deseq"}," \n";
	my ($up,$down)=&Get_DEG($config{"deseq"});
	
	#my ($up,$down)=&Get_DEG($config{"deseq"},$config{"log2fc"},$config{"pvalue"});
#	my $sum_deg=scalar(keys %{$up})+scalar(keys %{$down});
#	print $sum_deg,"\n";
	open UP,">$out_dir/$deseq/gene.xls" ;
	#print UP join("\t","ID",$S1,$S2,"foldchange","pvalue","GO","KEGG"),"\n";
	print UP join("\t","ID",@{$annotation{"head"}}),"\n";
	#print UP join("\t","ID",$S1,$S2,"foldchange","pvalue","GO","KEGG","eggNOG","eggNOG_Categore","Swissprot","NR"),"\n";
	foreach my $key (sort  keys %{$up}) {
		print UP join("\t",$key,map{my $xx=$annotation{$_}{$key}||"-";$xx}(@{$annotation{"head"}})),"\n";
		#print UP join("\t",$key,$$up{$key},map{my $xx=$annotation{$_}{$key}||"-";$xx}("GO","KEGG","eggNOG","eggNOG_Categore","Swissprot","NR")),"\n";
	}
	close UP;
#	open DOWN,">$out_dir/$deseq/$S2.Up.xls" ;
#	print DOWN join("\t","ID","GO","KEGG"),"\n";
#	print DOWN join("\t","ID",$S1,$S2,"foldchange","pvalue","GO","KEGG"),"\n";
	#print DOWN join("\t","ID",$S1,$S2,"foldchange","pvalue","GO","KEGG","eggNOG","eggNOG_Categore","Swissprot","NR"),"\n";
#	foreach my $key (sort {&get_num($a) <=> &get_num($b)} keys %{$down}) {
#		print DOWN join("\t",$key,$$down{$key},map{my $xx=$annotation{$_}{$key}||"-";$xx}("GO","KEGG")),"\n";
		#print DOWN join("\t",$key,$$down{$key},map{my $xx=$annotation{$_}{$key}||"-";$xx}("GO","KEGG","eggNOG","eggNOG_Categore","Swissprot","NR")),"\n";
#	}
#	close DOWN;
#####MA_Volcano
	#system("Rscript --vanilla $Bin/V_MA.r ".$config{"deseq"}."  $out_dir/$deseq/Volcano.pdf $out_dir/$deseq/MA.pdf");
	#print "Rscript --vanilla $Bin/V_MA.r ".$config{"deseq"}."  $out_dir/$deseq/Volcano.pdf $out_dir/$deseq/MA.pdf\n";


######KEGG Enrichment
	my ($gene_kegg,$gene_path,undef,$sum_deg,$ko_gene)=&KEGG_Pathway(\%kegg_anno,$up,$down);
	open OUT,">$out_dir/$deseq/pathway.txt";
	print OUT $gene_path,"\n";
	close OUT;


#	my $sum_deg=scalar(keys %{$up})+scalar(keys %{$down});
	print $all_num,"\t",$sum_deg,"\n";
	my %pvalues;
	foreach my $pathway (keys %$gene_kegg) {
		$$gene_kegg{$pathway}{"up"}||=0;
		$$gene_kegg{$pathway}{"down"}||=0;
		my $k=$$gene_kegg{$pathway}{"up"}+$$gene_kegg{$pathway}{"down"};
		my $M=$$allkegg{$pathway}{"total"}||0;
		my $r_res=`Rscript --vanilla $Bin/enrich.r $k $M $sum_gene $sum_deg `;
		chomp $r_res;
		my $pval=(split /\s/,$r_res)[1];
		$pvalues{$pathway}=$pval;
	}

	open OUT,">$out_dir/$deseq/kegg.txt";
	print OUT "Pathway_ID\tPathway\tlevel1\tlevel2\tDEG_number\tTotal_number\tpvalue\tGene_in_path\tKO_in_path\n";
	foreach my $pathway (sort{$pvalues{$a} <=> $pvalues{$b}} keys %pvalues) {
		print OUT join("\t",$$levels{$pathway}{"ko"},$pathway,$$levels{$pathway}{"level1"},$$levels{$pathway}{"level2"},
						$$gene_kegg{$pathway}{"up"}+$$gene_kegg{$pathway}{"down"},$$allkegg{$pathway}{"total"},$pvalues{$pathway},join(",",keys %{$$ko_gene{$$levels{$pathway}{"ko"}}{"up"}{"gene"}})||"-",
						join(",",keys %{$$ko_gene{$$levels{$pathway}{"ko"}}{"up"}{"KO"}})||"-"
						),"\n";
	}
	close OUT;
	
	`perl $Bin/down_all_pathway_small.pl -i $out_dir/$deseq/kegg.txt  `;
#	`mv $out_dir/$deseq/all.url.txt  $out_dir/$deseq/KEGG_enrichment.xls `;
	`Rscript $Bin/richfactor_list.r $out_dir/$deseq/all.url.txt $deseq $out_dir/$deseq/richfactor.pdf $out_dir/$deseq/KEGG_enrichment.xls`;

##################GO enrichment
	`perl $Bin/creat_gaf.pl -annotation $config{"annotation"} -obo $PATH_IN_ENV->{'gene_ontology_edit.obo'} -o $out_dir/annotation.gaf ` unless(-f "$out_dir/annotation.gaf");
	`cat $out_dir/$deseq/gene.xls |grep \"GO:\" |cut -f 1 > $out_dir/$deseq/deg_with_go`;
	&GOTermFinder("$out_dir/annotation.gaf","$out_dir/$deseq/deg_with_go","$PATH_IN_ENV->{'gene_ontology_edit.obo'}","$out_dir/$deseq/GO");
	`mv $out_dir/$deseq/GO/Goenrichment.txt $out_dir/$deseq/GO_enrichment.xls  `;


	`sh $Bin/topGO_anno.sh $config{"annotation"} > $out_dir/anno_topGO `;
	`Rscript $Bin/topGO.r $out_dir/anno_topGO $out_dir/$deseq/deg_with_go $out_dir/$deseq/`;




}






#######################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################
=head2  Command_option
 Title   : Command_option
 Usage   : my %config = &Command_option();
 Function: Get options from command line,return the input file and directory for output
 Return  : Hash contain all command option
 Args    : Null
=cut
sub Command_option{
	my ($input,$dOut,$anno,$sly,$p_cut,$fc_cut,$pathway,$r);
	GetOptions(
				"help|?" =>\&Command_option,
				"out_dir:s"=>\$dOut,
				"input:s"=>\$input,
				"Annotation:s"=>\$anno,
				"pvalue:s"=>\$p_cut,
				"log2fc:s"=>\$fc_cut,
				"pathway:s"=>\$pathway,
				"r:s"=>\$r,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2015.08.28
       Usage:
		Options:
		-input		<file||directory>		DESeq Result ;if not exist , do single sample analysis
		-out_dir		<directory>	output directory,forced
		-Annotation			<file>		unigene annotation file ,with 8 columns
		-pvalue			<float>		max P value for DEG
		-log2fc			<num>	min fold change for DEG
		-r		<file>	file contain pathway,KO,discription
		-pathway	<file>	file contain pathway level 123
		-cpu			<string>	number of cpu to use when go enrich
		-h		help
USAGE
	unless (   $dOut && -f $anno  ){
		print $usage;
		exit;
	}
	$p_cut||=0.05;$fc_cut||=1;
	$r||="$Bin/r";$pathway||="$Bin/pathway";
	my %command=(
		"deseq" => $input,
		"annotation" => $anno,
		"out_dir" => $dOut,
		"slim_type" => $sly,
		"pvalue" => $p_cut,
		"log2fc" => $fc_cut,
		"r" => $r,
		"pathway" => $pathway,
	);
	return %command;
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
	}
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		for (my $i=1;$i < @heads ;$i++) {
			$hash{$heads[$i]}{$lines[0]}=$lines[$i] unless($lines[$i] eq '-');
		}
	}
	close ANNO;
	shift @heads;
	$hash{"head"}=\@heads;
	return %hash;
}
sub Get_DEG{
	my ($file)=@_;
	#my ($file,$fc,$pva)=@_;
	my %up;
	my %down;
	open DEG,$file or die $!;
	while (<DEG>) {
		chomp $_;
		next unless(/\S/);
#		next if(/mRNA/);
#		next if(/lncRNA/);
		my @lines=split /\s+/,$_;
#		$lines[0]=~s/\.[0-9]+$//g;
		$up{$lines[0]}="xx";
		#$up{$lines[0]}=join("\t",@lines[1,2]);

		#next if(/^$/ || /baseMean/);
		#next if($lines[6] eq 'NA');
		#next if($lines[6] > $pva);
		#next if($lines[5]!~/Inf/ && abs($lines[5]) < $fc );
		#$up{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] > $lines[3]);
		#$down{$lines[0]}=join("\t",@lines[2,3,4,6]) if($lines[2] < $lines[3]);
	}
	close DEG;
	return \%up,\%down;
}

#  	my ($gene_kegg,$gene_path,undef,$sum_deg,$ko_gene)=&KEGG_Pathway(\%kegg_anno,$up,$down);

sub KEGG_Pathway{
	my %kegg=%{$_[0]};
	my %ko;
	my %up;my %down;
	%up=%{$_[1]} if(defined $_[1]);
	%down=%{$_[2]} if(defined $_[2]);
	my $total_num;
	foreach my $gene (keys %kegg) {
		if (%up || %down) {
			if(exists $up{$gene} ){
				$ko{$kegg{$gene}}{"up"}{$gene}="red";$total_num++;
			}elsif (exists $down{$gene}) {
				$ko{$kegg{$gene}}{"down"}{$gene}="green";$total_num++;
			}else{
				next;
			}
		}else{
			$ko{$kegg{$gene}}{"total"}{$gene}=" ";
			$total_num++;
			
		}
	}
	my %map;
	my %des;
	my %r;
	open R,$r or die $!;
	while (<R>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		$map{$lines[0]}{"up"}+=scalar(keys %{$ko{$lines[1]}{"up"}});
		$map{$lines[0]}{"down"}+=scalar(keys %{$ko{$lines[1]}{"down"}});
		$map{$lines[0]}{"total"}+=scalar(keys %{$ko{$lines[1]}{"total"}});
#		print scalar(keys %{$ko{$lines[1]}}),"\n";
#		print $lines[1],"\t",$ko{$lines[1]},"\n";
		$r{$lines[0]}{$lines[1]}={%{$ko{$lines[1]}}};
		$des{$lines[1]}=$lines[2];
	}
	close R;
	open PATHWAY,$pathway or die $!;
	my %stat;
	my $A="-";
	my $B="-";
	my $Pathway;
	my %levels;
	my %ko_genes;
	while (<PATHWAY>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		my $level=shift @lines;
		$A=$lines[0] if($level eq "A");
		$B=$lines[0] if($level eq "B");
		if($level eq "C"){
			$levels{$lines[1]}{"ko"}=$lines[0];
			$levels{$lines[1]}{"level1"}=$A;
			$levels{$lines[1]}{"level2"}=$B;
			if(%up || %down) {
				$stat{$lines[1]}{"up"}+=$map{$lines[0]}{"up"}||0;
				$stat{$lines[1]}{"down"}+=$map{$lines[0]}{"down"}||0;
			}else{
				$stat{$lines[1]}{"total"}+=$map{$lines[0]}{"total"}||0;
			}
		}
		$_=~s/[A|B|C]\t//;
		$Pathway.=$_."\n";
		if (exists $r{$lines[0]}) {
			foreach my $KO (keys %{$r{$lines[0]}}) {
				foreach my $type ("up","down","total") {
					foreach my $gene (keys %{$r{$lines[0]}{$KO}{$type}}) {
						$Pathway.="\t".$KO."\t".$gene."\t".$des{$KO}."\t".$r{$lines[0]}{$KO}{$type}{$gene}."\n";
						$ko_genes{$lines[0]}{$type}{"gene"}{$gene}=$kegg{$gene};
						$ko_genes{$lines[0]}{$type}{"KO"}{$KO}=1;
					}
				}
			}
		}
	}
#	foreach my $key (keys %stat) {
#		print $key,"\t",$stat{$key},"\n";
#	}
	return (\%stat,$Pathway,\%levels,$total_num,\%ko_genes);
}
sub GOTermFinder{
	my ($gaf,$list,$obo,$out_dir)=@_;
	mkdir $out_dir unless(-d $out_dir);
	my $filename=basename($list);
	foreach my $type ("P","C","F") {
		my $term_out=$out_dir."/term_$type/";
		mkdir $term_out unless(-d $term_out);
		open CONF,"$Bin/GoView.conf";
		open TERM,">$term_out/GoView.conf";
		while (<CONF>) {
			chomp $_;
			print TERM $_;
			print TERM $gaf if($_=~/^annotationFile/);
			print TERM $obo if($_=~/^ontologyFile/);
			print TERM $term_out if($_=~/^outDir/);
			print TERM $type if($_=~/^aspect/);
			print TERM "\n";
		}
		close TERM;
		`perl $Bin/batchGOView.pl $term_out/GoView.conf $list`;
		`perl $Bin/gotermfinder_html2table.pl -i $term_out/$filename.html `;
	}
	`perl $Bin/Get_enrich.pl -P $out_dir/term_P/$filename.txt -F $out_dir/term_F/$filename.txt -C $out_dir/term_C/$filename.txt -o $out_dir/Goenrichment.txt`;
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
		-i <file>	input file,xxx format,forced

		-o <file>	output file,optional

		-h		help

USAGE
	print $usage;
	exit;
}
sub get_num{
	my ($x)=$_[0]=~/(\d+)/;
	return $x;
}
