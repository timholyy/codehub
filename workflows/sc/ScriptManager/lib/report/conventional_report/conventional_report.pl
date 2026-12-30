#!/usr/bin/perl -w
use strict;
use utf8;  
use FindBin qw($Bin $Script);
use open ":encoding(utf8)", ":std";
use ScriptManager;
use Getopt::Long;
use IniHash;
use Data::Dumper;

my ($outdir,$var_ini,$indir,$type);
GetOptions(
	"help|h" =>\&USAGE,
	"o:s"=>\$outdir,
	"i:s"=>\$indir,
	"v|var_ini:s"=>\$var_ini,
	"type:s"=>\$type,
	) ;
&USAGE unless ($var_ini && $type);
$indir ||= "./";
$outdir||="./report";

###############################################
#read var_ini file
###############################################
my %var_ini=%{ ReadINI ($var_ini, {allowmultiple=>1,case=>"sensitive"})};

#get samples name
my @IsoSeq_samples;
my @RNASeq_samples;



if(grep { $type eq $_ } ("IsoSeq_RNASeq_ref", "IsoSeq_ref", "IsoSeq_RNASeq_noref", "IsoSeq_noref") ){
        @IsoSeq_samples=getSamples($var_ini{'variable'}{'tmpdir'}."/IsoSeq_library_info.txt");
        $var_ini{"array"}{"IsoSeq_samples"}=join(",",@IsoSeq_samples);
}

if(grep { $type eq $_ } ("mRNA", "LncRNA", "CircRNA", "Total") ){
		`source $indir/config/refCfg.ini;cp \$RefDatabase_info $indir/$var_ini{'variable'}{'tmpdir'}"/database_info.txt";cp \$Anno_summary $indir/$var_ini{'variable'}{'tmpdir'}"/annotation_summary.txt"`;
		`mkdir -p $outdir/result/Ref_Genome/;source $indir/config/refCfg.ini;perl $SCRIPT_PATH->{'Tools-write_excel'} -i \$Annotation -o $outdir/result/Ref_Genome/Annotation.xlsx`;
        @RNASeq_samples=getSamples($var_ini{'variable'}{'tmpdir'}."/library_info.txt");
        $var_ini{"array"}{"samples"}=join(",",@RNASeq_samples);
}elsif(grep { $type eq $_ } ("IsoSeq_RNASeq_ref", "IsoSeq_RNASeq_noref", "RNASeq_noref","noref") ){
        @RNASeq_samples=getSamples($var_ini{'variable'}{'tmpdir'}."/RNASeq_library_info.txt");
        $var_ini{"array"}{"RNASeq_samples"}=join(",",@RNASeq_samples);
}

################################################
#handle some file into tmpdir
################################################
#IsoSeq pretreat
if(grep { $type eq $_ } ("IsoSeq_RNASeq_ref", "IsoSeq_ref", "IsoSeq_RNASeq_noref", "IsoSeq_noref") ){
	ROISummary();
        classifySummary();
	#quiverSummary();
}

if(grep { $type eq $_ } ("IsoSeq_RNASeq_ref", "IsoSeq_ref") ){
	fusionStat();
	ASStat();
}

my %clean_read;
#rawdata_info and cleandata_info
if(grep { $type eq $_ } ("mRNA", "LncRNA", "CircRNA", "Total", "IsoSeq_RNASeq_ref", "IsoSeq_RNASeq_noref", "RNASeq_noref", "noref") ){
	%clean_read = NGSRawdataSummary(@RNASeq_samples);
}

#map_stat
if(grep { $type eq $_ } ("mRNA", "LncRNA", "CircRNA", "Total") ){
	mapStat("$indir/$var_ini{'variable'}{'MapStat_dir'}/map_stat.txt", \%clean_read);
}elsif(grep { $type eq $_ } ("IsoSeq_RNASeq_ref") ){
	mapStat("$indir/$var_ini{'variable'}{'MapQC_dir'}/map_stat/map_stat.txt", \%clean_read);
}


#DEG
if(grep { $type eq $_ } ("IsoSeq_RNASeq_ref")){
        $var_ini{"array"}{"de_pairs"}=join(",", DEGStat("$indir/$var_ini{'variable'}{'Expression_dir'}/DEG_stat.txt", "RNASeq"));
}elsif(grep { $type eq $_ } ("IsoSeq_RNASeq_noref", "RNASeq_noref","noref")){
        $var_ini{"array"}{"de_pairs"}=join(",", DEGStat("$indir/$var_ini{'variable'}{'DESeq_dir'}/DEG_stat.xls", "RNASeq"));
}

if(grep { $type eq $_ } ("mRNA", "LncRNA", "Total")){
	$var_ini{"array"}{"mRNA_de_pairs"}=join(",", DEGStat("$indir/$var_ini{'variable'}{'mRNA_DEG_dir'}/DESeq_Results/DEG_stat.txt", "mRNA"));
}

if(grep { $type eq $_ } ("LncRNA", "Total")){
        $var_ini{"array"}{"LncRNA_de_pairs"}=join(",", DEGStat("$indir/$var_ini{'variable'}{'LncRNA_DEG_dir'}/DESeq_Results/DEG_stat.txt", "LncRNA"));
}

if(grep { $type eq $_ } ("CircRNA", "Total")){
        $var_ini{"array"}{"CircRNA_de_pairs"}=join(",", DEGStat("$indir/$var_ini{'variable'}{'CircRNA_DESeq_dir'}/DESeq_Results/DEG_stat.txt", "CircRNA"));
}

#SSR_summary
if(grep { $type eq $_ } ("IsoSeq_RNASeq_noref", "IsoSeq_noref", "RNASeq_noref", "noref") ){
	SSRSummary();
}

#
WriteINI ($var_ini, \%var_ini);

`perl $SCRIPT_PATH->{'report-report_common_handle'} -i $indir -v $var_ini -r $Bin/report_src/$type -o $outdir`;

################################################
#USAGE
################################################
sub USAGE {
        my $usage=<<"USAGE";
Usage: perl $0 -v variable_cfg.ini -type Total [ -i inputdir -o outputdir ]
Options:
	-v|var_ini <file>	variable_cfg.ini file with relative path to your usual result storage,forced, example as $Bin/examples/variable_cfg.ini
	-i <dir>	input directory, containing all analysis results, optional, default "./"
	-o <dir>	output directory, optional, default "./report"
	-type <str>	project type,"mRNA" or "LncRNA" or "Total" or "CircRNA" or "IsoSeq_RNASeq_ref" or "IsoSeq_ref" or "IsoSeq_RNASeq_noref" or "IsoSeq_noref" or "RNASeq_noref" or "noref"
	-h|help		help
USAGE
	print $usage;
	exit;
}

sub getSamples{
	my $library_info = $_[0];

	open IN,$library_info or die "[ERROR] Cannot find $library_info, please check!\n";
	print "[INFO] Samples name are obtained from $library_info, and will be used to handle other analysis result.\n";
	<IN>;
	my @lines=<IN>;
	chomp @lines;
	close IN;
	return map {(split /\t/)[0]} @lines;
}

sub ROISummary{
        `cat $indir/$var_ini{'variable'}{'ROI_dir'}/*.ROI.summary | grep -v "Reads of Insert" > $var_ini{'variable'}{'tmpdir'}/ROI_summary.txt`;
}

sub classifySummary{
	open OUT,">$var_ini{'variable'}{'tmpdir'}/classify_summary.txt";
	foreach my $sample (@IsoSeq_samples){
	        open TAB,"$indir/$var_ini{'variable'}{'Classify_dir'}/$sample/$sample.draft.classify_summary.txt" or die $!;
	        my @lines=<TAB>;
	        chomp @lines;
	        close TAB;
	        my %table;
	        map {my @c=split /=/; $table{$c[0]}=$c[1]} @lines;
	        print OUT join("\t",$sample,$table{"Number of five prime reads"},
                                $table{"Number of three prime reads"},
                                $table{"Number of poly-A reads"},
                                $table{"Number of filtered short reads"},
                                $table{"Number of non-full-length reads"},
                                $table{"Number of full-length reads"},
                                $table{"Number of full-length non-chimeric reads"},
                                $table{"Number of consensus reads"},
                                $table{"Mean full-length non-chimeric read length"}),"\n";
	}
	close OUT;
}

sub quiverSummary{
	open OUT,">$var_ini{'variable'}{'tmpdir'}/quiver_summary.txt";
	foreach my $sample (@IsoSeq_samples){
	        open TAB,"$indir/$var_ini{'variable'}{'Cluster_dir'}/$sample/cluster_summary.txt" or die $!;
        	my @lines=<TAB>;
        	chomp @lines;
        	close TAB;
        	my %table;
        	map {my @c=split /=/; $table{$c[0]}=$c[1]} @lines;
        	print OUT join("\t",$sample,$table{"Number of unpolished consensus isoforms"},
                                $table{"Mean unpolished consensus isoforms read length"},
                                $table{"Number of polished high-quality isoforms"},
                                $table{"Number of polished low-quality isoforms"}),"\n";
	}
	close OUT;
}

sub fusionStat{
	open OUT,">$var_ini{'variable'}{'tmpdir'}/fusion_stat.txt";
	foreach my $sample (@IsoSeq_samples){
	        open TAB,"$indir/$var_ini{'variable'}{'Fusion_dir'}/$sample/fusion_summary.txt" or die $!;
	        my @lines=<TAB>;
	        chomp @lines;
	        close TAB;
	        print OUT $sample."\t".$lines[1]."\n";
	}
	close OUT;
}

sub ASStat{
	open OUT,">$var_ini{'variable'}{'tmpdir'}/AS_stat.txt";
	foreach my $sample (@IsoSeq_samples){
	        open TAB,"$indir/$var_ini{'variable'}{'AS_dir'}/$sample/AS_summary" or die $!;
	        while(<TAB>){
	                chomp;
	                next if /Alternative/;
	                next if /Intron/;
	                s/\s+//;
	                my @c=split /\)/;
	                print OUT $sample."\t".join(")\t",@c),"\n";
	        }
	        close TAB;
	}
	close OUT;
}

sub SSRSummary{
	open IN,"$indir/$var_ini{'variable'}{'SSR_dir'}/Unigene.fa.statistics" or die $!;
	open OUT,">$var_ini{'variable'}{'tmpdir'}/SSR_summary.txt";
	while(<IN>){
	        chomp;
	        if(/Unit size\tNumber of SSRs/){
	                my @lines=map {my $line=<IN>;$line }(1..6);
	                chomp @lines;
	                my $total;
	                map { $total+=(split /\t/)[1] } @lines;
	                print OUT "SSR Type\tSSR No.\tSSR (%)\n";
	                map { my ($type,$number)=split /\t/;
	                        print OUT join("\t",$type,$number, (sprintf "%.2f",$number/$total*100)."%"),"\n" } @lines;
	                last;
	        }
	}
	close IN;
	close OUT;
}

sub NGSRawdataSummary{
	my @samples  = @_;

	open RAWINFO,">$var_ini{'variable'}{'tmpdir'}/rawdata_info.txt";
	open CLEANINFO,">$var_ini{'variable'}{'tmpdir'}/cleandata_info.txt";
	my %clean_read;
	foreach my $sample(@samples){
	        if(-f "$indir/$var_ini{'variable'}{'FilterSummary_dir'}/$sample.summary"){
	                my $rawinfo=`awk '{if(!/^Sample/){ print \$1"\\t"\$2"\\t"\$3"\\t"\$12"\\t"\$6"\\t"\$11"\\t"\$13}}' $indir/$var_ini{"variable"}{"FilterSummary_dir"}/$sample.summary`;
        	        print RAWINFO $rawinfo;
	
	                my $cleaninfo=`awk '{if(!/^Sample\t/){print \$1"\\t"\$14"\\t"\$15"\\t"\$26"\\t"\$27}}' $indir/$var_ini{"variable"}{"FilterSummary_dir"}/$sample.summary`;
	                $clean_read{ (split /\s+/,$cleaninfo)[0] }= (split /\s+/,$cleaninfo)[1];
	                print CLEANINFO $cleaninfo;
	        }else{
	                die "[ERROR] Can not find $indir/$var_ini{'variable'}{'FilterSummary_dir'}/$sample.summary!";
	        }
	}
	close RAWINFO;
	close CLEANINFO;
	return %clean_read;
}

sub mapStat{
	my $map_stat = $_[0];
	my %clean_read = %{$_[1]};

	open IN, $map_stat or die $!;
	open OUT,">$var_ini{'variable'}{'tmpdir'}/map_stat.txt";
	while(<IN>){
	        chomp;
	        my @c=split /\t/;
	        if($c[0] eq "Sample"){
	                print OUT join("\t",$c[0],"Clean_Reads",@c[1,2,3]),"\n";
	                next;
	        }
	        if($clean_read{$c[0]}){
	                my $maprate=(sprintf "%.2f",$c[1]/$clean_read{$c[0]}*100);
	                print OUT join("\t",$c[0], $clean_read{$c[0]}, $c[1]." ($maprate%)", @c[2,3]),"\n";
	        }else{
	                 die "[ERROR]There is no clean reads number for $c[0]. Please check your $indir/$var_ini{'variable'}{'FilterSummary_dir'}/$c[0].summary!\n";
	        }
	}
	close IN;
	close OUT;
}

sub DEGStat{
	my $DEG_stat = $_[0];
	my $type = $_[1];

        open IN,$DEG_stat or die "[ERROR] Cannot find $DEG_stat, please check!\n";
        print "[INFO] $type group are obtained from $DEG_stat, and will be used to handle differential-expression-related analysis result.\n";
        <IN>;
        my @lines=<IN>;
        chomp @lines;
        my @groups=map {(split /\t/)[0]."_vs_".(split /\t/)[1]} @lines;
        close IN;
	return @groups;
}

