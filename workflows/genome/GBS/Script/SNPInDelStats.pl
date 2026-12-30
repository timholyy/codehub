#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use File::Spec;
my $path_curf = File::Spec->rel2abs(__FILE__);
my ($vol, $dirs, $file) = File::Spec->splitpath($path_curf);

#my $dirs="/PERSONALBIO/Work/Genome/G08/Script/R/";

# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($snp,$indel,$name,$ref,$outdir);

GetOptions(
          "help|?" =>\&USAGE,
          "S:s"=>\$snp,
          "I:s"=>\$indel,
          "N:s"=>\$name,
          "R:s"=>\$ref,
          "O:s"=>\$outdir
          ) or &USAGE;

&USAGE unless ($snp or $indel and $name or $ref and $outdir);

if( !(-e $outdir) ){
	mkdir $outdir;
}

if ( $ref ){
	if( !(-e $ref) ){
		print "$ref not exists! please check.\n";
		exit;
	}else{
		$ref=`realpath $ref`;
		chomp($ref);
	}
}

if( $snp ){
	$snp=`realpath $snp`;
	chomp($snp);
	&SNP_PROCESS($snp,$name);

	chdir $outdir;
	`perl $dirs/after.call/get_SNP_flankseq.pl $ref $snp > SNP_Sequence_final_for_plot`;
	`Rscript $dirs/after.call/SNP_position_pref_v2.R SNP_Sequence_final_for_plot $name `;
}

if( $indel ){
        $indel=`realpath $indel`;
        chomp($indel);
        &INDEL_PROCESS($indel,$name);
}


sub SNP_PROCESS{
	my ($snp,$name)=@_;
	my $start=localtime();
	print "====================================\n     [START] process $snp for $name at $start\n";
	my ($Homo,$Heter,$total)=(0,0,0);
	my %SNP_type;
	my %Ts_Tv;
	my $N=0;
	open F,"$snp";
	while (<F>) {
		$N++;
		next if(/^\#/);
		chomp;
		my ($ref_site,$alt_site,$detail_info)=(split("\t",$_))[3,4,9];

		# Homo_Heter
		$detail_info=~s/:.*//g;
		next if($detail_info eq "./.");
		if(($detail_info eq "1/1") or ($detail_info eq "0/0")){$detail_info="Homo";$Homo++};
		if(($detail_info eq "0/1") or ($detail_info eq "0/1")){$detail_info="Heter";$Heter++};
		if($detail_info eq "1/2"){$detail_info="Heter";$Heter++};
		$total++;

		# Ts Tv
		foreach my $alt_site_single(split(",",$alt_site)){
			my $stat="$ref_site>$alt_site_single";
			if($stat=~/\*/){next;}
			#$stat=~s/^A>C$/A:T>C:G/g;
			#$stat=~s/^T>G$/A:T>C:G/g;
			
			$stat=~s/^A>C$/T:A>G:C/g;
			$stat=~s/^T>G$/T:A>G:C/g;
			
			#$stat=~s/^A>G$/A:T>G:C/g;
			#$stat=~s/^T>C$/A:T>G:C/g;
			$stat=~s/^A>G$/T:A>C:G/g;
			$stat=~s/^T>C$/T:A>C:G/g;
				
			#$stat=~s/^A>T$/A:T>T:A/g;
			#$stat=~s/^T>A$/A:T>T:A/g;
			$stat=~s/^A>T$/T:A>A:T/g;
			$stat=~s/^T>A$/T:A>A:T/g;
			
			$stat=~s/^C>A$/C:G>A:T/g;
			$stat=~s/^G>T$/C:G>A:T/g;
			
			$stat=~s/^C>T$/C:G>T:A/g;
			$stat=~s/^G>A$/C:G>T:A/g;
			
			$stat=~s/^C>G$/C:G>G:C/g;
			$stat=~s/^G>C$/C:G>G:C/g;

			if(($stat eq "T:A>C:G") or($stat eq "C:G>T:A")){
				$SNP_type{"Ts"}{"$stat"}{$detail_info}{$N}=1;
			}else{
				$SNP_type{"Tv"}{"$stat"}{$detail_info}{$N}=1;
			}
		}
	}
	close F;

	#------------------------------
	# Ts Tv
	my $Ts_count=0;
	my $Tv_count=0;
	open R,">$outdir/SNP_frequency_total";
	print R "Type1	Type	Stat	Count\n";
	foreach my $TsTv_type (keys %SNP_type) {
		foreach my $stat (keys %{$SNP_type{$TsTv_type}}) {
			foreach my $homo_heter (keys %{$SNP_type{$TsTv_type}{$stat}}) {
				my $count=(keys %{$SNP_type{$TsTv_type}{$stat}{$homo_heter}});
				$Ts_count+=$count if($TsTv_type eq "Ts");
				$Tv_count+=$count if($TsTv_type eq "Tv");
				print R "$TsTv_type	$homo_heter	$stat	$count\n";
			}
		}
	}
	close R;

	#------------------------------
	# result table
	my $Ts_Tv;
	if($Tv_count == 0){
		$Ts_Tv="Inf";
	}else{
		$Ts_Tv=(substr($Ts_count/$Tv_count,0,4));
	}
	
	#my $Ts_Tv=(substr($Ts_count/$Tv_count,0,4));
	#open R,">$outdir/Table7_SNP_stat";
	#print R "Sample	Total Sites	Heter	Homo	Ts	Tv	Ts/Tv\n";
	#print R "$name	$total	$Heter	$Homo	$Ts_count	$Tv_count	$Ts_Tv\n";
	#close R;

	#------------------------------
	# result plot
	my $sys="\tcd $outdir/\n";
	$sys.="\tRscript $dirs/after.call/SNP_frequency.barplot.R SNP_frequency_total $name\n\n";
	$sys.="\tgrep -v '#' $snp | awk -v OFS=\"\t\" '{print \"SNP\"NR,\$1,\$2}' > CMplot1.data\n\n";
	$sys.="\tawk 'NR==FNR{a[\$1];next}\$2 in a' ../0_Reference/chr.list CMplot1.data > CMplot.data \n\n";
	$sys.="\tRscript $dirs/after.call/snp_density.R CMplot.data\n\n";
	print "\n     [PLOT]\n$sys\n";
	`$sys`;
	my $end=localtime();
	print "\t[END] process $snp for $name at $end\n====================================\n\n";
}

sub INDEL_PROCESS{
	my ($indel,$name)=@_;
	my ($Homo,$Heter,$total)=(0,0,0);
	my $start=localtime();
	print "====================================\n     [START] process $indel for $name at $start\n";
	my %SNP_type;
	my $N=0;

	my %indel_site;
	my $indel_site;
	open F,"$indel";
	while (<F>) {
		$N++;
		next if(/^\#/);
		chomp;
		my ($ref_site,$alt_site,$detail_info)=(split("\t",$_))[3,4,9];

		# Homo_Heter
		$detail_info=~s/:.*//g;
		if($detail_info eq "1/1"){$detail_info="Homo";$Homo++};
		if(($detail_info eq "0/1") or ($detail_info eq "0/1")){$detail_info="Heter";$Heter++};
		if($detail_info eq "1/2"){$detail_info="Heter";$Heter++};
		$total++;

		# Insertion Deletion
		foreach my $alt_site_single(split(",",$alt_site)){
			my $stat;
			my $len= -length($ref_site) + length($alt_site_single);
			if($len>0){
				 $stat="Insertion";
			}else{
				 $stat="Deletion"
			}
			$indel_site.="$ref_site	$alt_site_single	$len	$stat\n";
			$indel_site{$stat}{$len}{$N}=1;
			$SNP_type{"$stat"}{$detail_info}{$N}=1;
			$SNP_type{"$stat"}{$detail_info}{$N}=1;
		}
	}
	close F;
	open R,">$outdir/InDels_length_stat";
	print R "Ref	Alt	Length	Type\n";
	print R $indel_site;
	close R;

	open R,">$outdir/InDels_length_stat.summary";
	print R "Type	Length	Count	Percent(%)\n";
	foreach my $stat (keys %indel_site) {
		foreach my $len (keys %{$indel_site{$stat}}) {
			my $count = (keys %{$indel_site{$stat}{$len}});

#			my $per=100*(($count/$total),0,7);
			my $per=100*$count/$total;
			print R "$stat	$len	$count	$per\n";
		}
	}
	close R;
	#------------------------------
	# Insertion Deletion
	my $Deletion=0;
	my $Insertion=0;
	open R,">$outdir/InDel_frequency_total";
	print R "Type	Stat	Count\n";
	foreach my $stat (keys %SNP_type) {
		foreach my $homo_heter (keys %{$SNP_type{$stat}}) {
			my $count=(keys %{$SNP_type{$stat}{$homo_heter}});
			$Deletion += $count if($stat eq "Deletion");
			$Insertion += $count if($stat eq "Insertion");
			print R "$homo_heter	$stat	$count\n";
		}
	}
	close R;

	#------------------------------
	# result table
	#open R,">$outdir/Table9_InDel_stats";
	#print R "Sample	Total Sites	Heter	Homo	Insertion	Deletion\n";
	#print R "$name	$total	$Heter	$Homo	$Insertion	$Deletion\n";
	#close R;

	#------------------------------
	# result plot
	my $sys="\tcd $outdir/\n";
	$sys.="\tRscript $dirs/after.call/Indel_Length.R InDels_length_stat.summary $name\n";
	print "\n\t[PLOT]\n$sys\n";
	`$sys`;
	my $end=localtime();
	print "\t[END] process $indel for $name at $end\n====================================\n\n";
}
# 转换 (Ts,transitions),嘌呤和嘌呤之间的替换，或嘧啶和嘧啶之间的替换 A>G  T>C
# 颠换 (Tv,transversions),嘌呤和嘧啶


# ------------------------------------------------------------------
# USAGE
# ------------------------------------------------------------------
sub USAGE {
        my $usage=<<"USAGE";
 ProgramName:
Program Date:   2020.10.26
 Description:
       Usage:
                Options:
                -S <string>     snps.vcf
                -I <string>     indel.vcf
                -N <string>     sample name
                -R <string>     reference genome, e.g. 
				-O <string>		output dir
                -h              help

USAGE
        print $usage;
        exit;
}

