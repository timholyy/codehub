#!perl -w 
use strict;


my $usage=<<"USAGE";
	USAGE:
		perl $0 <genome.gtf> <site.bed> <sample_file> <out_prefix>
USAGE
die $usage if(@ARGV<2);


my $gtf=$ARGV[0];
my $bed=$ARGV[1]||"circ_candidates.bed";
my $sample_file=$ARGV[2]||"4";
my $out_prefix=$ARGV[3]||"this_circ";
my $out_info="$out_prefix".".info";
my $out_gtf="$out_prefix".".gtf";
my $out_bed="$out_prefix".".bed";
my $out_exp="$out_prefix".".exp";


#==============================================================
#    Read samples
#==============================================================
print "==========================================\n";
print "=    Read $sample_file at ".(localtime())."===\n";
my %all_sample;
open SAMPLE,$sample_file;
while (<SAMPLE>) {
	next unless(/\S/);
	chomp;
	s/.*\t//g;
	$all_sample{$_}=1;
}
close SAMPLE;

#==============================================================
#    Read gtf as chromosome
#==============================================================
print "=   \n";
print "=    Read $gtf at ".(localtime())."===\n";
my %gtf_all;
open GTF,"$gtf";
while (<GTF>) {
	next unless(/\S/);
	next if(/^\#/);
	chomp;
	my @d=split(/\t/,$_);
	$gtf_all{$d[0]}.=$_."\n";
}
close GTF;


#==============================================================
#    Read bed as chromosome
#==============================================================
print "=   \n";
print "=    Read proper info from $bed at ".(localtime())."===\n";

#open RGTF,">$out_gtf";
#open RBED,">$out_bed";
#open R,">$out_info";
#open REXP,">$out_exp";

#print R "name	SourceGene	chrom	strand	start	end	spliced_length	type	exon_start_sites	exon_end_sites\n";
my %bed_all;
open BED1,"$bed";
while (<BED1>) {
	next unless(/\S/);
	chomp;
	my $this_bed=$_;
	my @d=split(/\t/,$this_bed);
	my ($chrom,$start,$end,$name,$n_reads,$strand,$n_uniq,$best_qual_A,$best_qual_B,$spliced_at_begin,$spliced_at_end,$tissues,$tiss_counts,$edits,$anchor_overlap,$breakpoints)=@d;
	my %sample;
	my @samples=split(/,/,$tissues);
	my @tiss_counts=split(/,/,$tiss_counts);
	for my $index (0..(scalar(@samples)-1)) {
		$sample{$samples[$index]}=$tiss_counts[$index];
	}
	my $samples2=int(scalar(keys %all_sample)/2);	

	next unless($breakpoints==1);
	next unless($anchor_overlap<3);
	next unless($edits<3);
	next unless($n_uniq>2);
	next if(($best_qual_A<35)&&($best_qual_B<35));
	next if($n_uniq<@samples);
	#next unless($n_uniq>$samples2);

	$bed_all{$chrom}.="$_\n";
}
close BED1;


#==============================================================
#    output results
#==============================================================
print "=   \n";
print "=    print results at ".(localtime())."===\n";

open RGTF,">$out_gtf";
open RBED,">$out_bed";
open R,">$out_info";
open REXP,">$out_exp";
print R "name	SourceGene	chrom	strand	start	end	spliced_length	type	exon_start_sites	exon_end_sites\n";

my $head="ID";
foreach my $sample (sort(keys %all_sample)) {
	$head.="\t$sample";
}
print REXP $head."\n";

foreach my $chrom (sort(keys %bed_all)) {
	print "		>> process  chromosome $chrom  at  ".(localtime())."\n";
	my @bed_chrs=split("\n",$bed_all{$chrom});
	unless(exists $gtf_all{$chrom}){
		foreach my $bed_chr (sort(@bed_chrs)) {
			my @d=split(/\t/,$bed_chr); 
			my $this_bed=$bed_chr;
			my ($chrom_tmp,$start,$end,$name,$n_reads,$strand,$n_uniq,$best_qual_A,$best_qual_B,$spliced_at_begin,$spliced_at_end,$tissues,$tiss_counts,$edits,$anchor_overlap,$breakpoints)=@d;
			my $info_result = $name."	NA	$chrom	$strand	$start	$end	".($end-$start+1)."	intergenic	$start	$end\n";
			my %sample;
			my @samples=split(/,/,$tissues);
			my @tiss_counts=split(/,/,$tiss_counts);
			for my $index (0..(scalar(@samples)-1)) {
                 	       $sample{$samples[$index]}=$tiss_counts[$index];
	                }
			$start=$start+1;
			my $length_thish=$end-$start+1;
			my $exp_result="$name";
	                foreach my $sample_single (sort(keys %all_sample)) {
	                        my $exp_single=$sample{$sample_single}||"0";
	                        $exp_result.="\t$exp_single";
	
	                }
			my $gtf_info=&info2gtf($info_result);
			next if($length_thish>100000);
		        print REXP $exp_result."\n";
		        print RBED $this_bed."\n";
	                print R $info_result;
	                print RGTF $gtf_info;
		}
		next;
	}

	my ($gtf_site,$gtf_gene)=&gtf_chr($gtf_all{$chrom});
	my %gtf_site=%$gtf_site;
	my %gtf_gene=%$gtf_gene;

	foreach my $bed_chr (sort(@bed_chrs)) {
		my @d=split(/\t/,$bed_chr);
		my $this_bed=$bed_chr;
		my ($chrom_tmp,$start,$end,$name,$n_reads,$strand,$n_uniq,$best_qual_A,$best_qual_B,$spliced_at_begin,$spliced_at_end,$tissues,$tiss_counts,$edits,$anchor_overlap,$breakpoints)=@d;
		print "shen me qing kuang \n" if($chrom ne $chrom_tmp);
		my %sample;
		my @samples=split(/,/,$tissues);
		my @tiss_counts=split(/,/,$tiss_counts);
		for my $index (0..(scalar(@samples)-1)) {
			$sample{$samples[$index]}=$tiss_counts[$index];
		}

		$start=$start+1;
		my $strand_v;
		if($strand eq "-"){$strand_v="+"}else{$strand_v="-"};
		my $gene_id_this_lise="";
		my @gene_id_this_lise="";
		my $flag=0;
		my (%genes,%antisense);
		my $length_thish;
		my $info_result;
		#==========================================#
		#                                          #
		#           get gene_start                 #
		#           get gene_end                   #
		#                                          #
		#==========================================#

		my ($antisense,$intergenic,$sense)=(0,0,0);
		for my $site ($start..$end){
			if(exists $gtf_site{$strand}{$site}{gene}){
				foreach my $gene_id (keys %{$gtf_site{$strand}{$site}{gene}}) {
					$genes{$gene_id}=1;
					$sense=1;
				}
			}elsif(exists $gtf_site{$strand_v}{$site}{gene}){
				foreach my $gene_id (keys %{$gtf_site{$strand_v}{$site}{gene}}) {
					$antisense{$gene_id}=1;
					$antisense=1;
				}
			}else{
				$intergenic=1;
			}
		}

		my @gene_count=(keys %genes);
		my @v_gene_count=(keys %antisense);

		if($sense==1){
			if(@gene_count>1){
				$flag=3;
				@gene_id_this_lise=@gene_count;
			}else{
				$flag=1;
				$gene_id_this_lise=$gene_count[0];
			}
		}else{
			if($antisense==1){
				$gene_id_this_lise=join(";",@v_gene_count);
				$flag=2;
				$length_thish=$end-$start+1;
				$info_result= $name."	$gene_id_this_lise	$chrom	$strand	$start	$end	".($end-$start+1)."	antisense	$start	$end\n";
			}else{
				if($intergenic==1){
					$flag=2;
					$length_thish=$end-$start+1;
					$info_result=  $name."	NA	$chrom	$strand	$start	$end	".($end-$start+1)."	intergenic	$start	$end\n";
				}else{
					$flag=2;
					print "error : unknown reason1 for $name\n";
				}
			}
		}

		#==========================================#
		#      check circRNA class in one gene     #
		#==========================================#
		if($flag==1){
			my @exon_start_site;
			my @exon_end_site;
			my $type="type";
			my $type_exon=0;
			my $type_intron=0;
	
			for my $site ($start..$end){
				if(exists $gtf_site{$strand}{$site}{exon}){
					if($type eq "intron"){
						my $exon_start_site=$site;
						push @exon_start_site,$exon_start_site;
					}
					$type="exon";
					$type_exon=1;
				}else{
					if($type eq "exon"){
						my $exon_end_site=$site-1;
						push @exon_end_site,$exon_end_site;
					}
					$type="intron";
					$type_intron=1;
					}
			}

			if(exists $gtf_site{$strand}{$start}{exon}){
				unshift @exon_start_site,$start;
			}else{
				if($type_exon==1){
					shift @exon_start_site;
					#shift @exon_end_site;
				}
				unshift @exon_start_site,$start;
			}
			if(exists $gtf_site{$strand}{$end}{exon}){
				push @exon_end_site,$end;
			}else{
				if($type_exon==1){
					#pop @exon_start_site;
					pop @exon_end_site;
				}
				push @exon_end_site,$end;
			}
			print "error1: exon count error for $name \n" if(@exon_start_site != @exon_end_site);
			my $exon_start_sites=join(",",@exon_start_site);
			my $exon_end_sites=join(",",@exon_end_site);
			$length_thish=&splice_length($exon_start_sites,$exon_end_sites);
			
			if((exists $gtf_site{$strand}{$start}{exon})&&(exists $gtf_site{$strand}{$end}{exon})){
				if($type_intron==1){
					$info_result=  $name."	$gene_id_this_lise	$chrom	$strand	$start	$end	$length_thish	annot_exons	$exon_start_sites	$exon_end_sites\n";
				}else{
					$info_result=  $name."	$gene_id_this_lise	$chrom	$strand	$start	$end	$length_thish	one_exon	$exon_start_sites	$exon_end_sites\n";
				}
			}else{
				if($type_exon==1){
					$info_result=  $name."	$gene_id_this_lise	$chrom	$strand	$start	$end	$length_thish	intron_exon	$exon_start_sites	$exon_end_sites\n";
				}else{
					$info_result=  $name."	$gene_id_this_lise	$chrom	$strand	$start	$end	$length_thish	intronic	$exon_start_sites	$exon_end_sites\n";
				}
			}
		}elsif($flag==3){
			my @gene_id_flag3;
	
	
			# (@gene_id_flag3) sort gene of relative circRNA based on gene starts
			foreach my $site (sort{$a<=>$b}(keys %{$gtf_gene{$strand}{start}})) {
				my $c=0;
				foreach my $gene_tmp (keys %{$gtf_gene{$strand}{start}{$site}}) {
					if(exists $genes{$gene_tmp}){
						$c++;
						print  "Start : sam start with two genes for $name\n" if($c>1);
						push @gene_id_flag3,$gene_tmp;
					}
				}
			}

			my @exon_start_site;
			my @exon_end_site;
			my $type="type";
			my $type_exon=0;
			my $type_intron=0;
			my $start_gene=$gene_id_flag3[0];
			my $end_gene=$gene_id_flag3[((scalar(@gene_id_flag3))-1)];
			my $all_genes=join(";",@gene_id_flag3);
			#print "check Begin: $name\n	Start: ".(join(";",@exon_start_site))."------End: ".(join(";",@exon_end_site))."\n";
#====================================================================================
			for my $site ($start..$end){
				if(exists $gtf_site{$strand}{$site}{exon}){
					if($type eq "intron"){
						my $exon_start_site=$site;
						push @exon_start_site,$exon_start_site;
					}
					$type="exon";
					$type_exon=1;
				}else{
					if($type eq "exon"){
						my $exon_end_site=$site-1;
						push @exon_end_site,$exon_end_site;
					}
					$type="intron";
					$type_intron=1;
					}
			}
			if(exists $gtf_site{$strand}{$start}{exon}){
				unshift @exon_start_site,$start;
			}else{
				if($type_exon==1){
					shift @exon_start_site;
					#shift @exon_end_site;
				}
				unshift @exon_start_site,$start;
			}

			if(exists $gtf_site{$strand}{$end}{exon}){
				push @exon_end_site,$end;
			}else{
				if($type_exon==1){
					#pop @exon_start_site;
					pop @exon_end_site;
				}
				push @exon_end_site,$end;
			}
			print "error1: exon count error for $name \n" if(@exon_start_site != @exon_end_site);
			my $exon_start_sites=join(",",@exon_start_site);
			my $exon_end_sites=join(",",@exon_end_site);
			$length_thish=&splice_length($exon_start_sites,$exon_end_sites);
			
			if((exists $gtf_site{$strand}{$start}{exon})&&(exists $gtf_site{$strand}{$end}{exon})){
				if($type_intron==1){
					$info_result=  $name."	$all_genes	$chrom	$strand	$start	$end	$length_thish	annot_exons	$exon_start_sites	$exon_end_sites\n";
				}else{
					$info_result=  $name."	$all_genes	$chrom	$strand	$start	$end	$length_thish	one_exon	$exon_start_sites	$exon_end_sites\n";
				}
			}else{
				if($type_exon==1){
					$info_result=  $name."	$all_genes	$chrom	$strand	$start	$end	$length_thish	intron_exon	$exon_start_sites	$exon_end_sites\n";
				}else{
					$info_result=  $name."	$all_genes	$chrom	$strand	$start	$end	$length_thish	intronic	$exon_start_sites	$exon_end_sites\n";
				}
			}
#====================================================================================

		}else{
			if($flag == 0){
				print "No info: for $name\n";
			}
		}
		next if($length_thish>100000);
		my $gtf_info=&info2gtf($info_result);
		my $exp_result="$name";
		foreach my $sample_single (sort(keys %all_sample)) {
			my $exp_single=$sample{$sample_single}||"0";
			$exp_result.="\t$exp_single";
	
		}
		print REXP $exp_result."\n";
		print RBED $this_bed."\n";
		print R $info_result;
		print RGTF $gtf_info;
	}
	
	
}



close R;
close RBED;
close RGTF;
close REXP;

#==============================================================
#    output results
#==============================================================

sub splice_length{
	my ($starts,$ends)=@_;
	my @starts=split(",",$starts);
	my @ends=split(",",$ends);
	my $l=(scalar @starts)-1;
	my $sum=0;
	print  "error: exon count for  \n" if(@starts != @ends);
	for my $index (0..$l) {
		my $l1=$ends[$index]-$starts[$index]+1;
		$sum+=$l1;
	}
	return($sum);
}

sub info2gtf{
	my $info=$_[0];
	chomp($info);
	my @info=split("\t",$info);
	my ($name,$all_genes,$chrom,$strand,$start,$end,$length_thish,$type,$exon_start_sites,$exon_end_sites)=@info;
	my @starts=split(",",$exon_start_sites);
	my @ends=split(",",$exon_end_sites);
	my $gtf_this="$chrom	circ	gene	$start	$end	.	$strand	$type	gene_id \"$name\"; source_gene \"$all_genes\";\n";
	my $n=0;
	foreach my $site (sort{$a<=>$b}(@starts)) {
		my $s1=$starts[$n];
		my $s2=$ends[$n];
		$n++;
		my $a="$chrom	circ	exon	$s1	$s2	.	$strand	$type	gene_id \"$name\"; transcript_id \"$name\"; source_gene \"$all_genes\"; exon_number \"$n\"\n";
		$gtf_this.=$a;
	}
	return($gtf_this);
}


#my %gtf_site;
#my %gtf_gene;
# $gtf_all[$d[0]]
sub gtf_chr{
	my $gtf_content=$_[0];
	my (%gtf_gene,%gtf_site);
	my @gtf_content=split("\n",$gtf_content);
	foreach my $line (@gtf_content) {
		my @d=split("\t",$line);
		my ($start,$end,$strand)=($d[3],$d[4],$d[6]);
		my ($gene_id,$exon_id,$exon_number);
		if($d[8]=~/gene_id \"([^\"]+)\"/){$gene_id=$1};
		if($d[2] eq "gene"){
			$gtf_gene{$strand}{start}{$start}{$gene_id}=1;
			$gtf_gene{$strand}{end}{$end}{$gene_id}=1;
			for my $site ($start..$end){
				$gtf_site{$strand}{$site}{gene}{$gene_id}=1;
				#print "check gene $strand $site $gene_id \n";
			}
		}elsif($d[2] eq "exon"){
			if($d[8]=~/exon_number \"([^\"]+)\"/){$exon_number=$1};
			if($d[8]=~/exon_id \"([^\"]+)\"/){$exon_id=$1};
			
			$gtf_site{$strand}{$start}{exon_start}{$gene_id}{$exon_id}=1;
			$gtf_site{$strand}{$end}{exon_end}{$gene_id}{$exon_id}=1;
	
			for my $site ($start..$end){
				$gtf_site{$strand}{$site}{exon}{$gene_id}{$exon_id}=1;
				#my @key=(keys %{$gtf_site{$strand}{$site}{exon}});
				#die "More gene in $site , for $gene_id, and $key[0] $key[1]\n" if(@key>1);
			}
		}
	}
	my $test=\%gtf_site;
	my $test2=\%gtf_gene;

	return($test,$test2);
}

