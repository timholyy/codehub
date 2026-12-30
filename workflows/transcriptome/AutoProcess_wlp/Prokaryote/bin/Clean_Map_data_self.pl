#!perl -w
use strict;
use Getopt::Long;
my ($i,$O);
GetOptions(
                "i=s"=>\$i,
                "O=s"=>\$O
				);
my $usage=<<"USAGE";
	USAGE:
		perl $0 -i <> -O <>
		-i files, contain sample name,and *.summary(from cleandata), *.bamstat(from "bam_stat.py"), *.map.txt("Mapped_regoin_stat_wlp.pl")
			i.e.
				25C1	25C1.summary	25C1.bamstat	25C1.map.txt
				25C2	25C2.summary	25C2.bamstat	25C2.map.txt

		-O  directory of output file

USAGE
die $usage unless($i && $O);
my ($N,$S,$M,$B)=&File($i);

my $summary=&CleanData($S,$N);
my $map_count=&Map_Count($M,$N);

my $bam_stat=&BamStat($B,$N);
&OutDir($O);
&OutPut($summary,$map_count,$bam_stat,$O,$N);



sub OutDir{
        my $out_dir=$_[0];
        my $sys;
        $sys.="\n mkdir $out_dir";
        unless(-e $out_dir){system(`$sys`)};
}


sub File{
	my $file=$_[0];
	my (@N,@S,@M,@B);

	open F,$file;
	while (<F>) {
		next unless(/\S/);
		my @d=split(/\t/,$_);
		push @N,$d[0];
		push @S,$d[1];
		push @B,$d[2];
		push @M,$d[3];
	}
	close F;
	my $N=join(",",@N);
	my $S=join(",",@S);
	my $B=join(",",@B);
	my $M=join(",",@M);
	return($N,$S,$M,$B)
}

sub Map_Count{
	my @map_count=split(",",$_[0]);
	my @sample=split(",",$_[1]);
	my %map_count;
	foreach my $i (0..$#map_count) {
		open F,$map_count[$i];
		my ($Gene,$Inter,$mRNA,$rRNA,$tRNA,$sRNA,$ncRNA);
		while (<F>) {
			next unless(/\S/);
			chomp;
			if(/^Gene.+\t(\d+)$/){
				$Gene=$1;
			}elsif(/^Inter.+\t(\d+)$/){
				$Inter=$1;
			}elsif(/^mRNA.+\t(\d+)$/){
				$mRNA=$1;
			}elsif(/^rRNA.+\t(\d+)$/){
				$rRNA=$1;
			}elsif(/^tRNA.+\t(\d+)$/){
				$tRNA=$1;
			}elsif(/^sRNA.+\t(\d+)$/){
				$sRNA=$1;
			}elsif(/^ncRNA.+\t(\d+)$/){
				$ncRNA=$1;
			}
		}
		close F;
		$map_count{$sample[$i]}{Gene}=$Gene;
		$map_count{$sample[$i]}{Inter}=$Inter;
		$map_count{$sample[$i]}{mRNA}=$mRNA;
		$map_count{$sample[$i]}{rRNA}=$rRNA;
		$map_count{$sample[$i]}{tRNA}=$tRNA;
		$map_count{$sample[$i]}{sRNA}=$sRNA;
		$map_count{$sample[$i]}{ncRNA}=$ncRNA;
	}
	return(\%map_count);
}

sub CleanData{
	my @summary=split(",",$_[0]);
	my @name=split(",",$_[1]);
	my %summary;
	foreach my $i (0..$#summary) {
		open F,$summary[$i];
		while (<F>) {
			next unless(/\S/);
			chomp;
			#my ($raw_read,$raw_base,$N,$raw_GC,$Q20,$Q30,$clean_read,$clean_base,$clean_GC,$rate_read,$rate_base)=(split("\t",$_))[2,3,6,8,11,13,15,16,21,27,28];
			#my ($raw_read,$raw_base,$N,$raw_GC,$Q20,$Q30,$clean_read,$clean_base,$clean_GC,$rate_read,$rate_base)=(split("\t",$_))[1,2,5,7,10,12,13,14,19,25,26];
			my ($raw_read,$raw_base,$Q30_base,$N,$Q20,$Q30,$clean_read,$clean_base,$clean_GC,$rate_read,$rate_base)=(split("\t",$_))[1,2,11,5,10,12,13,14,19,25,26];
			$summary{$name[$i]}{raw_read}=$raw_read;
			$summary{$name[$i]}{raw_base}=$raw_base;
			$summary{$name[$i]}{N}=$N;
			$summary{$name[$i]}{Q30_base}=$Q30_base;
			$summary{$name[$i]}{Q20}=$Q20;
			$summary{$name[$i]}{Q30}=$Q30;

			$summary{$name[$i]}{clean_read}=$clean_read;
			$summary{$name[$i]}{clean_base}=$clean_base;
			$summary{$name[$i]}{clean_GC}=$clean_GC;
			$summary{$name[$i]}{rate_read}=$rate_read;
			$summary{$name[$i]}{rate_base}=$rate_base;
		}
		close F;
	}
	return(\%summary);
}

sub BamStat{
	my @summary=split(",",$_[0]);
	my @sample=split(",",$_[1]);
	my %summary;
	my %bam_stat;
	foreach my $i (0..$#summary) {
		open F,$summary[$i];
		my ($multiple,$events,$unique);
		while (<F>) {
			next unless(/\S/);
			chomp;
			if(/Total records.*\s+(\d+)$/){
				my $events=$1;
			}elsif(/non-unique.+\s+(\d+)$/){
				$multiple=$1;
			}elsif(/\(unique.+\s+(\d+)$/){
				$unique=$1;
			}
		}
		close F;
		$bam_stat{$sample[$i]}{"events"}=$events;
		$bam_stat{$sample[$i]}{"multiple"}="$multiple";
		$bam_stat{$sample[$i]}{"unique"}="$unique";
	}
	return(\%bam_stat);
}


sub OutPut{
	my %summary=%{$_[0]};
	my %map_count=%{$_[1]};
	my %bam_stat=%{$_[2]};
	my $outdir=$_[3];
	my @samples=split(",",$_[4]);
	my $table_raw="$outdir/Raw_data.txt";
	my $table_clean="$outdir/Clean_data.txt";
	my $table_Map="$outdir/MapCount.txt";
	my $table_Gene="$outdir/MapGene.txt";

	open R1,">$table_raw";
	print R1 "Sample	Reads Num.	Bases (bp)	Q30 (bp)	N (%)	Q20 (%)	Q30 (%)\n";
	foreach my $sample (@samples ) {
		my $raw_read=$summary{$sample}{raw_read};
		my $raw_base=$summary{$sample}{raw_base};
		#my $N=100*(substr($summary{$sample}{N},0,6));
		#my $raw_GC=100*(substr($summary{$sample}{raw_GC},0,6));
		#my $Q20=100*(substr($summary{$sample}{Q20},0,6));
		#my $Q30=100*(substr($summary{$sample}{Q30},0,6));

		my $N=$summary{$sample}{N};
		my $Q30_base=$summary{$sample}{Q30_base};
		my $Q20=$summary{$sample}{Q20};
		my $Q30=$summary{$sample}{Q30};

		printf R1 ("$sample	$raw_read	$raw_base	$Q30_base	%.2f	%.2f	%.2f\n",$N,$Q20,$Q30);
#		print R1 $term;
	}
	close R1;

	open R2,">$table_clean";
	print R2 "Sample	Clean Reads No.	Clean Data (bp)	Clean Reads (%)	Clean Data (%)\n";
	foreach my $sample (@samples ) {
		my $clean_read=$summary{$sample}{clean_read};
		my $clean_base=$summary{$sample}{clean_base};
		#my $clean_GC=100*(substr($summary{$sample}{clean_GC},0,6));
		#my $rate_read=100*(substr($summary{$sample}{rate_read},0,6));
		#my $rate_base=100*(substr($summary{$sample}{rate_base},0,6));

		#my $clean_GC=$summary{$sample}{clean_GC};
		my $rate_read=$summary{$sample}{rate_read};
		my $rate_base=$summary{$sample}{rate_base};
		printf R2 ("$sample	$clean_read	$clean_base	%.2f	%.2f\n",$rate_read,$rate_base);
#		print R2 $term;
	}
	close R2;

	open R3,">$table_Map";
	print R3 "Sample	Useful Reads	Total Mapped Reads	(%) 	Uniquely Mapped Reads	(%)	Multiple Mapped Reads	(%)\n";
	foreach my $sample (@samples) {
		my $clean_read=$summary{$sample}{clean_read};
		my $multiple=$bam_stat{$sample}{"multiple"};
		my $unique=$bam_stat{$sample}{"unique"};
		my $total_map=$multiple+$unique;
#		my $multiple_rate=100*(substr($multiple/$total_map,0,6));
#		my $unique_rate=100*(substr($unique/$total_map,0,6));
#		my $total_map_rate=100*(substr($total_map/$clean_read,0,6));
		my $multiple_rate=100*$multiple/$total_map;
		my $unique_rate=100*$unique/$total_map;
		my $total_map_rate=100*$total_map/$clean_read;
		
		printf R3 ("$sample	$clean_read	$total_map	%.2f	$unique	%.2f	$multiple	%.2f\n",$total_map_rate,$unique_rate,$multiple_rate);
#		print R3 $term;
	}
	close R3;

	open R4,">$table_Gene";
	print R4 "Sample	Total Mapped Reads	InterGene	(%)	Gene	(%)	mRNA	(%)	rRNA	(%)	tRNA	(%)	sRNA	(%)	ncRNA	(%)\n";
	foreach my $sample (@samples ) {
		my $clean_read=$summary{$sample}{clean_read};
		my $total_map=$bam_stat{$sample}{"unique"}+$bam_stat{$sample}{"multiple"};
		my $Gene=$map_count{$sample}{Gene};
		my $Inter=$map_count{$sample}{Inter};
		my $mRNA=$map_count{$sample}{mRNA};
		my $rRNA=$map_count{$sample}{rRNA};
		my $tRNA=$map_count{$sample}{tRNA};
		my $sRNA=$map_count{$sample}{sRNA};
		my $ncRNA=$map_count{$sample}{ncRNA};

		my $Gene_rate=100*$Gene/$total_map;
		my $Inter_rate=100*$Inter/$total_map;
		my $mRNA_rate=100*$mRNA/$Gene;
		my $rRNA_rate=100*$rRNA/$Gene;
		my $tRNA_rate=100*$tRNA/$Gene;
		my $sRNA_rate=100*$sRNA/$Gene;
		my $ncRNA_rate=100*$ncRNA/$Gene;
		printf R4 ("$sample	$total_map	$Inter	%.2f	$Gene	%.2f	$mRNA	%.2f	$rRNA	%.2f	$tRNA	%.2f	$sRNA	%.2f	$ncRNA	%.2f\n",$Inter_rate,$Gene_rate,$mRNA_rate,$rRNA_rate,$tRNA_rate,$sRNA_rate,$ncRNA_rate);
#		print R4 $term;
	}
	close R4;
}
