use Getopt::Long;

my ($asm,$cds,$rrna,$trna,$nr,$cazy,$go,$kegg)= &parse_Params();
open(IN,$asm);
open(CDS,$cds);
open(RRNA,$rrna);
open(TRNA,$trna);
open(NR,$nr);
open(GO,$go);
open(KEGG,$kegg);
open(CAZY,$cazy);

my %hash_seq;
my $id;
while (<IN>) {
	chomp;
	s/[\r\n]+$//;
	if (/^>/){
		($id)=$_=~/^>(\S+)/;
		$hash_seq{$id}{seq}="";
	} else {
	    $_=~tr/atcgn/ATCGN/;
		$hash_seq{$id}{seq}.=$_;
	}
}



my %hash;
my %hash_gene;
my %hash_mrna;
my %hash_cds;
while(<CDS>){
	chomp;
	if(/^$/ || /^#/){next;}
	my @a=split(/\t/,$_);
	if($a[2] eq "gene"){
		my ($geneid)=$a[8]=~/ID=([^\;]+)/;
		push(@{$hash{$a[0]}{$a[3]}},$geneid);
		$hash_gene{$geneid}{start}=$a[3];
		$hash_gene{$geneid}{end}=$a[4];
		$hash_gene{$geneid}{strand}=$a[6];
		$hash_gene{$geneid}{type}="cds";
	}elsif($a[2] eq "mRNA"){
		my ($geneid)=$a[8]=~/Parent=([^\;]+)/;
		my ($mrnaid)=$a[8]=~/ID=([^\;]+)/;
		push(@{$hash_gene{$geneid}{mRNA}},$mrnaid);
		$hash_mrna{$mrnaid}{start}=$a[3];
		$hash_mrna{$mrnaid}{end}=$a[4];
		$hash_mrna{$mrnaid}{strand}=$a[6];
		
	}elsif($a[2] eq "CDS"){
		my ($mrnaid)=$a[8]=~/Parent=([^\;]+)/;
		my ($cdsid)=$a[8]=~/ID=([^\;]+)/;
		push(@{$hash_mrna{$mrnaid}{CDS}},$cdsid);
		$hash_cds{$cdsid}{start}=$a[3];
		$hash_cds{$cdsid}{end}=$a[4];
		$hash_cds{$cdsid}{strand}=$a[6];
	}else{
	}
}

=pod
JAEKOX010000100 EVM     gene    11534   11976   .       -       .       ID=JAEKOX010000100.g5
JAEKOX010000100 EVM     mRNA    11534   11976   .       -       .       ID=JAEKOX010000100.t5;Parent=JAEKOX010000100.g5
JAEKOX010000100 EVM     exon    11862   11976   .       -       .       ID=JAEKOX010000100.t5.exon1;Parent=JAEKOX010000100.t5
JAEKOX010000100 EVM     CDS     11862   11976   .       -       0       ID=JAEKOX010000100.t5.cds1;Parent=JAEKOX010000100.t5
JAEKOX010000100 EVM     exon    11534   11787   .       -       .       ID=JAEKOX010000100.t5.exon2;Parent=JAEKOX010000100.t5
JAEKOX010000100 EVM     CDS     11534   11787   .       -       2       ID=JAEKOX010000100.t5.cds2;Parent=JAEKOX010000100.t5
=cut

my $rrna_count=0;
my %hash_rrna;
while(<RRNA>){
	chomp;
	if(/^$/||/^#/){next;}
	my @a=split(/\t/,$_);
	$rrna_count++;
	my ($product)=$a[8]=~/product=([^\;]+)/;
	$geneid="$a[0].rrna$rrna_count";
	push(@{$hash{$a[0]}{$a[3]}},$geneid);
	$hash_gene{$geneid}{type}="rrna";
	$hash_gene{$geneid}{strand}=$a[6];
	$hash_gene{$geneid}{start}=$a[3];
	$hash_gene{$geneid}{end}=$a[4];
	$hash_rrna{$geneid}{start}=$a[3];
	$hash_rrna{$geneid}{end}=$a[4];
	$hash_rrna{$geneid}{strand}=$a[6];
	$hash_rrna{$geneid}{product}=$product;
}
=pod
JAEKOX010000017 barrnap:0.9     rRNA    57956   58071   2.6e-08 -       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    61378   61493   3.6e-10 -       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    63158   63273   1.2e-10 -       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    98534   98649   1.2e-10 +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    98715   98830   3.6e-10 +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    102881  102996  1.3e-09 +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    108284  108399  5.5e-09 +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000017 barrnap:0.9     rRNA    132301  132416  3e-09   +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000018 barrnap:0.9     rRNA    22769   22884   1.9e-07 +       .       Name=5S_rRNA;product=5S ribosomal RNA
JAEKOX010000018 barrnap:0.9     rRNA    22952   23067   4.3e-11 +       .       Name=5S_rRNA;product=5S ribosomal RNA
=cut

my %hash_trna;
while(<TRNA>){
	chomp;
	if(/^$/||/^#/){next;}
	my @a=split(/\t/,$_);
	my ($geneid)=$a[8]=~/gene=([^\;]+)/;
	my ($type)=$a[8]=~/tRNA_type=([^\;]+)/;
	my ($anticode)=$a[8]=~/Anti_codon=([^\;]+)/;
	push(@{$hash{$a[0]}{$a[3]}},$geneid);
	$hash_gene{$geneid}{type}="tRNA";
	$hash_gene{$geneid}{strand}=$a[6];
	$hash_gene{$geneid}{start}=$a[3];
	$hash_gene{$geneid}{end}=$a[4];
	$hash_trna{$geneid}{start}=$a[3];
	$hash_trna{$geneid}{end}=$a[4];
	$hash_trna{$geneid}{strand}=$a[6];
	$hash_trna{$geneid}{product}="tRNA-$type";
	$hash_trna{$geneid}{anti}=$anticode;
}

=pod
JAEKOX010000100 tRNAscan-SE1.3.1        tRNA    10091   10162   63.52   -       .       gene=JAEKOX010000100.trna1;tRNA_type=Gln;Anti_codon=CTG;length=72;Anticodon_at_tRNA_sequence_position=34-36;Anticodon_at_contig_sequence_position=10129-10127   GGTTCCATGGTCTAACGG
JAEKOX010000104 tRNAscan-SE1.3.1        tRNA    36017   36106   68.36   +       .       gene=JAEKOX010000104.trna2;tRNA_type=Pro;Anti_codon=AGG;length=90;Anticodon_at_tRNA_sequence_position=33-35;Anticodon_at_contig_sequence_position=36049-36051   GGTCTGGTGGTCTAGTGG
JAEKOX010000104 tRNAscan-SE1.3.1        tRNA    36213   36302   67.58   +       .       gene=JAEKOX010000104.trna3;tRNA_type=Pro;Anti_codon=AGG;length=90;Anticodon_at_tRNA_sequence_position=33-35;Anticodon_at_contig_sequence_position=36245-36247   GGTCTGGTGGTCTAGTGG
JAEKOX010000104 tRNAscan-SE1.3.1        tRNA    649     748     74.08   -       .       gene=JAEKOX010000104.trna4;tRNA_type=Ile;Anti_codon=AAT;length=100;Anticodon_at_tRNA_sequence_position=35-37;Anticodon_at_contig_sequence_position=714-712      GCTTCCGTAGCTCAGTTG
JAEKOX010000108 tRNAscan-SE1.3.1        tRNA    101186  101267  70.83   +       .       gene=JAEKOX010000108.trna5;tRNA_type=Val;Anti_codon=TAC;length=82;Anticodon_at_tRNA_sequence_position=34-36;Anticodon_at_contig_sequence_position=101219-101221 GACTATGTGGCGCAGTGG
JAEKOX010000108 tRNAscan-SE1.3.1        tRNA    125091  125172  57.44   +       .       gene=JAEKOX010000108.trna6;tRNA_type=Gly;Anti_codon=GCC;length=82;Anticodon_at_tRNA_sequence_position=33-35;Anticodon_at_contig_sequence_position=125123-125125 GCGTGAATGGTTTAGTGG
JAEKOX010000111 tRNAscan-SE1.3.1        tRNA    24310   24395   71.53   -       .       gene=JAEKOX010000111.trna7;tRNA_type=Val;Anti_codon=AAC;length=86;Anticodon_at_tRNA_sequence_position=35-37;Anticodon_at_contig_sequence_position=24361-24359   GGT
=cut

my %hash_nr;
while(<NR>){
	chomp;
	my @a=split(/\t/,$_);
	my ($des)=$a[6]=~/([^\[]+) \[/;
	$hash_nr{$a[0]}{NR}=$des;
}

my %hash_go;
while(<GO>){
	chomp;
	my @a=split(/\t/,$_);
	push(@{$hash_go{$a[0]}},$a[1]);
}

my %hash_kegg;
while(<KEGG>){
	chomp;
	my @a=split(/\t/,$_);
	$hash_kegg{$a[0]}=$a[1];
}

my %hash_cazy;
while(<CAZY>){
	chomp;
	my @a=split(/\t/,$_);
	$hash_cazy{$a[0]}=$a[1];
}

my ($sample)=$asm=~/\/([^\/]+)\.fasta/;
`mkdir -p output_${sample}`;

foreach my $x (sort keys %hash){
	#chr:$x
	#split seq
	open(OUTSEQ,">output_${sample}/${x}.fa");
	print OUTSEQ ">$x\n$hash_seq{$x}{seq}\n";
	close(OUTSEQ);
	#split tbl
	open(OUTTBL,">output_${sample}/${x}.tbl");
	print OUTTBL ">Feature $x\n";
	#遍历染色体中的起始坐标
	foreach my $y (sort {$a<=>$b} keys %{$hash{$x}}){
		#start pos:$y
		#遍历每个起始坐标中的基因，数据为数据[g1,g2,g3]
		foreach my $z (@{$hash{$x}{$y}}){
			#先输出基因信息 gene:$z
			if($hash_gene{$z}{strand} eq "+"){
				print OUTTBL "$hash_gene{$z}{start}\t$hash_gene{$z}{end}\tgene\n";
				print OUTTBL "\t\t\tgene\t$z\n";
			}else{
				print OUTTBL "$hash_gene{$z}{end}\t$hash_gene{$z}{start}\tgene\n";
				print OUTTBL "\t\t\tgene\t$z\n";
			}
			#根据类型输出具体的信息
			if($hash_gene{$z}{type} eq "cds"){
				foreach my $j (@{$hash_gene{$z}{mRNA}}){
					#mrnaid:$j
					my $key=0;
					foreach my $k (@{$hash_mrna{$j}{CDS}}){
						#cdsid:$k
						$key++;
						if($key==1){
							if($hash_cds{$k}{strand} eq "+"){
								print OUTTBL "$hash_cds{$k}{start}\t$hash_cds{$k}{end}\tCDS\n";
							}else{
								print OUTTBL "$hash_cds{$k}{end}\t$hash_cds{$k}{start}\tCDS\n";
							}
						}else{
							if($hash_cds{$k}{strand} eq "+"){
								print OUTTBL "$hash_cds{$k}{start}\t$hash_cds{$k}{end}\n";
							}else{
								print OUTTBL "$hash_cds{$k}{end}\t$hash_cds{$k}{start}\n";
							}							
						}
					}
					#输出相关只是信息
					print OUTTBL "\t\t\tgene\t$z\n";
					print OUTTBL "\t\t\tcodon_start\t1\n";
					print OUTTBL "\t\t\ttransl_table\t1\n";
					#NR
					if(exists $hash_nr{$j}){
						print OUTTBL "\t\t\tproduct\t$hash_nr{$j}{NR}\n";
					}else{
						print OUTTBL "\t\t\tproduct\tprotein\n";
					}
					#GO
					if(exists $hash_go{$j}){
						foreach my $l(@{$hash_go{$j}}){
							print OUTTBL "\t\t\tdb_xref\t$l\n";
						}
					}
					#KEGG
					if(exists $hash_kegg{$j}){
						print OUTTBL "\t\t\tnote\tKEGG:$hash_kegg{$j}\n";
					}
					#CAZY

				}
			}elsif($hash_gene{$z}{type} eq "trna"){
				if($hash_gene{$z}{strand} eq "+"){
					print OUTTBL "$hash_trna{$z}{start}\t$hash_trna{$z}{end}\ttRNA\n";				
				}else{
					print OUTTBL "$hash_trna{$z}{end}\t$hash_trna{$z}{start}\ttRNA\n";
				}
				#输出其他信息
				print OUTTBL "\t\t\tproduct\t$hash_trna{$z}{product}\n";
				print OUTTBL "\t\t\tanticodon\t$hash_trna{$z}{anti}\n";
			}elsif($hash_gene{$z}{type} eq "rrna"){
				if($hash_gene{$z}{strand} eq "+"){
					print OUTTBL "$hash_rrna{$z}{start}\t$hash_rrna{$z}{end}\trRNA\n";				
				}else{
					print OUTTBL "$hash_rrna{$z}{end}\t$hash_rrna{$z}{start}\trRNA\n";
				}			
				#输出其他信息
				print OUTTBL "\t\t\tproduct\t$hash_rrna{$z}{product}\n";
			}else{
			}
		}
	}
	close(OUTTBL);
	my $cmd="/PERSONALBIO/Work/Genome/G08/Script/linux64.tbl2asn -i output_${sample}/${x}.fa -t /PERSONALBIO/Work/Genome/G08/Script/Fungi/Tools/template.sbt -j \"[gcode=1][topology=linear][organism=${sample}]\" -V b -f output_${sample}/${x}.tbl";
	#print "$cmd\n";
	system($cmd);
}

`cat output_${sample}/*gbf >${sample}_all.gbk`;

=pod
4817	4135	gene
			gene	scaffold1.g1
4817	4135	CDS
			gene	scaffold1.g1
			codon_start	1
			transl_table	1
			product	protein
			db_xref	GO:12345
			db_xref	GO:56789
			note	KO:K12345
			note	CAZY:GH
1299162	1299215	gene
			gene	scaffold1.g537
1299253	1299215	CDS
1299162	1298281
			gene	scaffold1.g537
			codon_start	1
			transl_table	1
			product	protein
207274  207202  gene
                        gene    tRNA-Phe
207274  207202  tRNA
            product tRNA-Phe
            inference       COORDINATES: profile:tRNAscan-SE1.3.1
            anticodon       (pos:207241..207239,aa:Phe,seq:gaa)


=cut






###########################SUB####################################
sub parse_Params {
	my ($asm,$cds,$rrna,$trna,$nr,$cazy,$go,$kegg);
	GetOptions(
		"a=s"=>\$asm,
		"c=s"=>\$cds,
		"r=s"=>\$rrna,
		"t=s"=>\$trna,
		"nr=s"=>\$nr,
		"cazy=s"=>\$cazy,
		"go=s"=>\$go,
        "kegg=s"=>\$kegg,
		);
	my $usage=<<"USAGE";
Usage:
	perl a.pl -a -c -r -t -nr -cazy -go -kegg
	-a    <string>    	 assembly
	-c    <string>       cds.gff3
	-r    <string>       rRNA.gff3
	-t    <string>       tRNA.gff3
	-nr   <string>       blast_nr.xls
	-cazy <string>       CAZY
	-go   <string>       GO
	-kegg <string>       KEGG


USAGE
	unless ( $asm ){
	print $usage;
	exit;
	}
	return($asm,$cds,$rrna,$trna,$nr,$cazy,$go,$kegg);
}


sub get_realpath {
	my $realpath=`realpath $_[0]`;
	chomp($realpath);
	return $realpath;
}

sub LOG {
	my $OUT=$_[0];
	my $info=$_[1];
	my $nowtime=&GetTime();
	print $OUT "[$nowtime]\t$info\n";
}


sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d:%02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

sub wait {
	my $file=$_[0];
	my $time=$_[1];
	$time||=60;
	$file=get_realpath($file);
	while( ! -e $file){
		sleep ($time);
	}
}


