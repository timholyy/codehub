#!perl -w 
use strict;

my $usage=<<"USAGE";
	USAGE:
		perl $0 <GFF_form_ncbi> <out_dir> <gi>
USAGE

die $usage if(@ARGV<2);

my $gi_file;
my %gi;
if(@ARGV==3){
	$gi_file=$ARGV[2];
	%gi=%{&GI($gi_file)};
}


my $p=0;
my %rna2gene;
my %region;
if($ARGV[0]=~/gz$/){
	open F,"gunzip -dc $ARGV[0]|";
}else{
	open F,"$ARGV[0]";
}

my %gene_biotype;
open R,">$ARGV[1]/GTF";
open A,">$ARGV[1]/anno_pre";
open R1,">$ARGV[1]/gene_info";
print R1 "gene_id	Name	GeneID\n";
while (<F>) {
	next if(/^\#/);
	chomp;
	my ($gene_id,$transcript_id,$Name,$GeneID,$gene_biotype,$locus_tag);
	my @d=split(/\t/,$_);
	if(exists $gi{$d[0]}){
		$d[0]=$gi{$d[0]};
	}

	next if($d[2] eq "match");
	next if($d[2] eq "cDNA_match");
	#next if($d[2] eq "region");
	if($d[2] eq "gene"){
	
		if($d[8]=~/ID=([^;]+);/){
			$gene_id=$1;
			$rna2gene{$gene_id}=$gene_id;
		}else{
			print "no gene_id for \n\t\t$_\n";
		}
		if($d[8]=~/;locus_tag=([^;]+)/){
			$locus_tag=$1;
		}

		if($d[8]=~/Name=([^;]+);?/){
			$Name=$1;
		}else{
			$Name="-";
		}

		if($d[8]=~/gene_biotype=([^;]+)/){
			$gene_biotype=$1;
		}else{
			$gene_biotype="protein_coding";
			print "default:protein_coding, but no gene_biotype for \n\t\t$_\n";
		}
		$gene_biotype{$gene_id}=$gene_biotype;
		if($d[8]=~/GeneID:([^,;]+)/){
			$GeneID=$1;
			$d[8]="gene_id \"$gene_id\"; gene_name \"$locus_tag\"; GeneID \"$GeneID\"; gene_biotype \"$gene_biotype\"; ";
			print R1 "$gene_id	$locus_tag	$GeneID\n" if($gene_biotype eq "protein_coding");
		}else{
			$locus_tag=$locus_tag||"-";
			$d[8]="gene_id \"$gene_id\"; gene_name \"$locus_tag\"; gene_biotype \"$gene_biotype\"; ";
			print R1 "$gene_id	$locus_tag	-\n" if($gene_biotype eq "protein_coding");
			#print "no GeneID for \n\t\t$_\n";
		}
		print R (join("\t",@d))."\n";
		my $ll=$d[4]-$d[3];
		if($Name eq $locus_tag){$Name="-"};
		print A "$locus_tag	$d[0]	$d[3]	$d[4]	$d[6]	$ll	$locus_tag\n";
		#print A "$locus_tag	$d[0]	$d[3]	$d[4]	$d[6]	$ll	$Name	GO	KEGG	EC	eggClass	egg	Description	NCBI_GI UniProtID\n";

	}elsif(($d[2] eq "mRNA")||($d[2] eq "tmRNA")||($d[2] eq "SRP_RNA")||($d[2] eq "RNase_P_RNA")||($d[2] eq "ncRNA")||($d[2] eq "tRNA")||($d[2] eq "rRNA")||($d[2] eq "transcript")||($d[2] eq "C_gene_segment")||($d[2] eq "primary_transcript")||($d[2] eq "V_gene_segment")||($d[2] eq "lnc_RNA")){
		$d[2]="transcript";
		if($d[8]=~/ID=([^;]+);/){
			$transcript_id=$1;
		}else{
			print "no transcript_id for \n\t\t$_\n";
		}

		if($d[8]=~/Parent=([^;]+);/){
			$gene_id=$1;
		}else{
			print "no gene_id for \n\t\t$_\n";
		}

		if($d[8]=~/gene=([^;]+);/){
			$Name=$1;
		}else{
			$Name="-";
		}


		if((exists $rna2gene{$transcript_id}) && ($rna2gene{$transcript_id} ne $gene_id)){
			print "error: for $transcript_id : is both $rna2gene{$transcript_id} and $gene_id\n";
		}
		$rna2gene{$transcript_id}=$gene_id;
		if($d[8]=~/GeneID:([^,;]+)/){
			$GeneID=$1;
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; Name \"$Name\"; GeneID \"$GeneID\";"
		}else{
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; Name \"$Name\";"
			#print "no GeneID for \n\t\t$_\n";
		}
		print R (join("\t",@d))."\n";

	}elsif($d[2] eq "exon"){
		if($d[8]=~/Parent=([^;]+);/){
			$transcript_id=$1;
		}else{
			print "no transcript_id for \n\t\t$_\n";
		}

		if($d[8]=~/gene=([^;]+);/){
			$Name=$1;
		}else{
			$Name="-";
		}
		if(exists $rna2gene{$transcript_id}){
			$gene_id=$rna2gene{$transcript_id};
		}else{
			$gene_id=$transcript_id;
			$transcript_id="rna_".$transcript_id;
			### "no gene_id for $_\n";
		}
		unless(exists $gene_biotype{$gene_id}){
			$gene_biotype{$gene_id}="-";
		}
		if($d[8]=~/GeneID:([^;,]+)/){
			$GeneID=$1;
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; gene_name \"$Name\"; GeneID \"$GeneID\"; gene_biotype \"$gene_biotype{$gene_id}\";";
		}else{
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; gene_name \"$Name\"; gene_biotype \"$gene_biotype{$gene_id}\";";
			#print "no GeneID for \n\t\t$_\n";
		}
		print R (join("\t",@d))."\n";

	}elsif($d[2] eq "CDS"){
		my $ID;
		if($d[8]=~/ID=([^;]+);/){
                        $ID=$1;
                }else{
                        print "no ID for \n\t\t$_\n";
                }

		if($d[8]=~/Parent=([^;]+);/){
			$transcript_id=$1;
		}else{
			$transcript_id=$ID;
			print "no transcript_id and add reltive mRNA for \n\t\t$_\n";
		}

		if($d[8]=~/gene=([^;]+);/){
			$Name=$1;
		}else{
			$Name="-";
		}

		
		if(exists $rna2gene{$transcript_id}){
			$gene_id=$rna2gene{$transcript_id};
		}else{
			if($transcript_id =~ /gene/){$gene_id=$transcript_id};
			
			$gene_id="gene_".$transcript_id unless($transcript_id =~ /^gene/);
			$transcript_id="rna_".$transcript_id;
		}
		unless(exists $gene_biotype{$gene_id}){$gene_biotype{$gene_id}="-"};
		if($d[8]=~/GeneID:([^;,]+)/){
			$GeneID=$1;
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; gene_name \"$Name\"; GeneID \"$GeneID\"; gene_biotype=\"protein_coding\";";
		}else{
			$d[8]="gene_id \"$gene_id\"; transcript_id \"$transcript_id\"; gene_name \"$Name\"; gene_biotype=\"protein_coding\";";
			#print "no GeneID for \n\t\t$_\n";
		}
		$d[2]="gene";
		print R (join("\t",@d))."\n" if($gene_id =~/cds/);
		$d[2]="exon";
		print R (join("\t",@d))."\n";
		$d[2]="CDS";
                print R (join("\t",@d))."\n";


	}elsif($d[2] eq "region"){
		$region{$d[0]}=$d[4];
	}elsif($d[2] eq "region"){
		$region{$d[0]}=$d[4];
	}elsif(($d[2] eq "riboswitch")or($d[2] eq "repeat_region")or($d[2] eq "sequence_feature")){
		next;
	}else{
		print "error for $_\n";
		#print R (join("\t",@d))."\n";
	}

}
close F;
close R;
close A;
close R1;



sub GI{
	my $gi_file=$_[0];
	my %gi;
	my $i=0;
	open G,$gi_file;
	while (<G>) {
	        chomp;
	        next unless(/\S/);
	        my ($gi,$ref)=split(/\t/,$_);
	        my $head="gi|$gi|ref|$ref|";
	        if($gi eq "unknown"){
	                $i++;
	                my $gi_tmp=900000000+$i;
	                my $ref_tmp=90000+$i;
	                $head="gi|$gi_tmp|ref|NC_$ref_tmp.1| $ref"
	        }
	
	        #print "$head\n\n";
	        $gi{$ref}=$head;
	}
	close G;
	return(\%gi);
}
