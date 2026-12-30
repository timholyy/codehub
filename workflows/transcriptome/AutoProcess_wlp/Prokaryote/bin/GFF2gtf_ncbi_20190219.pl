#!perl -w 
use strict;

my $usage=<<"USAGE";
	USAGE:
		perl $0 <GFF_form_ncbi> <out_dir> <gi>
		outputfile: GTF, anno_pre, gene_info

USAGE

die $usage if(@ARGV<2);

my $gi_file;
my %gi;
if(@ARGV==3){
	$gi_file=$ARGV[2];
	%gi=%{&GI($gi_file)};
}


if($ARGV[0]=~/gz$/){
	open F,"gunzip -dc $ARGV[0]|";
}else{
	open F,"$ARGV[0]";
}

my %child_parent;
my %GTF;
my %all_IDs;
my %all_types;
print "\n[profile GTF] at ".localtime()."\n";
while (<F>) {
	next if(/^\#/);
	next unless(/\t/);
	chomp;
	my ($GTF,$child_parent,$all_types,$all_IDs)=&ATTR8($_,\%gi,\%GTF,\%child_parent,\%all_types,\%all_IDs);
	%GTF=%{$GTF};
	%all_IDs=%{$all_IDs};
	%child_parent=%{$child_parent};
	%all_types=%{$all_types};
}
print "\n[Done profile GTF] at ".localtime()."\n\n";
close F;

my @RNA_type=("transcript","mRNA","ncRNA","tRNA","rRNA","tmRNA","misc_RNA");
my @types=(@RNA_type,"CDS","exon","gene");

my $type_other="";
foreach my $type (keys %all_types) {
	my $flag=0;
	map {if($type eq $_){$flag=1}} @types;
	if($flag==0){
		$type_other.=" $type";
		push @RNA_type,$type;
	}
}
if($type_other){print "=================================================\n[WARNING] check this type:$type_other, \n\tor please contact wang lingping, for we cannot consider  these types. \n=================================================\n"};


sub child_parent{
	my %child_parent=%{$_[0]};
	my $id=$_[1];

	my $parent;
	my @parents=(keys %{$child_parent{$id}});
	if(@parents>1){
		die "[ERROR] >1 parents id for $id\n\n";
	}elsif(@parents==0){
		$parent=$id;
	}else{
		$parent=$parents[0];
	}
	return($parent);
}

#$GTF{$ID}{$type}{"strand"}

{
	#my %id;
	my %sets;
	#my ($gene_id,$RNA_id,$Name,$GeneID,$gene_biotype,$locus_tag);
	print "\n[Get all ID Info] at ".localtime()."\n";
	
	foreach my $id ((keys %{$all_IDs{"CDS"}}),(keys %{$all_IDs{"other"}}),(keys %{$all_IDs{"exon"}}),(keys %{$all_IDs{"RNA"}}),(keys %{$all_IDs{"gene"}})) {
	#foreach my $id(keys %GTF) {
		#foreach my $type (keys %{$GTF{$id}}) {
		#	print "\n\nstart---- $id\n";
		#}
		#print "$id\n";
		# next if(exists $id{$id});
		my ($gene_id,$RNA_id,$exon_id,$CDS_id,$biotype)=("","","","","");
		my (@gene_term_base,@RNA_term_base,@exon_term_base,@CDS_term_base);
		my ($gene_term,$RNA_term,$exon_term,$CDS_term)=("","","","");

		my ($flag_CDS,$flag_exon,$flag_RNA,$flag_gene)=(0,0,0,0);
		#$id=&child_parent(\%child_parent,$id);#其上层ID,或者本身
		#$id{$id}=1;
		#================= CDS ======================
		if (exists $GTF{$id}{"CDS"}) {
			# print "$id ----CDS\n";
			$flag_CDS=1;
			#$id{$id}=1;
			@CDS_term_base=@{$GTF{$id}{"CDS"}{"term_base"}};
			$CDS_term=$GTF{$id}{"CDS"}{"term"};
			$CDS_id=$id;
			$biotype="protein_coding";
			$id=&child_parent(\%child_parent,$id); #若有CDS，CDS的上层ID
		}
		#print "check $id------------$biotype\n";
		#foreach my $type_tmp (keys %{$GTF{$id}}) {
		#	print "$id---------$type_tmp\n\n";
		#}
		#	if(exists $GTF{$id}{"exon"}){
		#		print "$id is exon\n";
		#	}
		#================= exon ======================
		if(exists $GTF{$id}{"exon"}){
			# print "$id --- exon\n";
			#for my $tmp(keys %{$GTF{$id}{"exon"}}){
			#	print "$id	exon	".$tmp."\n";
			#}
			$flag_exon=1;
			$exon_id=$id;
			@exon_term_base=@{$GTF{$id}{"exon"}{"term_base"}};
			$exon_term=$GTF{$id}{"exon"}{"term"};
			
			$biotype=$GTF{$id}{"exon"}{"gene_biotype"}||$biotype;
			$id=&child_parent(\%child_parent,$id); #若有exon，exon的上层ID
		}
		#================= RNA ======================
		for my $RNA_type(@RNA_type) {
			#RNA
			if(exists $GTF{$id}{$RNA_type}){
				# print "$id ----$RNA_type\n";
				$flag_RNA=1;
				#$id{$id}=1;
				$RNA_id=$id;
				@RNA_term_base=@{$GTF{$id}{$RNA_type}{"term_base"}};
				$RNA_term=$GTF{$id}{$RNA_type}{"term"};

				#biotype优先级，本类别指定 > 其他类别指定 > RNA第三列的类型
				$biotype=$GTF{$id}{$RNA_type}{"gene_biotype"}||$biotype;
				$biotype=$biotype||$RNA_type;
				$GTF{$id}{$RNA_type}{"gene_biotype"}=$biotype;
				$id=&child_parent(\%child_parent,$id);#若有RNA，RNA的上层ID
			}
		}
		#================= gene ======================
		if(exists $GTF{$id}{"gene"}){
			# print "$id  ----gene\n";
			$flag_gene=1;
			#$id{$id}=1;
			$gene_id=$id;
			@gene_term_base=@{$GTF{$id}{"gene"}{"term_base"}};
			$gene_term=$GTF{$id}{"gene"}{"term"};
			$biotype=$GTF{$id}{"gene"}{"gene_biotype"}||$biotype;
			$GTF{$id}{"gene"}{"gene_biotype"}=$biotype;
		}

		#============ get all term info=================
		#=cut

		my ($gene_term_this,$RNA_term_this,$exon_term_this,$CDS_term_this);
		#all id
		#================= exon ======================
		if($flag_exon==0){
			@exon_term_base=@CDS_term_base;
			$exon_id="$id.exon";
		}
		#================= RNA ======================
		if($flag_RNA==0){
			@RNA_term_base=@exon_term_base;
			$RNA_id="$id.RNA";
		}
		#unless(@exon_term_base>0){
		#	@exon_term_base=@RNA_term_base;
		#}
		#================= gene ======================
		if($flag_gene==0){
			@gene_term_base=@RNA_term_base;
			$gene_id="$id.gene";
		}

		if($biotype){
			unless($exon_term=~/gene_biotype/){
				$exon_term="gene_biotype \"$biotype\"; $exon_term";
			}
			unless($RNA_term=~/gene_biotype/){
				$RNA_term="gene_biotype \"$biotype\"; $RNA_term";
			}
			unless($gene_term=~/gene_biotype/){
				$gene_term="gene_biotype \"$biotype\"; $gene_term";
			}
			$GTF{$exon_id}{"exon"}{"gene_biotype"}=$biotype;
			$GTF{$gene_id}{"gene"}{"gene_biotype"}=$biotype;
		}

		#=cut

		$gene_term_base[2]="gene";
		$gene_term="gene_id \"$gene_id\"; $gene_term";
		push @gene_term_base,$gene_term;
		$gene_term_this=join("\t",@gene_term_base);
		$sets{"gene"}{$gene_id}=$gene_term_this;

		if(@RNA_term_base>0){
			$RNA_term_base[2]="transcript";
			$RNA_term="gene_id \"$gene_id\"; transcript_id \"$RNA_id\"; $RNA_term";
			push @RNA_term_base,$RNA_term;
			$RNA_term_this=join("\t",@RNA_term_base);
			$sets{"RNA"}{$gene_id}{$RNA_id}=$RNA_term_this;
		}

		#print (join(",",@exon_term_base));
		#print "\n";
		if(@exon_term_base>0){
			$exon_term_base[2]="exon";
			$exon_term="gene_id \"$gene_id\"; transcript_id \"$RNA_id\"; exon_id \"$exon_id\"; $exon_term";
			push @exon_term_base,$exon_term;
			$exon_term_this=join("\t",@exon_term_base);
			$sets{"exon"}{$gene_id}{$RNA_id}{$exon_id}=$exon_term_this;
		}elsif(@RNA_term_base>0){
			@exon_term_base=@RNA_term_base;
			$exon_term_base[2]="exon";
			$exon_term_this=join("\t",@exon_term_base);
			$sets{"exon_fromRNA"}{$gene_id}{$RNA_id}{$exon_id}=$exon_term_this;
		}

		if($flag_CDS==1){
			$CDS_term="gene_id \"$gene_id\"; transcript_id \"$RNA_id\"; exon_id \"$exon_id\"; CDS_id \"$CDS_id\"; $CDS_term";
			push @CDS_term_base,$CDS_term;
			$CDS_term_this=join("\t",@CDS_term_base);
			$sets{"CDS"}{$gene_id}{$RNA_id}{$exon_id}{$CDS_id}=$CDS_term_this;
		}
		#=cut
	}
	print "\n[Down Get all ID Info] at ".localtime()."\n";
	#================= outpur ======================
	#=cut
	print "\n[Output] at ".localtime()."\n";
	open R,">$ARGV[1]/GTF";
	open A,">$ARGV[1]/anno_pre";
	open R1,">$ARGV[1]/gene_info";
	print R1 "gene_id	Name	GeneID\n";
	foreach my $gene_id(keys %{$sets{"gene"}}) {
		#print "$gene_id	".$GTF{$gene_id}{"gene"}{"gene_biotype"}."\n\n";
		# print $gene_id." ---------\n\n";
		
		if($GTF{$gene_id}{"gene"}{"gene_biotype"} eq "protein_coding"){
			my ($chr,$source,$type,$start,$end,$flag,$strand,$score)=@{$GTF{$gene_id}{"gene"}{"term_base"}};
			my $ll=$end-$start;
			my $Name=$GTF{$gene_id}{"gene"}{"locus_tag"}||$GTF{$gene_id}{"gene"}{"old_locus_tag"}||$GTF{$gene_id}{"gene"}{"Name"}||"-";
			print A "$gene_id	$chr	$start	$end	$strand	$ll	$Name\n";
			print R1 "$gene_id	$Name	".($GTF{$gene_id}{"gene"}{"old_locus_tag"}||"-")."\n";
		}

		print R $sets{"gene"}{$gene_id}."\n";
		foreach my $RNA_id (keys %{$sets{"RNA"}{$gene_id}}) {
			print R $sets{"RNA"}{$gene_id}{$RNA_id}."\n";

			if(exists $sets{"exon"}{$gene_id}{$RNA_id}){
				foreach my $exon_id (keys %{$sets{"exon"}{$gene_id}{$RNA_id}}) {
					print R $sets{"exon"}{$gene_id}{$RNA_id}{$exon_id}."\n";
					foreach my $CDS_id (keys %{$sets{"CDS"}{$gene_id}{$RNA_id}{$exon_id}}) {
						print R $sets{"CDS"}{$gene_id}{$RNA_id}{$exon_id}{$CDS_id}."\n";
					}
				}
			}else{
				foreach my $exon_id (keys %{$sets{"exon_fromRNA"}{$gene_id}{$RNA_id}}) {
					print R $sets{"exon_fromRNA"}{$gene_id}{$RNA_id}{$exon_id}."\n";
					foreach my $CDS_id (keys %{$sets{"CDS"}{$gene_id}{$RNA_id}{$exon_id}}) {
						print R $sets{"CDS"}{$gene_id}{$RNA_id}{$exon_id}{$CDS_id}."\n";
					}
				}
			}
		}
	}
	close R;
	close A;
	close R1;
	print "\n[Done] at ".localtime()."\n";
	#================= CDS ======================
	#=cut
}



sub ATTR8{
	my $line=$_[0];
	my %gi=%{$_[1]};
	my %attr=%{$_[2]};
	my %child_parent=%{$_[3]};
	my %all_types=%{$_[4]};

	my %all_IDs=%{$_[5]};
	
	my ($chr,$source,$type,$start,$end,$flag,$strand,$score,$attrs)=(split("\t",$line));
	unless(($type eq "match")or($type eq "cDNA_match")or($type eq "region")or($type eq "repeat_region")or($type eq "chromosome")) {

		$all_types{$type}=1;
		my($ID,$Parent);
		if(exists $gi{$chr}){
			$chr=$gi{$chr};
		}

		if(/;?ID=([^;]+);?/){
			$ID=$1;
		}

		# 82行将ID按照顺序读入， ID_type_other > ID_type_CDS  ID_type_exon  ID_type_RNA  ID_type_gene  
		if($type eq "gene"){
			$all_IDs{"gene"}{$ID}=1;
		}elsif($type =~ /RNA/){
			$all_IDs{"RNA"}{$ID}=1;
		}elsif($type eq "exon"){
			$all_IDs{"exon"}{$ID}=1;
		}elsif($type eq "CDS"){
			$all_IDs{"CDS"}{$ID}=1;
		}else{
			$all_IDs{"other"}{$ID}=1;
		}

		#if($type eq "CDS"){print "$ID	CDS\n\n"};
		if(/;?Parent=([^;]+);?/){
			$Parent=$1;
		}
		my @attrs=split(";",$attrs);
		#my (%parent_child);
		my ($term)=("");
		foreach my $att_s(@attrs){
			my ($att_n,$att_v)=split("=",$att_s);
			$term.="$att_n \"$att_v\"; " if(($att_n ne "ID")and($att_n ne "Parent"));
			if($att_n eq "gene_biotype"){$att_n="gene_biotype"};
			$attr{$ID}{$type}{$att_n}=$att_v;
		}
		#$attr{$ID}{$type}{"chr"}=$chr;
		#$attr{$ID}{$type}{"source"}=$source;
		#$attr{$ID}{$type}{"start"}=$start;
		#$attr{$ID}{$type}{"end"}=$end;
		#$attr{$ID}{$type}{"strand"}=$strand;
		if( ( ($attr{$ID}{$type}{"ID"}) and ($ID ne $attr{$ID}{$type}{"ID"})) or ( ($attr{$ID}{$type}{"Parent"}) and ($Parent ne $attr{$ID}{$type}{"Parent"}))) {
			die "Get ERROR ID( not $ID) or Parent( not $Parent) INFO for \n\t$line\n\n";
		}
		#================= CDS ======================
		if($ID and $Parent){
			$child_parent{$ID}{$Parent}=1;
		}
		#$parent_child{$Parent}{$ID}=1;
		my @term_base=($chr,$source,$type,$start,$end,$flag,$strand,$score);
		$attr{$ID}{$type}{"term_base"}=\@term_base;
		$attr{$ID}{$type}{"term"}=$term;
		#if($ID eq "cds2"){print "$ID	$type	$term_base[0]\n"};
	}
	return(\%attr,\%child_parent,\%all_types,\%all_IDs);
}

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
	                $head="gi|$gi_tmp|ref|NC_$ref_tmp.1|"
	        }
	
	        #print "$head\n\n";
	        $gi{$ref}=$head;
	}
	close G;
	return(\%gi);
}
