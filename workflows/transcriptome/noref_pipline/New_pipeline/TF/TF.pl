#!perl -w
use strict;
use Getopt::Long;
use FindBin qw($Bin $Script);

my $usage=<<"USAGE";
	Usage:
		perl $0 <TF_in> <Protein_in> <blast_out> <out_prefix>

                TF_in	 ../bos/Bos_taurus_transcription_factors.fasta
           Protein_in	 /home/transcriptome/Database/genome/Ovis_aries/Protein/Ovis_aries.Oar_v3.1.pep.all.fa
             blast_in	 blast_out ( None if blast_out is exist in current directory)
         out_prefix   TF


USAGE

die $usage unless(@ARGV==4);

#my $TF_in="../bos/Bos_taurus_transcription_factors.fasta";
#my $Protein_in="/home/transcriptome/Database/genome/Ovis_aries/Protein/Ovis_aries.Oar_v3.1.pep.all.fa";
#my $blast_in="blast_out";
#my $out_TF="TF.txt";

my ($TF_in,$Protein_in,$blast_in,$out_TF)=@ARGV;

&BLAST($Protein_in,$TF_in,$blast_in);

my $TF=&TF($TF_in);
my $Protein=&Protein($Protein_in);

sub BLAST{
	my ($query,$db,$out)=@_;
	my $sys;
	print "[BLAST] at ".localtime()." for $db and $query\n";
	unless(-f "$db.phr"){
		$sys.="makeblastdb -in $db -input_type fasta -dbtype prot  -title $db\n";
	}
	$sys="blastx -query $query -db $db  -out $out -outfmt 6 -evalue 1e-5 -max_target_seqs 1 -num_threads 8\n";
	print "$sys\n";
	if($out eq "None"){
		$out="blast_out";
	}else{
		`$sys`;
	}
	print "[BLAST_END] at ".localtime()." \n";
}

if($blast_in eq "None"){
	$blast_in="blast_out";
}
&PROBLAST($TF,$Protein,$blast_in,$out_TF);

sub TF{
	my $TF=$_[0];
	my %TF;

	my ($protein,$GeneID,$Symbol,$Family);
	open TF,$TF;
	while (<TF>) {
		next unless(/^>/);
		chomp;

		if(/>(\S+) (\S+) /){$protein=$1,$GeneID=$1}else{die "$_\n"};
		if(/ symbol:(\S+)/){$Symbol=$1}else{$Symbol="-"};
		if(/ family:(\S+) /){$Family=$1}else{$Family="-"};
		$TF{$protein}{GeneID}=$GeneID;
		$TF{$protein}{Symbol}=$Symbol;
		$TF{$protein}{Family}=$Family;

	}
	close TF;
	return(\%TF);
}

sub Protein{
	my $Protein_file=$_[0];

	my %Protein;

	my ($Protein,$GeneID,$Symbol,$description);
	open P,$Protein_file;
	while (<P>) {
		next unless(/^>/);
		chomp;
		if(/>(\S+) /){$Protein=$1}else{die "$_\n"};
		if(/ gene:(\S+)/){$GeneID=$1}else{$GeneID="-"};
		if(/ gene_symbol:(\S+)/){$Symbol=$1}else{$Symbol="-"};
		if(/ description:(.+)$/){$description=$1}else{$description="-"};
		$Protein{$Protein}{GeneID}=$GeneID;
		$Protein{$Protein}{Symbol}=$Symbol;
		$Protein{$Protein}{description}=$description;
	}
	close P;
	return(\%Protein);
}

sub PROBLAST{
	my %TF=%{$_[0]};
	my %Protein=%{$_[1]};
	my $blast_out=$_[2];
	my $out_TF=$_[3];

	my %pair;
	my (%TF_query,%family);
	open F,$blast_out;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my @d=split(/\t/,$_);
		my ($query,$ref)=($d[0],$d[1]);
		next if(exists $pair{$query});
		$pair{$query}=$ref;
		
		my $ref_family=$TF{$ref}{Family};
		my $GeneID=$Protein{$query}{GeneID};
		my $Symbol=$Protein{$query}{Symbol};
		my $Description=$Protein{$query}{description};
		next if($GeneID eq "-");
		$TF_query{$GeneID}{Protein}=$query;
		$TF_query{$GeneID}{Symbol}=$Symbol;
		$TF_query{$GeneID}{Description}=$Description;
		$TF_query{$GeneID}{Family}=$ref_family;
		$family{$ref_family}{$GeneID}=1;
		#print "$query	$GeneID	$Symbol	$ref_family	$Description\n";
	}	
	close F;

	open R,">$out_TF.detail.txt";
	print R "GeneID	Symbol	Family	Description\n";
	foreach my $GeneID (keys %TF_query) {
		my $query=$TF_query{$GeneID}{Protein};
		my $Symbol=$TF_query{$GeneID}{Symbol};
		my $Description=$TF_query{$GeneID}{Description};
		my $ref_family=$TF_query{$GeneID}{Family};
		print R "$GeneID	$Symbol	$ref_family	$Description\n";
	}
	close R;

	open R,">$out_TF.family.count.txt";
	print R "Family	Count\n";
	foreach my $TF_family (sort(keys %family)) {
		my $count=scalar(keys %{$family{$TF_family}});
		print R "$TF_family	$count\n";
	}
	close R;
	my $sys="Rscript $Bin/TF_Family.R $out_TF.count.txt $out_TF.count\n";
	print "$sys\n";
	`$sys`;
}

