#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use ScriptManager;

my $usage=<<"USAGE";

	Usage: for different pair type, 6 usages: 
	0: for PPI
		perl $0 -program PPI -pair <> -mRNA <> -out_prefix <*> ( -type <> -score <> -flag <>)

	1: for circRNA_mRNA
		perl $0 -program 1 -pair <> -circRNA <> -mRNA <> -out_prefix <*> ( -type <> )
		        
	2: for lncRNA_mRNA
		perl $0 -program 2 -pair <> -lncRNA <> -mRNA <> -out_prefix <*>  ( -type <> )

	3: for miRNA_circRNA
		perl $0 -program 3 -pair <> -miRNA <> -circRNA <> -out_prefix <*> ( -type <> )

	4: for miRNA_lncRNA
		perl $0 -program 4 -pair <> -miRNA <> -lncRNA <> -out_prefix <*> ( -type <> )

	5: for miRNA_mRNA
		perl $0 -program 5 -pair <> -miRNA <> -mRNA <> -out_prefix <*> ( -type <> )

	6: for merge >2 networks
		perl $0 -program 6 -network <> -attribtes <> -out_prefix <*>

	7: for lncRNA_mRNA_trans
		perl $0 -program 7 -pair <> -lncRNA <> -mRNA <> -out_prefix <*> ( -type <> )

 >>>>>> Parameters
	[Required]
		-pair   for 0 PPI            /home/transcriptome/Database/string/Ovis_aries/PPI_Symbol.txt
		            1 circRNA_mRNA   circRNA.info.txt
		            2 lncRNA_mRNA    lncRNA_mRNA.txt
		            3 miRNA_circRNA  miRNA_circRNA.txt
		            4 miRNA_lncRNA   miRNA_lncRNA.txt
		            5 miRNA_mRNA     miRNA_mRNA.txt
		-mRNA       GB_vs_XK.lncRNA.DESeq_results.txt
		-miRNA      GB_vs_XK.lncRNA.DESeq_results.txt
		-circRNA    GB_vs_XK.lncRNA.DESeq_results.txt
 		-lncRNA     GB_vs_XK.lncRNA.DESeq_results.txt
		-out_prefix GB_vs_XK
		-network    GB_vs_XK.circRNA_mRNA.network.txt,GB_vs_XK.lncRNA_mRNA.network.txt (,GB_vs_XK.miRNA_circRNA.network.txt,GB_vs_XK.miRNA_lncRNA.network.txt,GB_vs_XK.miRNA_mRNA.network.txt)
		-attribtes  GB_vs_XK.circRNA_mRNA.attributes.txt,GB_vs_XK.lncRNA_mRNA.attributes.txt (,GB_vs_XK.miRNA_circRNA.attributes.txt,GB_vs_XK.miRNA_lncRNA.attributes.txt,GB_vs_XK.miRNA_mRNA.attributes.txt) 

	[optional]
		-type    optional, <either|both>, default either
		-score   optional, for PPI, default0.95, range for 0.1-0.99
		-flag    optional, unigene or GeneSymbol, default GeneSymbol
USAGE

my ($program,$circRNA,$mRNA,$miRNA,$lncRNA,$out_prefix,$type,$pair,$score,$flag,$attribtes,$network);
GetOptions(
		"program=s"=>\$program,
		"circRNA=s"=>\$circRNA,
		"mRNA=s"=>\$mRNA,
		"miRNA=s"=>\$miRNA,
		"lncRNA=s"=>\$lncRNA,
		"network=s"=>\$network,
		"attribtes=s"=>\$attribtes,

		"pair=s"=>\$pair,
		"out_prefix=s"=>\$out_prefix,
		"type=s"=>\$type,
		"score=s"=>\$score,
		"flag=s"=>\$flag,
);

$type= $type || "either";
$score= $score || 0.95;
$flag= $flag || "GeneSymbol";
die $usage unless($program);
print "program	$program\n";

if($program eq "PPI"){

	die $usage unless($pair && $mRNA && $out_prefix);
		my $p=<<"P";

 [Parameters]
	-program       PPI
	-pair          $pair
	-mRNA          $mRNA
	-out_prefix    $out_prefix
	-type          $type
	-score         $score
	-flag          $flag
	.	
P
	print $p;
	if($flag eq "GeneSymbol"){
		my $mRNA_reg=&Regulation($mRNA,"mRNA");
		&Network("PPI",$pair,$mRNA_reg,$out_prefix,$type,$score);
	}elsif($flag eq "unigene"){
		my $mRNA_reg=&Regulation($mRNA,"miRNA");
		&Network("PPI",$pair,$mRNA_reg,$out_prefix,$type,$score);

	}
}

if($program eq "1"){

	die $usage unless($pair && $circRNA && $mRNA && $out_prefix);
		my $p=<<"P";

 [Parameters]
	-program       circRNA_mRNA
	-pair          $pair
	-circRNA       $circRNA
	-mRNA          $mRNA
	-out_prefix    $out_prefix
	-type          $type
	.	
P
	print $p;

	my $mRNA_reg=&Regulation($mRNA,"mRNA");
	my $circRNA_reg=&Regulation($circRNA,"circRNA");
	&Network("circRNA_mRNA",$pair,$circRNA_reg,$mRNA_reg,$out_prefix,$type);
}

if($program eq "2"){
	die $usage unless($pair && $lncRNA && $mRNA && $out_prefix);
		my $p=<<"P";

 [Parameters]
	-program       lncRNA_mRNA
	-pair          $pair
	-lncRNA        $lncRNA
	-mRNA          $mRNA
	-out_prefix    $out_prefix
	-type          $type
	.	
P
	print $p;
	my $lncRNA_reg=&Regulation($lncRNA,"lncRNA");
	my $mRNA_reg=&Regulation($mRNA,"mRNA");
	&Network("lncRNA_mRNA",$pair,$lncRNA_reg,$mRNA_reg,$out_prefix,$type);
}
if($program eq "3"){
	die $usage unless($pair && $circRNA && $miRNA && $out_prefix);
		my $p=<<"P";

 [Parameters]
	-program       miRNA_circRNA
	-pair          $pair
	-circRNA        $circRNA
	-miRNA          $miRNA
	-out_prefix    $out_prefix
	-type          $type
	.	
P
	print $p;
	my $miRNA_reg=&Regulation($miRNA,"miRNA");
	my $circRNA_reg=&Regulation($circRNA,"circRNA");
	&Network("miRNA_circRNA",$pair,$miRNA_reg,$circRNA_reg,$out_prefix,$type);
}

if($program eq "4"){
		my $p=<<"P";

 [Parameters]
	-program       miRNA_lncRNA
	-pair          $pair
	-lncRNA        $lncRNA
	-miRNA         $miRNA
	-out_prefix    $out_prefix
	-type          $type
	.	
P
	print $p;
	my $miRNA_reg=&Regulation($miRNA,"miRNA");
	my $lncRNA_reg=&Regulation($lncRNA,"lncRNA");
	&Network("miRNA_lncRNA",$pair,$miRNA_reg,$lncRNA_reg,$out_prefix,$type);
}

if($program eq "5"){
		my $p=<<"P";

 [Parameters]
	-program       miRNA_mRNA
	-pair          $pair
	-mRNA          $mRNA
	-miRNA         $miRNA
	-out_prefix    $out_prefix
	-type          $type
	.	
P
	print $p;
	my $miRNA_reg=&Regulation($miRNA,"miRNA");
	my $mRNA_reg=&Regulation($mRNA,"mRNA");
	&Network("miRNA_mRNA",$pair,$miRNA_reg,$mRNA_reg,$out_prefix,$type);
}


if($program eq "6"){
		my $p=<<"P";

 [Parameters]
	-program       merge >2 networks
	-network       $network
	-attribtes     $attribtes
	-out_prefix    $out_prefix
	.	
P
	print $p;
	
	my %attribtes;
	my %network;
	&MERGE_NETWORK($network,$attribtes,$out_prefix);
}


if($program eq "7"){
		my $p=<<"P";

 [Parameters]
	-program       lncRNA_mRNA_trans
	-pair          $pair
	-lncRNA        $lncRNA
	-mRNA          $mRNA
	-out_prefix    $out_prefix
	-type          $type
	.	

P
	print $p;
	
	my $lncRNA_reg=&Regulation($lncRNA,"lncRNA");
	my $mRNA_reg=&Regulation($mRNA,"mRNA");
	&Network("lncRNA_mRNA_trans",$pair,$lncRNA_reg,$mRNA_reg,$out_prefix,$type);
}


sub MERGE_NETWORK{
	my @network_files=split(",",$_[0]);
	my @attribte_files=split(",",$_[1]);
	my $out_prefix=$_[2];
	my $out_network="$out_prefix.network.txt";
	my $out_attribte="$out_prefix.attribte.txt";
	my %network_merge;
	my %regulation;
	foreach my $file (@network_files) {
		open F,$file;
		while (<F>) {
			next unless(/\S/);
			next if(/^Node/);
			chomp;
			my @d=split(/\t/,$_);
			my ($p1,$p2)=($d[0],$d[1]);
			$network_merge{$p1}{$p2}=1;
			$network_merge{$p2}{$p1}=1;
		}
		close F;
	}
	foreach my $file (@attribte_files) {
		open F,$file;
		while (<F>) {
			next unless(/\S/);
			next if(/^Node/);
			chomp;
			my @d=split(/\t/,$_);
			my ($node,$regulation,$type)=($d[0],$d[1],$d[2]);
			$regulation{$node}{regulation}=$regulation;
			$regulation{$node}{type}=$type;
		}
	}

	open R1,">$out_network";
	open R2,">$out_attribte";
	print R1 "Node1	Node2\n";
	print R2 "Node	Regulation	Type	Degree\n";
	foreach my $p1 (keys %network_merge) {
		my $degree=scalar(keys %{$network_merge{$p1}});
		my $regulation=$regulation{$p1}{regulation};
		my $type=$regulation{$p1}{type};
		print R2 "$p1	$regulation	$type	$degree\n";
		foreach my $p2 (keys %{$network_merge{$p1}}) {
			next unless($p1 lt $p2);
			print R1 "$p1	$p2\n";
		}
	}
	close R1;
	close R2;

}
sub Regulation{
	my $file=$_[0];
	my $RNA_type=$_[1];
	my %regulation;
	open F,$file;
	while (<F>) {
		next unless(/\S/);
		next if(/^id/);
		next if(/^trans_id/);
		chomp;
		my @d=split(/\t/,$_);
		my ($name,$regualtion);
		if($RNA_type eq "circRNA"){
			$name=$d[0];
			$regualtion=$d[10];
		}
		if($RNA_type eq "mRNA"){
			if(scalar(@d)==1){
				$name=$d[0];
				$regualtion="-";
			}else{
				next if($d[1] eq "-");
				$name=$d[1];
				$regualtion=$d[10];
			}
		}
		if($RNA_type eq "lncRNA"){
			next if($d[1] eq "-");
			$name=$d[1];
			$regualtion=$d[$#d];
		}
		if($RNA_type eq "miRNA"){
			$name=$d[0];
			$regualtion=$d[8];
		}
		#print "$file :   $name	$regualtion\n";
		if((exists $regulation{$name}) and ($regulation{$name} ne $regualtion)){$regualtion="UP_Down"};
		$regulation{$name}=$regualtion;

	}
	close F;
	return(\%regulation);
}
sub Network{
	my $program=$_[0];
	my ($pair,$out_prefix,$type,$score,%reg,%reg1,%reg2);
	#if(($program eq "PPI") or ($program eq "PPI_unigene")){
	if($program eq "PPI"){
		$pair=$_[1];
		%reg=%{$_[2]};
		$out_prefix=$_[3];
		$type=$_[4];
		$score=$_[5];
	}else{
		$pair=$_[1];
		%reg1=%{$_[2]};
		%reg2=%{$_[3]};
		$out_prefix=$_[4];
		$type=$_[5];
	}
	my $network="$out_prefix.$program.network.txt";
	my $attributes="$out_prefix.$program.attributes.txt";
	my (%pair,%attribute);

	open F,"$pair";
	while (<F>) {
		next unless(/\S/);
		chomp;
		my @d=split(/\t/,$_);
		if($program eq "PPI"){
			next if($d[0] eq "Node1");
			next if($d[0] eq "-");
			next if($d[1] eq "-");
			next if($d[2] < $score );
			my ($p1,$p2,$score_choose)=($d[0],$d[1],$d[2]);
			my ($reg1,$reg2);
			if(exists $reg{$p1}){$reg1=$reg{$p1}}else{$reg1="Nodiff"};
			if(exists $reg{$p2}){$reg2=$reg{$p2}}else{$reg2="Nodiff"};
			if($type eq "either"){
				if(($reg1=~/Regulation/) or ($reg2=~/Regulation/)){
				}elsif(($reg1 eq "-")or($reg2 eq "-")){
				}else{
					next;
				}
			}
			if($type eq "both"){
				if(($reg1=~/Regulation/) and ($reg2=~/Regulation/)){
				}elsif(($reg1 eq "-")and($reg2 eq "-")){
				}else{
					next;
				}
				
			}
			$pair{$p1}{$p2}=$score_choose;
			$pair{$p2}{$p1}=$score_choose;
			$attribute{$p1}{type}="mRNA";
			$attribute{$p2}{type}="mRNA";
			$attribute{$p1}{regulation}=$reg1;
			$attribute{$p2}{regulation}=$reg2;
		}

		if($program eq "circRNA_mRNA"){
			next if($d[0] eq "id");
			next if($d[0] eq "-");
			next if($d[2] eq "-");
			my @gene=split(";",$d[2]);
			foreach my $gene (@gene) {
				my ($reg1,$reg2);
				if(exists $reg1{$d[0]}){$reg1=$reg1{$d[0]}}else{$reg1="Nodiff"};
				if(exists $reg2{$gene}){$reg2=$reg2{$gene}}else{$reg2="Nodiff"};
				if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
				if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
				$pair{$d[0]}{$gene}=1;
				$pair{$gene}{$d[0]}=1;
				$attribute{$d[0]}{type}="circRNA";
				$attribute{$gene}{type}="mRNA";
				$attribute{$d[0]}{regulation}=$reg1;
				$attribute{$gene}{regulation}=$reg2;
			}
		}

		if($program eq "lncRNA_mRNA"){
			next if($d[3] eq "LncRNA_GeneName");
			next if($d[4] eq "-");
			next if($d[3] eq "-");
			my ($lncRNA,$mRNA)=($d[3],$d[4]);
			my ($reg1,$reg2);
			if(exists $reg1{$lncRNA}){$reg1=$reg1{$lncRNA}}else{$reg1="Nodiff"};
			if(exists $reg2{$mRNA}){$reg2=$reg2{$mRNA}}else{$reg2="Nodiff"};
			#print "$lncRNA	$reg1\n";
#			if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
#			if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
			if($type eq "either"){next unless(($reg1 ne "Nodiff") or ($reg2 ne "Nodiff"))};
			if($type eq "both"){next unless(($reg1 ne "Nodiff")and($reg2 ne "Nodiff"))};
			$pair{$lncRNA}{$mRNA}=1;
			$pair{$mRNA}{$lncRNA}=1;
			$attribute{$lncRNA}{type}="lncRNA";
			$attribute{$mRNA}{type}="mRNA";
			$attribute{$lncRNA}{regulation}=$reg1;
			$attribute{$mRNA}{regulation}=$reg2;
		}

		if($program eq "miRNA_circRNA"){
			next if($d[0] eq "miRNA");
			my ($miRNA,$circRNA)=($d[0],$d[1]);
			next if($miRNA eq "-");
			next if($circRNA eq "-");
			my ($reg1,$reg2);
			if(exists $reg1{$miRNA}){$reg1=$reg1{$miRNA}}else{$reg1="Nodiff"};
			if(exists $reg2{$circRNA}){$reg2=$reg2{$circRNA}}else{$reg2="Nodiff"};

			if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
			if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
			$pair{$miRNA}{$circRNA}=1;
			$pair{$circRNA}{$miRNA}=1;
			$attribute{$miRNA}{type}="miRNA";
			$attribute{$circRNA}{type}="circRNA";
			$attribute{$miRNA}{regulation}=$reg1;
			$attribute{$circRNA}{regulation}=$reg2;
		}

		if($program eq "miRNA_lncRNA"){
			#miRNA_lncRNA
			next if($d[0] eq "miRNA");
			my ($miRNA,$lncRNA)=($d[0],$d[($#d-1)]);
			next if($miRNA eq "-");
			next if($lncRNA eq "-");

			my ($reg1,$reg2);
			if(exists $reg1{$miRNA}){$reg1=$reg1{$miRNA}}else{$reg1="Nodiff"};
			if(exists $reg2{$lncRNA}){$reg2=$reg2{$lncRNA}}else{$reg2="Nodiff"};

			if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
			if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
			$pair{$miRNA}{$lncRNA}=1;
			$pair{$lncRNA}{$miRNA}=1;
			$attribute{$miRNA}{type}="miRNA";
			$attribute{$lncRNA}{type}="lncRNA";
			$attribute{$miRNA}{regulation}=$reg1;
			$attribute{$lncRNA}{regulation}=$reg2;
		}

		if($program eq "miRNA_mRNA"){
			#miRNA_mRNA
			next if($d[0] eq "miRNA");
			my ($miRNA,$mRNA)=($d[0],$d[($#d-1)]);
			next if($miRNA eq "-");
			next if($mRNA eq "-");
			my ($reg1,$reg2);
			if(exists $reg1{$miRNA}){$reg1=$reg1{$miRNA}}else{$reg1="Nodiff"};
			if(exists $reg2{$mRNA}){$reg2=$reg2{$mRNA}}else{$reg2="Nodiff"};

			if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
			if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
			$pair{$miRNA}{$mRNA}=1;
			$pair{$mRNA}{$miRNA}=1;
			$attribute{$miRNA}{type}="miRNA";
			$attribute{$mRNA}{type}="mRNA";
			$attribute{$miRNA}{regulation}=$reg1;
			$attribute{$mRNA}{regulation}=$reg2;
		}
		if($program eq "lncRNA_mRNA_trans"){
			next if($d[0] eq "lncRNA");
			my ($lncRNA,$mRNA)=($d[5],$d[6]);
			next if($lncRNA eq "-");
			next if($mRNA eq "-");
			my ($reg1,$reg2);
			if(exists $reg1{$lncRNA}){$reg1=$reg1{$lncRNA}}else{$reg1="Nodiff"};
			if(exists $reg2{$mRNA}){$reg2=$reg2{$mRNA}}else{$reg2="Nodiff"};

			if($type eq "either"){next unless(($reg1=~/Regulation/) or ($reg2=~/Regulation/))};
			if($type eq "both"){next unless(($reg1=~/Regulation/) and ($reg2=~/Regulation/))};
			$pair{$lncRNA}{$mRNA}=1;
			$pair{$mRNA}{$lncRNA}=1;
			$attribute{$lncRNA}{type}="lncRNA";
			$attribute{$mRNA}{type}="mRNA";
			$attribute{$lncRNA}{regulation}=$reg1;
			$attribute{$mRNA}{regulation}=$reg2;

		}
	}
	close F;

	open R1,">$network";
	open R2,">$attributes";
	if($program eq "PPI"){
		print R1 "Node1	Node2	Score\n";
	}else{
		print R1 "Node1	Node2\n";
	}
	print R2 "Node	Regulation	Type	Degree\n";
	foreach my $p1 (keys %pair) {
		my ($type,$regulation,$degree);
		if(exists $attribute{$p1}{type}){$type=$attribute{$p1}{type}}else{die ">>>$p1\n"};
		if(exists $attribute{$p1}{regulation}){$regulation=$attribute{$p1}{regulation}}else{die ">>>$p1\n"};
		$degree=scalar(keys %{$pair{$p1}});
		print R2 "$p1	$regulation	$type	$degree\n";
		foreach my $p2 (keys %{$pair{$p1}}) {
			next unless($p1 lt $p2);
			#print R1 "$p1	$p2	$attribute{$p1}{regulation}	$attribute{$p2}{regulation}\n";
			if($program eq "PPI"){
				print R1 "$p1	$p2	$pair{$p1}{$p2}\n";
			}else{
				print R1 "$p1	$p2\n";
			}
		}
	}
	close R1;
	close R2;
}
