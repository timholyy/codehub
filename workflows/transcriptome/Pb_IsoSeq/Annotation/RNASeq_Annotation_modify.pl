#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use REST::Client;
use FindBin qw($Bin $Script);
use Parallel::ForkManager;
use File::Basename qw(basename dirname);
use LWP::UserAgent;  
use LWP::Simple;  
my $BEGIN_TIME=time();
my $version="1.0.0";
################### main process ########################################################
my %config=&Command_option();
my $out_dir=$config{"out_dir"};
mkdir $out_dir unless(-d $out_dir);
my $nr_dir=$out_dir."/BlastNR";
mkdir $nr_dir unless(-d $nr_dir);
####step 1 nr blast######
#my ($xml,$table)=&BlastNR($config{"transcript"},$nr_dir,$config{"nr"});

####step 2 unigene clust####

#my ($unigene,$nr)=&cluster_unigene($config{"transcript"},$table,$out_dir);

####step 3 go,kegg,swissprot,eggnog annotation ########

my ($go_dir,$kegg_dir,$eggNOG_dir,$swissprot_dir)=($out_dir."/GO",$out_dir."/KEGG",$out_dir."/eggNOG",$out_dir."/Swissprot");
map {mkdir $_ unless(-d $_)}($go_dir,$kegg_dir,$eggNOG_dir,$swissprot_dir);
my $pm = new Parallel::ForkManager(30); 
{
	$pm->start and next;
	my ($xml)=&BlastNR($config{"Sequence"},$nr_dir,$config{"nr"});
	print "GO Annotation \n";
	&blast2go($nr_dir,$config{"b2g"},$go_dir);
	$pm->finish;
}
{
	$pm->start and next;
	print "eggNOG Annotation \n";
	&eggNOG_annotation($config{"Sequence"},$config{"eggNOG"},$eggNOG_dir,$config{"eggNOG_m"},$config{"eggNOG_f"});
	$pm->finish;
}
{
	$pm->start and next;
	print "kegg Annotation \n";
	&kegg_annotation($config{"Sequence"},$config{"kegg_org"},$config{"mail"},$kegg_dir);
	$pm->finish;
}
{
	$pm->start and next;
	print "Swissprot Annotation \n";
	&BlastSwissprot($config{"Sequence"},$swissprot_dir,$config{"swissprot"});
	$pm->finish;
}


$pm->wait_all_children;
my ($table,$go,$kegg,$eggNOG,$swissprot)=($nr_dir."/table","$go_dir/b2g_result","$kegg_dir/ko.txt","$eggNOG_dir/eggNOG.result","$swissprot_dir/swissprot.result");

`perl $Bin/mergeAnnotation.pl -u $config{"Sequence"} -o $out_dir -n $table -g $go -k $kegg -e $eggNOG -s $swissprot `;



print "Annotation complete , all result output to $out_dir \n";
#########################################################################################
print STDOUT "\nDone. Total elapsed time : ",time()-$BEGIN_TIME,"s\n";
###################### sub function #####################################################
=head2  Command_option
 Title   : Command_option
 Usage   : my %config = &Command_option();
 Function: Get options from command line,return the input file and directory for output
 Return  : Hash contain all command option
 Args    : Null
=cut
sub Command_option{
	my ($sequence,$dOut,$species,$kegg_org,$config,$mail);
	GetOptions(
				"help|?" =>\&Command_option,
				"out_dir:s"=>\$dOut,
				"Seq:s"=>\$sequence,
				"species:s"=>\$species,
				"kegg_org:s"=>\$kegg_org,
				"mail:s"=>\$mail,
				"config:s"=>\$config,
				) ;
	my $usage=<<"USAGE";
 ProgramName:	$0
     Version:	$version
Program Date:	2015.08.07
       Usage:
		Options:
		-Seq			<file>		Assembly Result,fasta format,forced 
		-out_dir		<directory>	output directory,optional,default ./
		-species		<file>		species(plant animal or fungi)
		-kegg_org		<file>		kaas organism
		-mail			<string>	e-mail address for kaas analysis
		-config			<file>		optional,defult is $Bin/config.txt
		-cpu			<string>	number of cpu to use when blast
		-h		help
USAGE
	unless ( $sequence && -f $sequence &&  $species && $kegg_org && $mail ){
#		print $transcript,"\n",$kegg_org,"\n",$species,"\n";
		print $usage;
		exit;
	}
	$dOut||="./";
	$config||="$Bin/config.txt";
	open CFG,$config;
	my %cfg;
	while (<CFG>) {
		chomp $_;
		next if(/^$/);
		my @lines=split ",",$_;
		$cfg{$lines[0]}{$lines[1]}=$lines[2];
	}
	my %command=(
		"Sequence" => $sequence,
		"nr" => $cfg{"NR"}{$species},
		"out_dir" => $dOut,
		"kegg_org" => $kegg_org,
		"mail" => $mail,
		"eggNOG" => $cfg{"eggNOG"}{$species},
		"b2g" => $cfg{"b2g"}{"pro"},
		"eggNOG_m"=> $cfg{"eggNOG"}{"member"},
		"eggNOG_f" => $cfg{"eggNOG"}{"funccat"},
		"swissprot"=> $cfg{"swissprot"}{"all"},
	);
	return %command;
}
=head2  BlastNR
 Title   : BlastNR
 Usage   : my ($xml,$table) = &BlastNR($transcript,$nr_dir,$nr_db);
 Function: blast transcript sequence to NR database
 Return  : blast result file , xml format and tabular format
 Args    : transcript sequence file, directory for blast result,nr database file
=cut
sub BlastNR{
	my ($fa,$nr_out,$nr_db)=@_;
	mkdir $nr_out unless (-d $nr_out);
	eval{
		system("blastx -query $fa -db $nr_db -out $nr_out/blast.nr.xml -outfmt 5 -evalue 1e-5 -max_target_seqs  5 -num_threads 60 ");
	};
	if ($@) {
		print "blast NR may not complete ,pleace check !\n";
	}
	eval{
##		system("blastxmlparser --parser split -n 'iter.query_def,hit.hit_def,hsp.identity,hsp.align_len,hsp.gaps,hsp.query_from,hsp.query_to,hsp.hit_from,hsp.hit_to,hsp.evalue,hsp.bit_score' $nr_out/blast.nr.xml > $nr_out/table");
		system("perl $Bin/blastXmlParser.pl $nr_out/blast.nr.xml $nr_out/table");
	};
	if ($@) {
		print "blastxmlparser may not complete,pleace check !\n";
	}
	print "NR Done\n";
	return ("$nr_out/blast.nr.xml","$nr_out/table");
}
=head2  Blastswissprot
 Title   : BlastNR
 Usage   : my ($xml,$table) = &BlastNR($transcript,$nr_dir,$nr_db);
 Function: blast transcript sequence to NR database
 Return  : blast result file , xml format and tabular format
 Args    : transcript sequence file, directory for blast result,nr database file
=cut
sub BlastSwissprot{
	my ($fa,$swissprot_out,$swissprot_db)=@_;
	mkdir $swissprot_out unless (-d $swissprot_out);
	eval{
		system("blastx -query $fa -db $swissprot_db -out $swissprot_out/blast.swissprot.xml -outfmt 5 -evalue 1e-5 -max_target_seqs  5 -num_threads 48 ");
	};
	if ($@) {
		print "blast Swissprot may not complete ,pleace check !\n";
	}
	eval{
#		system("blastxmlparser --parser split -n 'iter.query_def,hit.hit_def,hsp.identity,hsp.align_len,hsp.gaps,hsp.query_from,hsp.query_to,hsp.hit_from,hsp.hit_to,hsp.evalue,hsp.bit_score' $swissprot_out/blast.swissprot.xml > $swissprot_out/swissprot.result");
		system("perl $Bin/blastXmlParser.pl $swissprot_out/blast.swissprot.xml $swissprot_out/swissprot.result");
	};
	if ($@) {
		print "blastxmlparser may not complete,pleace check !\n";
	}
	print "Swissprot done\n";
	return ("$swissprot_out/swissprot.result");
}
=head2  blast2go
 Title   : blast2go
 Usage   : my ($go) = &blast2go($xml,$b2g_dir,$go_dir);
 Function: get GO id from blast nr result use blast2go
 Return  : blast2go annotation file
 Args    : blast nr result with xml format,blast2go install directory, result output directory
=cut
sub blast2go{
	my ($xml_dir,$b2g_dir,$dout)=@_;
	my $t=0;
	foreach my $xml (glob("$xml_dir/*.xml")) {
		open XML,$xml or die $!;
		open OUT,">$xml.correct" ;
		my ($flag, $sp, $def);
		$flag = 0;
		while (<XML>) {
			chomp;
			if ($flag == 1){
				($sp, $def) = $_ =~ />(\S+|\S+|\S+|\S+|) (.+)</;
				print OUT "  <Hit_id>" . $sp . "</Hit_id>\n";
				print OUT "  <Hit_def>" . $def . "</Hit_def>\n";
				$flag = 0;
				next;
			}
			if ($_ =~ /gnl\|BL_ORD_ID/){$flag = 1; next;}  
			print OUT $_ . "\n";
		}
		close XML;close OUT;
		my $b2g_result="$dout/$t.b2g";
		eval{
			system("java -cp $b2g_dir/*:$b2g_dir/ext/*: es.blast2go.prog.B2GAnnotPipe -in $xml.correct -out $b2g_result -prop $b2g_dir/blast2go.properties -v -annot 1> $dout/$t.b2g.o 2> $dout/$t.b2g.e");
			print("java -cp $b2g_dir/*:$b2g_dir/ext/*: es.blast2go.prog.B2GAnnotPipe -in $xml.correct -out $b2g_result -prop $b2g_dir/blast2go.properties -v -annot ");
		};
		if ($@) {
			print "blast2go may not complete,pleace check !\n"
		}
		$t++;
	}
	`cat $dout/*annot > $dout/b2g_result`;
	print "b2g done\n";
	return $dout."/b2g_result";
}
=head2  cluster_unigene
 Title   : Command_option
 Usage   : my $unigene = &cluster_unigene($transcript,$table,$dout);
 Function: cluster the transcript to unigene
 Return  : unigene file,hash contain nr annotation
 Args    : transcript sequence file ,blast nr result with tabular format,output directory
=cut
sub cluster_unigene{
	my ($fa,$table,$dout)=@_;
	my %top;
	my %cluster;
	my %fa_len;
	my %fa;
	$/=">";
	open FA,"$fa" or die $!;
	while (<FA>) {
		chomp $_;
		next if (/^$/);
		my @lines=split "\n",$_;
		my $name=shift @lines;
		$name=~s/^(\S+).*/$1/;
		my $seq=join "",@lines;
		$fa_len{$name}=length $seq;
		$fa{$name}=$seq;
	}
	close FA;
	$/="\n";
	open TA,$table or die $table;
	my %unigene;
	my %nr;
	while (<TA>) {
		chomp $_;
		next if($_=~/^$/ || $_=~/^query_name/);
		my @lines=split "\t",$_;
		next if(exists $top{$lines[0]});
		$top{$lines[0]}=1;
		$lines[0]=~s/^(\S+).*/$1/;
		$lines[6]=~s/^\s+//;
		$lines[6]=~s/\s+$//;
		my @xx=$lines[0]=~/(\d+)/g;
		my $group=join("-",@xx[0,1]);
		$nr{$lines[0]}=$lines[6];
		$unigene{$group}=$lines[0] unless(exists $unigene{$group});
		$unigene{$group}=$lines[0] if ( $fa_len{$lines[0]} > $fa_len{$unigene{$group}}) ;
		if (exists $cluster{$lines[6]}) {
			if ($cluster{$lines[6]}{"len"} < $fa_len{$lines[0]}) {
				$cluster{$lines[6]}{"len"}=$fa_len{$lines[0]};
				$cluster{$lines[6]}{"name"}=$lines[0];
			}
		}else{
			$cluster{$lines[6]}{"name"}=$lines[0];
			$cluster{$lines[6]}{"len"}=$fa_len{$lines[0]};
		}
	}
	close TA;
	open UNI,">$dout/unigene.fa" ;
	my %select;
	foreach my $key (keys %cluster) {
		my @xx=$cluster{$key}{"name"}=~/(\d+)/g;
		my $group=join "-",@xx[0,1];
		next unless($unigene{$group} eq $cluster{$key}{"name"});
		$select{$cluster{$key}{"name"}}=1;
#		print UNI ">",$cluster{$key}{"name"},"\n",$fa{$cluster{$key}{"name"}},"\n";
	}
	foreach my $key (sort {&get_num($a)<=>&get_num($b)} keys %select) {
		print UNI ">",$key,"\n",$fa{$key},"\n";
	}
	return ("$dout/unigene.fa", \%nr );
}	
sub get_num{
	my ($x)=$_[0]=~/(\d+)/;
	return $x;
}

=head2  eggNOG_annotation
 Title   : eggNOG_annotation
 Usage   : my $eggNOG= &eggNOG_annotation($unigene,$eggNOG_db,$eggNOG_dir);
 Function: blast unigene to eggNOG database,get the eggNOG id and catalog
 Return  : eggNOG annotation result
 Args    : unigene file ,eggNOG database file ,output directory
=cut
sub eggNOG_annotation{
	my ($unigene,$eggNOG_db,$eggNOG_out,$member,$funccat)=@_;
	mkdir $eggNOG_out unless(-d $eggNOG_out);
	eval{
		system("blastx -query $unigene -db $eggNOG_db -out $eggNOG_out/blast.eggNOG.result -outfmt 6 -evalue 1e-5 -max_target_seqs  5 -num_threads  48 ");
	};
	if ($@) {
		print "blast eggNOG may not complete, please Cheack !!\n";
	}
	my $eggNOG_blast="$eggNOG_out/blast.eggNOG.result";
	if (!-f $member) {
		print "can not find all.member.txt ,please check the eggNOG database dir \n";
		return;
	}
	if (!-f $funccat) {
		print "can not find all.funccat.txt ,please check the eggNOG database dir \n";
		return;
	}
	open ME,$member or die $!;
	my %mem;
	while (<ME>) {
		chomp;
		next if(/^$/);
		my @lines=split /\s+/,$_;
		$mem{$lines[1]}=$lines[0];
	}
	close ME;
	open FUN,$funccat or die $!;
	my %fun;
	while (<FUN>) {
		chomp;
		next if(/^$/);
		my @lines=split /\s+/,$_;
		$fun{$lines[0]}=$lines[1];
	}
	open (IN,$eggNOG_blast) or die $!;
	my %nog;
	while (<IN>) {
		chomp;
		next if (/^$/);
		my @lines=split /\s+/,$_;
		if (! exists $mem{$lines[1]}) {
			next;
		}
		$nog{$lines[0]}{"mem"}{$mem{$lines[1]}}=1;
		next unless(exists $fun{$mem{$lines[1]}});
		#print $mem{$lines[1]},"\n",$fun{$mem{$lines[1]}},"\n";
		my @cc=split '',$fun{$mem{$lines[1]}};
		map {$nog{$lines[0]}{"fun"}{$_}=1;}@cc;
	}
	open NOG,">$eggNOG_out/eggNOG.result";
	my %categore;
	map{$categore{$_}=0}("A".."Z");
	foreach my $key (keys %nog) {
		print NOG $key,"\t",join(";",keys %{$nog{$key}{"mem"}}),"\t",join("",keys %{$nog{$key}{"fun"}}),"\n";
		map{$categore{$_}++}(keys %{$nog{$key}{"fun"}});
	}
	my $categore_stat=<<"STAT";
Description	number	category
A:RNA processing and modification	$categore{"A"}	A
B:Chromatin structure and dynamics	$categore{"B"}	B
C:Energy production and conversion	$categore{"C"}	C
D:Cell cycle control, cell division, chromosome partitioning	$categore{"D"}	D
E:Amino acid transport and metabolism	$categore{"E"}	E
F:Nucleotide transport and metabolism	$categore{"F"}	F
G:Carbohydrate transport and metabolism	$categore{"G"}	G
H:Coenzyme transport and metabolism	$categore{"H"}	H
I:Lipid transport and metabolism	$categore{"I"}	I
J:Translation, ribosomal structure and biogenesis	$categore{"J"}	J
K:Transcription	$categore{"K"}	K
L:Replication, recombination and repair	$categore{"L"}	L
M:Cell wall/membrane/envelope biogenesis	$categore{"M"}	M
N:Cell motility	$categore{"N"}	N
O:Posttranslational modification, protein turnover, chaperones	$categore{"O"}	O
P:Inorganic ion transport and metabolism	$categore{"P"}	P
Q:Secondary metabolites biosynthesis, transport and catabolism	$categore{"Q"}	Q
R:General function prediction only	$categore{"R"}	R
S:Function unknown	$categore{"S"}	S
T:Signal transduction mechanisms	$categore{"T"}	T
U:Intracellular trafficking, secretion, and vesicular transport	$categore{"U"}	U
V:Defense mechanisms	$categore{"V"}	V
W:Extracellular structures	$categore{"W"}	W
X:Undetermined	$categore{"X"}	X
Y:Nuclear structure	$categore{"Y"}	Y
Z:Cytoskeleton	$categore{"Z"}	Z
STAT

	open STAT,">$eggNOG_out/eggNOG.catogery.txt";
	print STAT $categore_stat,"\n";
	close STAT;
	my $r_command=<<"RCOM";
library(ggplot2)
in_file <- \"$eggNOG_out/eggNOG.catogery.txt\"
out_file <- \"$eggNOG_out/eggNOG.catogery.pdf\"
df <- read.table(in_file, sep = \"\\t\", 
                 stringsAsFactors = F, quote = \"\", header = T)
 q <- ggplot(df, aes(category,number, fill = Description)) +
	geom_bar(stat=\"identity\")+ 
	xlab(\"Category\")+ylab(\"Unigene Number\")+
	theme(legend.text = element_text(size = 10), legend.key = element_rect(size = 3),legend.background = element_rect(size = 5)) 
ggsave(out_file, width = 10, height = 6.8)
RCOM

	open COMM,">$eggNOG_out/eggNOG.r";
	print COMM $r_command,"\n";
	close COMM;
	`R  -q < $eggNOG_out/eggnog.r`;
	print "eggNOG done\n";
	return "$eggNOG_out/eggNOG.result";
}
=head2  kegg_annotation
 Title   : kegg_annotation
 Usage   : my $kegg = &kegg_annotation($unigene,$kegg_db,$kegg_dir);
 Function: blast unigene to kegg database,get the kegg id 
 Return  : fasta file and directory for output
 Args    : unigene file ,kegg database file ,output directory
=cut
sub kegg_annotation{
	my ($unigene,$org,$mail,$kegg_out)=@_;
	mkdir $kegg_out unless(-d $kegg_out);
	my $seqtype="nucl";
	open (IN,$unigene) or die $!;
	open (OUT,">$kegg_out/ko.txt") or die $!;
	my @prot=<IN>;
	my $sequence=join "",@prot;  
	my $job=time();
	my $ko=&kaas("http://www.genome.jp/kaas-bin/kaas_main",$sequence,$mail,$org,$job,$seqtype);
	print OUT $ko,"\n";
	close OUT;
	print "KEGG Done\n";
	return "$kegg_out/ko.txt";
}
sub kaas{
	my ($url,$sequence,$mail,$org,$job,$seqtype)=@_;
	$job.=time();
	my $browser=LWP::UserAgent->new; 
	print  "Start post\n";
	my $response="";
	if ($seqtype eq "prot") {
		$response=$browser->post($url,["prog"=>"GHOSTX",'uptype'=>"q_text","text"=>$sequence,"qname"=>$job,"mail"=>$mail,"dbmode"=>'manual',"org_list"=>$org,"way"=>"b","mode"=>"compute",]);  
	}elsif ($seqtype eq "nucl") {
		$response=$browser->post($url,["prog"=>"BLAST",'uptype'=>"q_text","text"=>$sequence,"peptide1"=>"n","qname"=>$job,"mail"=>$mail,"dbmode"=>'manual',"org_list"=>$org,"way"=>"b","mode"=>"compute",]);  
	}else{
		print "Unkown sequence type !    nucl for dna sequence , prot for protein sequence ";
	}
	my $ko;
	print  "Finish post\n";
	if($response->is_success){  
		print  "post success\n";
		my $xx=$response->content;
		my @contents=split "\n",$xx;
		my $t=0;
		foreach my $line (@contents) {
			$t=1 if ($line=~/Automatic Annotation Server Ver/);
		}
		unless ($t) {
			sleep 1800;
			print  "post did not successs,will try again half hour later\n";

			$ko=&kaas($url,$sequence,$mail,$org,$job);
		}
	}else{  
		print "post did not successs,will try again half hour later\n";
		sleep 1800;
		$ko=&kaas($url,$sequence,$mail,$org,$job);
	}
	print "looking for kaas job id\n";

	my $user_url="http://www.genome.jp/kaas-bin/kaas_main?mode=user&mail=$mail";
	my $kaas_job=&kaas_get($user_url,$job);  
	print $kaas_job,"\n";
	my $ko_url="http://www.genome.jp/tools/kaas/files/dl/$kaas_job/query.ko";
	until ($ko) {
		$ko=get $ko_url;
	}
	return $ko;

}

sub kaas_get{
	my ($url,$key)=@_;
	my $content=get $url;  
	my $kaas_job;
	unless (defined $content) {
		print "can not get $url ,will try again 10 min later ";
		sleep 600;
		$kaas_job=&kaas_get($url);
	}
	my @lines=split "\n",$content;
	for (my $i=0;$i<@lines ;$i++) {
		next unless($lines[$i]=~/$key/);
		($kaas_job)=$lines[$i-2]=~/id=(\d+)/;
		my ($statue)=$lines[$i+2]=~/(\w+)$/;
		print $statue,"\t",`date`,"\n";
		if ($statue eq "failed") {
			die "kaas analysis failed ,connect shenl for help";
		}elsif ($statue eq "computing") {
			sleep 600;
			$kaas_job=&kaas_get($url,$key);
		}elsif ($statue eq "complete") {
			return $kaas_job;
		}
		return $kaas_job;

	}
}


=head2  merge
 Title   : Command_option
 Usage   : my $annotation = &merge($unigene,$nr,$go,$kegg,$nog,$dout);
 Function: merge all annotation result to one file 
 Return  : annotation result file
 Args    : unigene,nr hash reference ,go kegg and nog result file ,output directory
=cut
sub merge{
	my ($unigene,$nr,$go,$kegg,$nog,$swiss,$dout)=@_;
	my %annotation;
	open (GO,$go)or die $!;
	while (<GO>) {
		chomp $_;
		next if(/^$/);
		my $name=(split "\t",$_)[0];
		my ($id)=$_=~/(GO:\d+)/;
		$annotation{$name}{"go"}{$id}=1;
	}
	close GO;
	open (KEGG,$kegg)or die $!;
	while (<KEGG>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		$annotation{$lines[0]}{"ko"}=$lines[1];
	}
	close KEGG;
	open (NOG,$nog)or die $!;
	while (<NOG>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\t",$_;
		$annotation{$lines[0]}{"mem"}=$lines[1]||'-';
		$annotation{$lines[0]}{"fun"}=$lines[2]||'-';
	}
	open SWISS,"$swiss" or die $!;
	while (<SWISS>) {
		chomp $_;
		my @lines=split "\t",$_;
		$annotation{$lines[0]}{"swiss"}||=$lines[6];
	}
	open OUT,">$dout/Annotation.txt";
	$/=">";
	open IN,$unigene or die $!;
	print OUT join("\t","Unigene ID","Length","GO","KEGG","eggNOG","eggNOG_Categore","Swissprot","NR"),"\n";
	my ($name,$len,$go_ann,$kegg_ann,$ec,$nog_mem,$nog_fun,$nr_ann,$swiss_ann);
	while (<IN>) {
		chomp $_;
		next if(/^$/);
		my @lines=split "\n",$_;
		$name=shift @lines;
		$len=length(join "",@lines);
		$go_ann=join(";",keys %{$annotation{$name}{"go"}});
		$kegg_ann=$annotation{$name}{"ko"}||'-';
		$nog_mem=$annotation{$name}{"mem"}||'-';
		$nog_fun=$annotation{$name}{"fun"}||'-';
		$nr_ann=$$nr{$name};
		$swiss_ann=$annotation{$name}{"swiss"}||"-";
		print OUT $name,"\t",$len,"\t",$go_ann||'-',"\t",$kegg_ann,"\t",$nog_mem||'-',"\t",$nog_fun||'-',"\t",$swiss_ann,"\t",$nr_ann,"\n";
	}
	return "$dout/Annotation.txt";
}
