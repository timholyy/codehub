#!perl -w
use strict;
use FindBin qw($Bin $Script);

my $usage=<<"USAGE";
	Usage:
		perl $0 <novo.txt> <Novol/Swiss_tmp> <Novol/egg_tmp> <Novol/NR_tmp> <out> <Novol/novo_transcript.fa> <RNAPredict_Dir> <Protein.fa>

USAGE
if(@ARGV==0){
	die $usage;
}

my ($Novo,$swiss,$egg,$NR,$out,$novelFA,$RNAPredict,$mRNA_list)=@ARGV;
unless(-d "$RNAPredict/sRNA/"){
	`mkdir "$RNAPredict/sRNA/"`;
}

`perl $Bin/blastXmlParser.pl $swiss $RNAPredict/uniport.txt && awk '{if(!a[\$1]){print;a[\$1]=1}}' $RNAPredict/uniport.txt |cut -f 1,7 > $RNAPredict/uniport.tophit`;
`perl $Bin/blastXmlParser.pl $egg $RNAPredict/eggnog.txt && awk '{if(!a[\$1]){print;a[\$1]=1}}' $RNAPredict/eggnog.txt |cut -f 1,7 > $RNAPredict/eggnog.tophit`;
`perl $Bin/blastXmlParser.pl $NR $RNAPredict/nr.txt &&  awk '{if(!a[\$1]){print;a[\$1]=1}}' $RNAPredict/nr.txt|cut -f 1,7 > $RNAPredict/nr.tophit`;
my %ann;
open S,"$RNAPredict/uniport.tophit";
while (<S>) {
	chomp;
	next unless(/\S/);
	next if(/^\#/);
	my ($id,$name)=(split("\t",$_))[0,1];
	$id=~s/::.*//g;
	next if(exists $ann{$id}{swiss});
	$ann{$id}{swiss}=$name;
}
close S;

open S,"$RNAPredict/eggnog.tophit";
while (<S>) {
	chomp;
	next unless(/\S/);
	next if(/^\#/);
	my ($id,$name)=(split("\t",$_))[0,1];
	$id=~s/::.*//g;
	next if(exists $ann{$id}{egg});
	$ann{$id}{egg}=$name;
}
close S;

open S,"$RNAPredict/nr.tophit";
while (<S>) {
	chomp;
	next unless(/\S/);
	next if(/^\#/);
	my ($id,$name)=(split("\t",$_))[0,1];
	$id=~s/::.*//g;
	next if(exists $ann{$id}{NR});
	$ann{$id}{NR}=$name;
}
close S;


my %RNAPredict_id;
open N,"$Novo";
open R,">$out";
while (<N>) {
	chomp;
	if(/^ID/){
		print R "$_\n";
		next;
	}
	my @d=(split("\t",$_));
	my $id=$d[0];
	my $swiss=$ann{$id}{swiss}||"-";
	my $egg=$ann{$id}{egg}||"-";
	unless(exists $ann{$id}{NR}){
		$RNAPredict_id{$id}=1;
	}
	my $NR=$ann{$id}{NR}||"-";
	$d[1]=~s/gi\|\d+\|ref\|//g;
	$d[1]=~s/\|$//g;
	print R (join("\t",@d))."	$swiss	$egg	$NR\n";
}
close N;
close R;

my $sys;
$/=">";
open R1,">$RNAPredict/RNAPredict_transcript.fa";
open F,"$novelFA";
while (<F>){
	next unless(/\S/);
	chomp;
	next unless(/[A-Z]/);
	my ($name,$seq)=(split(/\n/,$_))[0,1];
	$name=~s/::.*//g;
	if(exists $RNAPredict_id{$name}){
		print R1 ">$name\n$seq\n";
		#open FL,"$mRNA_list";
		#my @mRNA=split("\n",<FL>);
		#foreach my $mRNA (@mRNA){
		#	next unless($mRNA=~/\S/);
		#	chomp($mRNA);
		#	$mRNA=(split("\t",$mRNA))[1];
		#	$mRNA=~s/.fna//g;	
		#	$sys.="/opt/bin/intarna-1.2.5/src/IntaRNA -t mRNA/$mRNA.fna -m sRNA/$name -n -o > out/$mRNA\_$name.out\n";
		#}
		#close FL;
		open R2,">$RNAPredict/sRNA/$name";
		print R2 ">$name\n$seq\n";
		close R2;
	}

}
close R;
#print $sys;
