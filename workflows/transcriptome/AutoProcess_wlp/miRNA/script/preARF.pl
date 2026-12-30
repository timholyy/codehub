#!perl -w
use strict;

my $usage=<<"USAGE";
	Usage:
		perl $0 <ALL_ARF> <ID_file> <for_Type> <out>
		for_Type:one of gene,repeat,ncRNA,piRNA,novo
USAGE

die $usage if(@ARGV==0);

my ($ARF,$id_file,$for_type,$out)=@ARGV;

my $list=&ID_LIST($id_file,$for_type);
my %list=%{$list};

open R,">$out";
open F,$ARF;
while (<F>) {
	next unless(/\S/);
	chomp;
	my ($id)=(split("\t",$_))[0];
#	print "$id\n";
	next if(exists $list{$id});
	print R "$_\n";
}
close F;
close R;


sub ID_LIST{
	my ($id_file,$type)=@_;
	
	my %list;
	open F,$id_file;
	while (<F>) {
		next unless(/\S/);
		chomp;
		my ($ex_type,$file)=split("\t",$_);
		next unless(-e $file);
		print "[READ] $file\n";
		if($type eq "novo"){
			next if($ex_type eq "novo");
		}
		if($type eq "gene"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon")or ($ex_type eq "intron"));
		}
		if($type eq "repeat"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon") or ($ex_type eq "intron") or ($ex_type eq "repeat"));
		}
		if($type eq "ncRNA"){
			next if(($ex_type eq "novo")or ($ex_type eq "exon") or ($ex_type eq "intron")or ($ex_type eq "repeat") or ($ex_type eq "rRNA") or ($ex_type eq "snoRNA") or ($ex_type eq "snRNA") or ($ex_type eq "tRNA"));
		}
		open FF,$file;
		while (<FF>) {
			next unless(/\S/);
			chomp;
			$list{$_}=1;
		}
		close FF;

	}
	close F;
	return(\%list);
}

# miRNA > piRNA > ncRNA( rRNA > tRNA > snRNA > snoRNA) > repeat > gene(exon > intron) > novel miRNA
# miRNA > piRNA > ncRNA > repeat > gene > novel miRNA

