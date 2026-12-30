#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::ArgParse;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);

my $BEGIN_TIME=time();
my $version="1.0.0";
#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my $arguments = Getopt::ArgParse->new_parser(
		description => 'This is a templete program',
		epilog      => 'This is a templete program ',
);

$arguments -> add_arg('--annotation', '-a', required => 1, type => "Scalar", help => "annotation file ");
$arguments -> add_arg('--keggDB', '-k', required => 1, type => "Scalar", help => "local directory for kegg");
$arguments -> add_arg('--org', '-g', required => 1, type => "Scalar", help => "organism in kegg");
$arguments -> add_arg('--output', '-o', required => 1, type => "Scalar", help => "output file or directory ");

$arguments -> print_usage() if( @ARGV < 1); 

my $opt=$arguments -> parse_args();

#######################################################################################
#
#######################################################################################
my %annotation=&Get_Annotation($opt->annotation);
my $keggDB=$opt->keggDB;
my $org=$opt->org;
my $output=$opt->output;

my %orgPathway;

my $orgfile="$keggDB/ko/Pathway/$org";

unless (-f $orgfile) {
	die "there is no org:$org pathway in given KEGGDB, pleace change to default ko pathway\n";
	$orgfile="$keggDB/ko/Pathway/ko";
	$org="ko";
	die "can not file any pathway file \n" unless(-f $orgfile);
}

open PATHWAY,$orgfile;
while (<PATHWAY>) {
	chomp $_;
	next if(!/\S/);
	my @lines=split "\t",$_;
	$lines[0]=~s/$org//;
	if ($lines[0]=~/^path:map/) {
		$lines[0]=~s/path:map//;
	}
	$orgPathway{$lines[0]}=$lines[1];

}

close PATHWAY;

my $pathway2KO="$keggDB/ko/pathwayToKO";

my %KO2pathway;

open KO,$pathway2KO or die $pathway2KO.":".$!;
while (<KO>) {
	chomp $_;
	next if(!/\S/);
	my @lines=split "\t",$_;
	$lines[0]=~s/ko//;
	$KO2pathway{$lines[1]}{$lines[0]}=1;

}
close KO;

my $pathwayLevel="$keggDB/ko/pathway_level";

my %levelinfo;

open LEVEL,$pathwayLevel or die $pathwayLevel.":".$!;

while (<LEVEL>) {
	chomp $_;
	next if(!/\S/);
	my @lines=split "\t",$_;
	$lines[0]=~s/^ko//;
	$levelinfo{$lines[0]}=join("\t",@lines[1..$#lines]);

}
close LEVEL;


if ($org eq "plant"||$org eq "animal"||$org eq "fungi"||$org eq "prokaryotes"||$org eq "protists") {
	$org ="ko";
}

my %pathway2gene;
foreach my $gene (keys %{$annotation{"KEGG"}}) {
	my $K=$annotation{"KEGG"}{$gene};
	foreach my $pathway (keys %{$KO2pathway{$K}}) {
		my $pathwayName=$orgPathway{$pathway};
		next unless(defined $pathwayName);
		my $level=$levelinfo{$pathway};
#		die "can not file level info for given pathway : $pathway" unless (!$level);
#		print $pathway,"\n";
		push @{$pathway2gene{$org.$pathway}},join("\t",$gene,$level,$pathwayName,$K,$annotation{"Name"}{$gene}||'-');
	}
}

open OUT,">$output" or die $!;
foreach my $pathway (sort keys %pathway2gene) {
	foreach my $info (@{$pathway2gene{$pathway}}) {
		print OUT join("\t",$pathway,$info),"\n";
	}
}





#######################################################################################
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub Get_Annotation{
	my $infile=shift @_;
	my %hash;
	open ANNO,$infile or die $!;
	my $head=<ANNO>;
	chomp $head;
	my @heads=split "\t",$head;
	foreach my $i (0..$#heads){
		if($heads[$i] eq "KO"){
			$heads[$i]="KEGG";
		}
		if ($heads[$i] =~/^name/i||$heads[$i]=~/^symbol/i) {
			$heads[$i]="Name";
		}
	}
	while (<ANNO>) {
		chomp $_;
		s/\r//;
		my @lines=split "\t",$_;
		for (my $i=1;$i < @heads ;$i++) {
			print $i,"\t",$heads[$i],"\t",$_,"\n" if !defined $lines[$i];
			$hash{$heads[$i]}{$lines[0]}=$lines[$i] unless($lines[$i] eq '-' ||  $lines[$i] eq '');
		}
	}
	close ANNO;
	shift @heads;
	$hash{"head"}=\@heads;
	return %hash;
}
################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
