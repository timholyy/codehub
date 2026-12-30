#!perl -w
use strict;
die ("\nUSAGE: perl $0 <files> <out>\n\n") if(@ARGV==0);


my ($files,$out)=@ARGV;

my @sample;
my %mrd;
open F,"$files";
while (<F>) {
	next unless(/\S/);
	chomp;
	my ($sample,$mrd_file)=(split("\t",$_));
	push @sample,$sample;
	my %tmp=%{&MRD_SINGLE($sample,$mrd_file)};
	%mrd=(%mrd,%tmp);
}
close F;
#			$info{$sample}{$name}{$site}{type}=$type;
#			$info{$sample}{$name}{$site}{ref}=$ref;
#			$info{$sample}{$name}{$site}{edit}{$edit}{count}=$count;	
#			$info{$sample}{$name}{$site}{edit}{$edit}{per}=$per;

my %mrd_reset;
foreach my $sample (keys %mrd) {
	foreach my $name (keys %{$mrd{$sample}}) {
		foreach my $site (keys %{$mrd{$sample}{$name}}) {
			next unless(exists $mrd{$sample}{$name}{$site}{type});
			next unless(exists $mrd{$sample}{$name}{$site}{ref});
			my $type=$mrd{$sample}{$name}{$site}{type};
			my $ref=$mrd{$sample}{$name}{$site}{ref};
			foreach my $edit (keys %{$mrd{$sample}{$name}{$site}{edit}}) {
				my $count=$mrd{$sample}{$name}{$site}{edit}{$edit}{count};
				my $per=$mrd{$sample}{$name}{$site}{edit}{$edit}{per};
				$mrd_reset{$name}{$type}{$site}{$ref}{$sample}{"$edit,$count,$per%"}=1;
			}
		}
	}
}

open R,">$out";
print R "miRNA	Location	Site	Ref	".(join("\t",@sample))."\n";
foreach my $name (keys %mrd_reset) {
	foreach my $type (keys %{$mrd_reset{$name}}) {
		foreach my $site (sort{$a<=>$b}(keys %{$mrd_reset{$name}{$type}})) {
			my $term="$name	$type	$site";
			my @ref= (keys %{$mrd_reset{$name}{$type}{$site}});
			die("$term	$ref[0]	$ref[1]\n") if(@ref>1);
			$term.="	$ref[0]";
			foreach my $sample (@sample) {
				if(exists $mrd_reset{$name}{$type}{$site}{$ref[0]}{$sample}){
					my $tmp=join("; ",(keys %{$mrd_reset{$name}{$type}{$site}{$ref[0]}{$sample}}));
					$term.="	$tmp";
				}else{
					$term.="	-";
				}

			}
			print R "$term\n";
		}
	}
}
close R;

sub MRD_SINGLE{
	my $sample=$_[0];
	my $mrd_file=$_[1];
	my %info;
	my ($name,$type,$site,$ref,$edit,$count,$per);
	open FF,$mrd_file;
	while (<FF>) {
		chomp;
		if(/^>(\S+)/){
			$name=$1;
		}elsif(/^5/){
			$type="5'";
		}elsif(/^3/){
			$type="3'";
		}elsif(/^stem/){
			$type="stem-loop";
		}elsif(/^site(\d*):/){
			$site=$1;
		}elsif(/^([A-Z])\->([A-Z]):(\d+)\s+([0-9\.]+)%/){
			$ref=$1;
			$edit=$2;
			$count=$3;
			$per=$4;
			$info{$sample}{$name}{$site}{type}=$type;
			$info{$sample}{$name}{$site}{ref}=$ref;
			$info{$sample}{$name}{$site}{edit}{$edit}{count}=$count;	
			$info{$sample}{$name}{$site}{edit}{$edit}{per}=$per;
		}
		$ref=0;
		$edit=0;
		$count=0;
		$per=0;
	}

	close FF;
	return(\%info);
}



=cut
open R,">$out";
print R "miRNA	Type	Site	Ref	A	U	C	G\n";
foreach my $name (keys %info) {
	foreach my $site (sort{$a<=>$b}(keys %{$info{$name}})) {
		my @term;
		push @term,$name;
		my $type=$info{$name}{$site}{type};
		my $ref=$info{$name}{$site}{ref};
		push @term,"$type";
		push @term,"$site";
		push @term,"$ref";
		
		if(exists $info{$name}{$site}{edit}{A}){
			my $count=$info{$name}{$site}{edit}{A}{count}||0;
			my $per=$info{$name}{$site}{edit}{A}{per}||0;
			my $editCount="$count, $per%";
			push @term,$editCount;
		}else{
			push @term,"0";
		}
		if(exists $info{$name}{$site}{edit}{U}){
			my $count=$info{$name}{$site}{edit}{U}{count}||0;
			my $per=$info{$name}{$site}{edit}{U}{per}||0;
			my $editCount="$count, $per%";
			push @term,$editCount;
		}else{
			push @term,"0";
		}
		if(exists $info{$name}{$site}{edit}{C}){
			my $count=$info{$name}{$site}{edit}{C}{count}||0;
			my $per=$info{$name}{$site}{edit}{C}{per}||0;
			my $editCount="$count, $per%";
			push @term,$editCount;
		}else{
			push @term,"0";
		}
		if(exists $info{$name}{$site}{edit}{G}){
			my $count=$info{$name}{$site}{edit}{G}{count}||0;
			my $per=$info{$name}{$site}{edit}{G}{per}||0;
			my $editCount="$count, $per%";
			push @term,$editCount;
		}else{
			push @term,"0";
		}
	my $term=join("\t",@term);
	print R "$term\n";
	}
}
close R
