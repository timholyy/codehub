package refmRNA;
use Encode;
use YAML::XS;
use Exporter 'import';
use Data::Dumper;
use Carp;

our @ISA = qw(Exporter);
our @EXPORT = qw(TreeToHash loadconfig directory_structure);


our $fileTreeLevelSplit = 4;

sub TreeToHash{
	my $tree=shift @_;
	if ($_[0]) {
		$fileTreeLevelSplit=shift @_;
	}
	my %structure;
#	open IN,$tree or die $!;
	my %point;
	my $front_point;
	@lines=split "\n",$tree;
	foreach (@lines) {
		chomp $_;
		next if($_=~/^\s*$/);
		
		my ($prefix,$name)=$_=~/(.* ) (.+)/;
		
		if (!$prefix) {
			$name=$_;
			$structure{$name}={};
			$point{0}=$structure{$name};
			next;
		}
		if ($prefix =~/\S$/) {
			die "$_:\nfind multipul \"- \" , seams file/dir name with \"- \" in it, check it !\n";
		}

		my $level=length($prefix)/$fileTreeLevelSplit;
		if ($level=~/\./) {
			die "$_:\nlevel($level) not integer, current levelsplit is $fileTreeLevelSplit\n",$prefix,length($prefix),"\n";
		}
		my $father_point=$point{$level-1};
		$father_point->{$name}={};
		$point{$level}=$father_point->{$name};
		&deleteLowerLevel($level,\%point);
		
	}
	return %structure;
}


sub joinPath{
	my ($hash,$path)=@_;
	$path||=".";
	my @paths;
	if (scalar(keys %{$hash}) == 0 ) {
		return $path;
	}
	foreach $key (sort keys %{$hash}) {
		print "current dir :$key\t","pre dir:$path\n";
		my $current_path=$path."/".$key;
		$current_path=$key if($key eq ".");
		if (ref $hash->{$key} ne 'HASH') {
			push @paths,$current_path;
		}else{
			my @tmp_path=&joinPath($hash->{$key},$current_path);
			push @paths,@tmp_path;
		}
#		sleep 1;
	}
	return @paths;

}




sub deleteLowerLevel{
	my ($level,$point)=@_;
	my %hash;
	foreach my $key (keys %{$point}) {
		unless ($key > $level) {
			$hash{$key}=$point->{$key};
		}
	}
	$point=\%hash;

}




sub loadToNamespace{
}




1;