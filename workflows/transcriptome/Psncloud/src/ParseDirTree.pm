package ParseDirTree;
use utf8;
use Encode;
use YAML::XS;
use Exporter 'import';
use Data::Dumper;
use Carp;
use IPC::Run qw( start pump finish );

our @ISA = qw(Exporter);
our @EXPORT = qw(TreeToHash joinPath directory_structure writeToFile);


our $fileTreeLevelSplit = 4;

sub TreeToHash{
	my $tree=shift @_;
	if (!$tree) {
		die "input string is empty ,die in TreeToHash\n";
	}
	if ($_[0]) {
		$fileTreeLevelSplit=shift @_;
	}
	my %structure;
#	open IN,$tree or die $!;
	my %point;
	my $front_point;
	@lines=split "\n",$tree;
	if (-f $tree) {
		open TMP,$tree or die $!;
		@lines=<TMP>;
		close TMP;
	}
	foreach (@lines) {
		chomp $_;
		next if($_=~/^\s*$/);
		$_=encode_utf8($_);
		my ($prefix,$name)=$_=~/(.* )(.+)/;
		
		if (!$prefix) {
			$name=$_;
			$structure{$name}={};
			$point{0}=$structure{$name};
			next;
		}
		if ($prefix =~/\S$/) {
			die "$_:\nfind multipul \" \" , seams file/dir name with \" \" in it, check it !\n";
		}
		if (length($prefix) % 4 ==1) {
			$prefix=~s/ $//;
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
#		print "current dir :$key\t","pre dir:$path\n";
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

sub makedir{
	my($out,$err);
	foreach my $path (@_) {
		IPC::Run::run ["mkdir","-p",$path],\undef,\$out,\$err;
		if($?){
			die $err ;
        }
    }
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


sub writeToFile{
	my ($string,$file)=@_;
	print $file,"\n";
	open OUT,">".$file or die $!;
	print OUT $string,"\n";
	close OUT;
}


sub loadToNamespace{
}




1;