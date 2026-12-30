package refmRNA::checkFile;
use Exporter 'import';
use Data::Dumper;
use Carp;
#use FindBin qw($Bin $Script);
use IPC::Run qw( start pump finish );
use utf8;
use Encode;

our @ISA = qw(Exporter);
our @EXPORT = qw( checkFile );


sub checkFile{
    my @paths=@{$_[0]};
    my $cfg=$_[1];
    my $outDir=$_[2];
    $outDir=~s/\/$//;
	my %strings;
    my @contrasts= ref $cfg->{'Global'}{'mRNAContrast'} eq "ARRAY" ? @{$cfg->{'Global'}{'mRNAContrast'}} : ($cfg->{'Global'}{'mRNAContrast'});
	map{my @comp=split ",",$_;push @{$strings{"compareGroup"}},$comp[0]."_vs_".$comp[1]}@contrasts;
    $strings{"sample"}=$cfg->{'Global'}->{'samples'} ;
    

    my @newpaths=();
    map{push @newpaths,&extend_value($_,\%strings)}@paths;

    open CHK,">$outDir/input/uploadFile.checkout";
    open NO,">$outDir/input/uploadFile.notExist";
    print CHK "fileName\tType\tStatus\n";
    print NO "fileName\tType\tStatus\n";
    foreach my $path(@newpaths){
#        $path=decode_utf8($path);
        my $type= -d $path ? "dir" : "file";
        my $statue= `ls -l $path ` ? "YES" : "NO";
        $path=~s/$outDir/\./;
        print CHK join("\t",$path,$type,$statue),"\n";
        print NO join("\t",$path,$type,$statue),"\n" if $statue ne "YES";
    }
    close CHK;
}

sub extend_value{
    my ($string,$cfg)=@_;
    my ($value)=$string=~/\{([^\{]*)\}/;
    if(defined $value && !defined $cfg->{$value}){
        print "erro:undefined value($value) in file list!\n";
        return "";
    }
    my @strings=();
    return $string if (!defined $value);
    foreach $s (@{$cfg->{$value}}){
        my $newstring=$string;
        $newstring=~s/\{([^\{]*)\}/$s/g;
        if($newstring=~/\{([^\{]*)\}/){
            push @strings,&extend_value($newstring,$cfg);
        }else{  
            push @strings,$newstring;
        }
        push @strings,$newstring;
    }
    return(@strings);
}

1;