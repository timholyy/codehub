#################################################
###  package name: Write_json
###  description: write structural json string
###  author: jianjie
###  date: 2018.1.6
###  version: 1.0
##################################################

package Write_json;

use strict;
use warnings;
use Exporter;
use Data::Dumper;
use Carp qw(cluck);

our @ISA = qw(Exporter); 
our @EXPORT = qw(write_json);
our @EXPORT_OK = qw(write_json);
our $VERSION = 1.00;

sub write_json{
	my $in=$_[0];
	
	my $str;
	if(ref($in) eq "HASH"){
		$$str.="{";
                iter_hash($in,$str,"");
                $$str.="}\n";
	}
	
}

sub iter_hash{
	my $hash=$_[0];
	my $str=$_[1];
	my $tab=$_[2];
	
	my @keys=sort_hash($hash);
	foreach my $i (0..$#keys){
		my $key=$keys[$i];
		
		if($i==0){
			$$str.="\"$key\":";
		}else{
			$$str.=",\n$tab\"$key\":";
		}

		if( ref($hash->{$key}) eq "HASH"){
			$$str.="{\n";
			iter_hash($hash->{$key},$str,$tab."\t");
			$$str.="}";
		}elsif(ref($hash->{$key}) eq "ARRAY"){
			$$str.="[\n";
			iter_array($hash->{$key},$str,$tab."\t");
			$$str.="\n$tab]";
		}elsif($hash->{$key} =~ /^[+\-]?([1-9]\d*|0)(\.\d+)?([eE][+\-]?([1-9]\d*|0)(\.\d+)?)?$/ ){
			$$str.="$hash->{$key}";
		}else{
			$$str.="\"$hash->{$key}\"";
		}
	}
}

## description: sort a hash by its values
## sort order: scalar > array > hash
## if the value of scalar is "id","name"
## they will be put as first
## accept specified order
sub sort_hash {
	my $input_ref =$_[0];
	my $scalar_order=$_[1];

	my @scalar;
	my %scalar;
	my @array;
	my @hash;
	foreach my $key (keys %$input_ref ){
		if(ref($input_ref->{$key}) eq "ARRAY"){
			push @array,$key;
		}elsif(ref($input_ref->{$key}) eq "HASH"){
			push @hash,$key;
		}else{
			$scalar{$key}=1;
		}
	}

	my @scalar_order;
	if($scalar_order){
		@scalar_order=@$scalar_order;
	}else{
		@scalar_order=("ID","id","Name","NAME","name");
	}
	map { if($scalar{$_}){
        	push @scalar,$_;
                delete $scalar{$_};
               	} } @scalar_order;
	push @scalar,(keys %scalar);

	my @return=(@scalar,@array,@hash);
	return @return;
}

sub iter_array{
        my $array=$_[0];
        my $str=$_[1];
        my $tab=$_[2];

	my @array=@$array;
        foreach my $i (0..$#array){
		my $ele=$array[$i];
                if($i==0){
                        $$str.="$tab";
                }else{
                        $$str.=",\n$tab";
                }

                if( ref($ele) eq "HASH"){
                        $$str.="{";
                        iter_hash($ele,$str,$tab);
                        $$str.="}";
                }elsif(ref($ele) eq "ARRARY"){
                        $$str.="[\n";
                        iter_array($ele,$str,$tab."\t");
                        $$str.="]";
                }elsif($ele =~ /^[+\-]?([1-9]\d*|0)(\.\d+)?([eE][+\-]?([1-9]\d*|0)(\.\d+)?)?$/ ){
                        $$str.="$ele";
                }else{
			$$str.="\"$ele\"";
		}
        }
}

1;
