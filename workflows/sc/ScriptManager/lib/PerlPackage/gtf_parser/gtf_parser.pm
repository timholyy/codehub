#################################################
##  package name: gtf_parser
##  description: parse gtf
##  author: jianjie
##  date: 2018.7.19
##  version: 1.0
#################################################
package PerlPackage::gtf_parser::gtf_parser;
use ScriptManager;

use strict;
use warnings;
use Data::Dumper;
use Carp qw(cluck);
use Exporter;

our @ISA = qw(Exporter);
our @EXPORT = qw(new read_gene next_gene next_transcript next_group next_feature 
		parse_feature parse_attr reconstruct_gtf filter_feature filter_children filter_grandchildren 
		query_gene query_transcript calculate_exon_cov);
our @EXPORT_OK = qw(new read_gene next_gene next_transcript next_group next_feature
		parse_feature parse_attr reconstruct_gtf filter_feature filter_children filter_grandchildren 
		query_gene query_transcript calculate_exon_cov);
our $VERSION = 1.0;

my %colnames=(
	0 => "seqname",
	1 => "source",
	2 => "type",
	3 => "start",
	4 => "end",
	5 => "score",
	6 => "strand",
	7 => "frame",
	8 => "attr"
);

## create a gtf_parser object
## object attributes:
##	file => a gtf file path
##	fh => a file handler to read file
##	format => gtf or gff
sub new {
	my $class = shift;

	my $self = {};
	my %opt=@_;
	$self->{"opt"}=\%opt;

	if($opt{"fh"}){
		my $fh=$opt{"fh"};
		if(fileno($fh) ==0 || fileno($fh)){ # 0 is STDIN
			$self->{"fh"}=$fh;
		}else{
			die "[ERROR] filehandler $fh is not effective!\n";
		}
	}elsif($opt{"file"}){
		my $fh;
		open $fh, ($opt{"file"} =~ /\.gz$/ ? "gunzip -c $opt{'file'}" : 
				$opt{"file"} =~ /\.zip$/ ? "unzip -p $opt{'file'}" : 
				$opt{"file"} ) or die $!;
		$self->{"fh"}=$fh;
		#}elsif(ref($_[0]) eq "SCALAR"){
			#$self->{"str"}=$_[0];
	}else{
		die "[ERROR] neither a file handler nor a file is offered!\n";
	}

	$self->{"format"} = $opt{"format"} || "gtf";
	die "[ERROR] format is neither gtf nor gff!\n" if $self->{"format"} ne "gtf" && $self->{"format"} ne "gff";

	$self->{"colnames"}=\%colnames;

	bless $self, $class;
	return $self;
}

## description: read gtf lines of a gene
## note: all gene-level structures will be handled as 
##	gene, like pseudogene, because both of them 
##	have gene_id attribute. The same with transcript.
sub read_gene{
	my $self=shift;

	die "[ERROR] Only gtf format could use this function!!\n" unless $self->{"format"} eq "gtf";
	my $fh=$self->{"fh"};
	my $lines;
	my $target_id='';
        while(<$fh>){
                next if /^#/;
		my ($cur_id)= $_ =~/gene_id \"([^\"]+)\"/;
		if($cur_id){
                	if($cur_id ne $target_id){
                	        if($lines){
                	                seek($fh, -length($_), 1);
                	                last;
                	        }
				($target_id)= $_ =~/gene_id \"([^\"]+)\"/;
                	        $lines .=$_;
                	        next;
                	}else{
                	        next unless $lines;
                	        $lines .=$_;
                	}
		}else{
			warn "[WARNING] line $_ doesn't contain gene_id, it will be ignored!\n";
		}
        }

	return $lines;
}

## description: separate gene or trasncript content
##      from string
## parameter:
##      type => gene or transcript, default gene
## note: all gene-level structures will be handled as 
##      gene, like pseudogene, because both of them 
##      have gene_id attribute. The same with transcript.
sub separate_content{
	my %opt=@_;

        $opt{"type"} ||="gene";
        my $lines;
        my $target_id='';
	my @content;
	my @lines=split /\n/, $opt{"content"};
	foreach my $line (@lines){
                next if $line=~/^#/;
                my ($cur_id)= $line =~/$opt{"type"}_id \"([^\"]+)\"/;
                if($cur_id ne $target_id){
                        push @content, $lines if $lines;
                        ($target_id)= $line =~/$opt{"type"}_id \"([^\"]+)\"/;
                        $lines =$line."\n";
                        next;
                }else{
                        next unless $lines;
                        $lines .=$line."\n";
                }
        }
	push @content, $lines;
	return \@content;
}

## description: parse gtf lines of a gene
## note: all gene-level structures will be handled as 
##      gene, like pseudogene, because both of them 
##      have gene_id attribute. The same with transcript.
sub next_gene{
        my $self=shift;

	die "[ERROR] Only gtf format could use this function!!\n" unless $self->{"format"} eq "gtf";
        my $fh=$self->{"fh"};
	return undef if eof($fh);

        my $target_gene='';
        my $gene;
	my %transcript;
        while(<$fh>){
                next if /^#/;
		chomp;
                my ($cur_gene) = $_ =~ /gene_id \"([^\"]+)\"/;
		if ($cur_gene){
                	if ($cur_gene ne $target_gene && $target_gene){
                	        seek($fh, -length($_)-1, 1);
                	        last;
                	}
			my $feature = parse_feature($_);
                        $target_gene = $feature->{"attrs"}{"gene_id"};
			if ($feature->{"type"} eq "gene"){
				$gene = $feature;
			}elsif($feature->{"type"} eq "transcript" or $feature->{"type"} eq "mRNA"){
				$transcript{$feature->{"attrs"}{"transcript_id"}} = $feature;

				$gene->{"start"} = !$gene->{"start"} || $gene->{"start"} > $feature->{"start"} 
						? $feature->{"start"} : $gene->{"start"};
				$gene->{"end"} = !$gene->{"end"} || $gene->{"end"} < $feature->{"end"}
                       				? $feature->{"end"} : $gene->{"end"};
				$gene->{"seqname"} ||= $feature->{"seqname"};
				$gene->{"strand"} ||= $feature->{"strand"};
				$gene->{"gene_id"} ||= $feature->{"attrs"}{"gene_id"};
			}elsif($feature->{"attrs"}{"transcript_id"}){
				push @{ $transcript{ $feature->{"attrs"}{"transcript_id"} }->{"children"} }, $feature;

				$gene->{"start"} = !$gene->{"start"} || $gene->{"start"} > $feature->{"start"}
						? $feature->{"start"} : $gene->{"start"};
                                $gene->{"end"} = !$gene->{"end"} || $gene->{"end"} < $feature->{"end"}                                                                          ? $feature->{"end"} : $gene->{"end"};
				$gene->{"seqname"} ||= $feature->{"seqname"};
                                $gene->{"strand"} ||= $feature->{"strand"};
				$gene->{"gene_id"} ||= $feature->{"attrs"}{"gene_id"};
			}
		}else{
			warn "[WARNING] line \'$_\' doesn't contain gene_id, it will be ignored!\n";
		}
        }

	map { $transcript{$_}->{"transcript_id"}=$_ } keys %transcript;
	push @{$gene->{"children"}}, values %transcript;
	$gene->{"gene_id"}=$target_gene;
	bless $gene, "PerlPackage::gtf_parser::gtf_parser"; # some gtf do not have gene type line, so bless here
        return $gene;
}

## description: parse gtf lines of a transcript
## note: all transcript-level structures will be handled as 
##      transcript, like mRNA, because both of them 
##      have transcript_id attribute.
sub next_transcript{
        my $self=shift;

	die "[ERROR] Only gtf format could use this function!!\n" unless $self->{"format"} eq "gtf";
        my $fh=$self->{"fh"};
        return undef if eof($fh);

        my $target_transcript='';
        my $transcript;
        while(<$fh>){
                next if /^#/;
                chomp;
                my ($cur_transcript) = $_ =~ /transcript_id \"([^\"]+)\"/;
                if ($cur_transcript){
                        if ($cur_transcript ne $target_transcript && $target_transcript){
                                seek($fh, -length($_)-1, 1);
                                last;
                        }
                        my $feature = parse_feature($_);
                        $target_transcript = $feature->{"attrs"}{"transcript_id"};
                        if ($feature->{"type"} eq "transcript" or $feature->{"type"} eq "mRNA"){
                                $transcript = $feature;
                        }elsif($feature->{"attrs"}{"transcript_id"}){
                                push @{ $transcript->{"children"} }, $feature;
                                $transcript->{"start"} = !$transcript->{"start"} || $transcript->{"start"} > $feature->{"start"}
                                                ? $feature->{"start"} : $transcript->{"start"};
                                $transcript->{"end"} = !$transcript->{"end"} || $transcript->{"end"} < $feature->{"end"}                                                         ? $feature->{"end"} : $transcript->{"end"};
                                $transcript->{"seqname"} ||= $feature->{"seqname"};
                                $transcript->{"strand"} ||= $feature->{"strand"};
				$transcript->{"transcript_id"} ||= $feature->{"attrs"}{"transcript_id"};
                        }
                }
        }

        $transcript->{"transcript_id"}=$target_transcript;
	bless $transcript, "PerlPackage::gtf_parser::gtf_parser"; # some gtf do not have transcript type line, so bless here
        return $transcript;
}

## description: parse a gff group
sub next_group{
        my $self=shift;

        my $fh=$self->{"fh"};
	die "[ERROR] Only gff format could use this function!\n" unless $self->{"opt"}{"format"} eq "gff"; 
        return undef if eof($fh);

        my $id='';
        my %group;
        my %children;
        while(<$fh>){
                next if /^#/;
                chomp;
                my ($parent) = $_ =~ /Parent=([^;]+);/;
                if (!$parent && $id ){
                	seek($fh, -length($_)-1, 1);
                        last;
                }else{
                        my $feature = parse_feature($_, format => "gff");
                        $id=@{$feature->{"attrs"}{"ID"}}[0];
                        if (!$feature->{"attrs"}{"Parent"}){
                                %group = %$feature;
				$group{"ID"}=@{$feature->{"attrs"}{"ID"}}[0];
                        }else{
                                push @{ $children{ @{$feature->{"attrs"}{"Parent"}}[0] }->{"children"} }, $feature;
                        }
			my @children;
			$children{$id}=\@children;
			$feature->{"children"}=\@children;
                }
        }

        return \%group;
}

## description: parse a gtf or gff line
sub next_feature{
        my $self=shift;

        my $fh=$self->{"fh"};
        return undef if eof($fh);

	my $feature;
        while(<$fh>){
                next if /^#/;
                chomp;
                $feature = parse_feature($_,format=>$self->{"format"});
		last;
        }

        return $feature;
}

## description: parse a single-line feature
## parameter line => gtf or gff content of a feature
sub parse_feature{
	my $line=shift;
	my %opt=@_;

	my %feature;
	$feature{"content"} = $line;
	my @c=split /\t/, $line;
	map { $feature{ $colnames{$_} } = $c[$_] } keys %colnames;

	$feature{"attrs"}=parse_attr($c[8], format => $opt{"format"});
	$feature{"gene_id"} = $feature{"attrs"}->{"gene_id"} if $feature{"type"} eq "gene";
	$feature{"transcript_id"} = $feature{"attrs"}->{"transcript_id"} if $feature{"type"} eq "transcript";

	bless \%feature, "PerlPackage::gtf_parser::gtf_parser";
	return \%feature;
}

## description: parse attributes of a gtf or gff
sub parse_attr{
        my $attr_text = shift;
	my %opt=@_;
	$opt{"format"} ||= "gtf";
	
	die "[ERROR] format is neither gtf nor gff!\n" unless $opt{"format"} eq "gtf" or $opt{"format"} eq "gff";
	my %attrs;
	my @attrs=split /;\s*/, $attr_text;
	foreach my $attr (@attrs){
		if($opt{"format"} eq "gtf"){
	                my ($key, $value)=split /\s+/,$attr;
	                $value=~s/"//g;
	                $attrs{$key}=$value;
	        }elsif($opt{"format"} eq "gff"){
			my ($key, $value)=split /=/,$attr;
                        @{$attrs{$key}}=split /,/,$value;
		}
	}

        return \%attrs;
}

## description: complement a feature object
## parameter:
##	self => a gene or a transcript object
sub complement{
	my $self=shift;
	my %feature=%{ $self };

	return \%feature if $feature{"content"};
	$feature{'seqname'}=$feature{"children"}[0]{"seqname"} || $feature{"children"}[0]{"children"}[0]{"seqname"};
        $feature{'source'}="gtfparser";
        $feature{'score'}=".";
        $feature{'strand'}=$feature{"children"}[0]{"strand"} || $feature{"children"}[0]{"children"}[0]{"strand"};
        $feature{'frame'}=".";

	if($feature{"gene_id"}){
		$feature{'type'}="gene";
		$feature{'attr'}='gene_id "'.$feature{"gene_id"}.'"; ';
                %{$feature{'attrs'}}=(gene_id => $feature{"gene_id"});
		#if children don't have content, get start and end from grandchildren
		if($feature{"children"}[0]{"content"}){
			$feature{'type'}="gene";
			($feature{"start"}, $feature{"end"})=get_range( $feature{"children"} );
		}else{
			my @children=map { @{$_->{"children"}} } @{$feature{"children"}};
			($feature{"start"}, $feature{"end"})=get_range( \@children );
		}
	}elsif($feature{"transcript_id"}){
		$feature{'type'}="transcript";
		($feature{"start"}, $feature{"end"})=get_range( $feature{"children"} );
                $feature{'attr'}='gene_id "'.$feature{"children"}[0]{"attrs"}{"gene_id"}.'"; transcript_id "'.$feature{"transcript_id"}.'"; ';
                %{$feature{'attrs'}}=(gene_id => $feature{"children"}[0]{"attrs"}{"gene_id"},
                                        transcript_id => $feature{"transcript_id"});
	}

	return \%feature;
}

## description: get range of gene or transcript
sub get_range{
        my @children=@{$_[0]};

        my ($start,$end);
        foreach my $child (@children){
                $start=$child->{"start"}  if !$start || ($start && $start > $child->{"start"});
                $end=$child->{"end"}  if !$end || ($end && $end < $child->{"end"});
        }
        return ($start,$end);
}

## description: reconstruct gtf of a feature
## parameter: 
##	self => a feature object, 
##	gtf => a string,
##	complement => a boolean value
sub reconstruct_gtf{
	my $self = shift;
	my %opt=@_;

	$opt{"gtf"} ||='';
	if($self->{"content"}){
		$opt{"gtf"} .= $self->{"content"}."\n";
	}elsif($opt{"complement"}){
		#if feature object doesn't have content but it needs complementing
		my $feature = $self->complement();
		$opt{"gtf"} .= join("\t", map { $feature->{$colnames{$_}} } sort keys %colnames)."\n";
	}
	
	if($self->{"children"}){
		foreach my $child (@{$self->{"children"}}){
			$opt{"gtf"} =$child->reconstruct_gtf(gtf=>$opt{"gtf"}, complement=>$opt{"complement"});
		}
	}

        return $opt{"gtf"};
}

## description: reconstruct gff line
### parameter: 
###      feature => a feature object, 
###      gff => a string,
sub reconstruct_gff{
	my $self = shift;
        my %opt = @_;

        $opt{"gff"} ||='';
	$opt{"gff"} .= join("\t", map { $self->{$colnames{$_}} } sort keys %colnames)."\n";

        if($self->{"children"}){
                foreach my $child (@{$self->{"children"}}){
                        $opt{"gff"} =$child->reconstruct_gff(gff=>$opt{"gff"});
                }
        }

        return $opt{"gff"};
}


## description: judge if a feature passes filtering 
## paramter: 
##	self => feature object
##	format => gtf or gff, default gtf
##	seqname => seqname, gtf column 1
##      source => annotation source, gtf column 2
##	type => feature type, gtf column 3
##      start => start, gtf column 4 
##      end => end, gtf column 5
##	score => score, gtf column 6
##      strand => strand, gtf column 7
##	frame => frame, gtf column 8
##      attrs => attributes, gtf column 9, must be hash
sub filter_feature{
	my $self = shift;
	my %opt=@_;

	my %feature= %{ $self };
	$opt{"format"} ||="gtf";
	die "[ERROR] format is neither gtf nor gff!\n" unless $opt{"format"} eq "gtf" or $opt{"format"} eq "gff";
	
	%feature = %{ complement( \%feature ) } unless $feature{"content"};
	return if $opt{"seqname"} && $feature{"seqname"} ne $opt{"seqname"};
	return if $opt{"source"} && $feature{"source"} ne $opt{"source"};
	return if $opt{"type"} && $feature{"type"} ne $opt{"type"};
	return if $opt{"start"} && $feature{"start"} < $opt{"start"};
	return if $opt{"end"} && $feature{"end"} > $opt{"end"};
	return if $opt{"strand"} && $feature{"strand"} ne $opt{"strand"};
	if($opt{"score"}){
		if($feature{"score"} eq "."){
			return;
		}else{
			return if $feature{"score"} < $opt{"score"};
		}
	}
	if($opt{"frame"}){
		if($feature{"frame"} eq "."){
			return;
		}else{
			return if $feature{"frame"} ne $opt{"frame"};
		}
	}
	if($opt{"hasAttr"}){
		print Dumper($opt{"hasAttr"});
		print $feature{"gene_id"}."\n";
		map { return unless $feature{"attrs"}{$_} } @{$opt{"hasAttr"}};
	}
	if($opt{"attrs"}){
		if($opt{"format"} eq "gtf"){
			map { return if $feature{"attrs"}{$_} ne $opt{"attrs"}{$_} } keys %{$opt{"attrs"}};
		}else{
			foreach my $attr (keys %{$opt{"attrs"}}){
				#true if there is a value in $feature{"attrs"}{$attr} array equal to $opt{"attrs"}{$attr}
				return unless grep { $_ eq $opt{"attrs"}{$attr} } @{$feature{"attrs"}{$attr}};
			}
		}
	}

	return 1;
}

## description:
## parameter:
##	feature => feature object, gene or transcript
##	gt => greater than, a number
##	eq => equal to, a number
##	lt => less than, a number
##	type => child type, default all
sub filter_children{
	my $self= shift;
        my %opt=@_;
	$opt{"format"} ||="gtf";

	if($self->{"children"}){
		#my $num= grep { $opt{"type"} ? $_->{"type"} eq $opt{"type"} : $_ } @{ $opt{"feature"}->{"children"} };
		my ($num, $flag);
		foreach my $child (@{ $self->{"children"} }){
			next if $opt{"type"} && $child->{"type"} ne $opt{"type"};
			$num++;
			$flag ||=$self->filter_feature(format => $opt{"format"}, 
						hasAttr => $opt{"hasAttr"}, 
						attrs => $opt{"attrs"}) if $opt{"hasAttr"} || $opt{"attrs"};
                }

		return if $opt{"gt"} && $num <= $opt{"gt"};
                return if $opt{"eq"} && $num != $opt{"eq"};
                return if $opt{"lt"} && $num >= $opt{"lt"};
		return 1;
	}else{
		return 1 if $opt{"lt"} && !$opt{"eq"} && !$opt{"gt"};
	}
	
}

## description:
## parameter:
##      self => feature object, gene
##      gt => greater than, a number
##      eq => equal to, a number
##      lt => less than, a number
##      type => child type, default all
sub filter_grandchildren{
	my $self = shift;
        my %opt=@_;

        if($self->{"children"}){
		my ($num, $flag);
		foreach my $child (@{ $self->{"children"} }){
                	#$num += grep { $opt{"type"} ? $_->{"type"} eq $opt{"type"} : $_ } @{ $child->{"children"} };
	                foreach my $grandchild (@{ $child->{"children"} }){
        	        	next if $opt{"type"} && $grandchild->{"type"} ne $opt{"type"};
				$num++;
        	                $flag ||= $self->filter_feature(format => $opt{"format"}, 
							hasAttr => $opt{"hasAttr"}, 
							attrs => $opt{"attrs"}) if $opt{"hasAttr"} || $opt{"attrs"};
        	        }
		}
               	return if $opt{"gt"} && $num <= $opt{"gt"};
                return if $opt{"eq"} && $num != $opt{"eq"};
                return if $opt{"lt"} && $num >= $opt{"lt"};

		#print $opt{"feature"}->{"gene_id"}."\t".$flag."\n";
                return $flag;

        }else{
		return 1 if $opt{"lt"} && !$opt{"eq"} && !$opt{"gt"};
        }

}

## description: return all children of a feature
## paramter:
##      self => a feature object
##      other parameter as filter_feature
sub children{
        my $self=shift;

        if(@_){
                return grep { $_->filter_feature(@_) } @{$self->{"children"}};
        }else{
                return $self->{"children"} ? @{$self->{"children"}} : ();
        }
}

## description: return all children of a feature
## paramter:
##      self => a feature object
##      result => an array of filtered descendant
##      other parameter as filter_feature
sub descendant{
        my $self=shift;
        my %opt=@_;

        @{$opt{"result"}} =() unless $opt{"result"};
        if($self->{"children"}){
                foreach my $child ( @{$self->{"children"}}){
                        push @{$opt{"result"}},$child if $child->filter_feature(%opt);
                        $child->descendant(%opt);
                }
        }
        return @{$opt{"result"}};
}

## description: query a gene
## paramter:
##      gene_id => gene_id
##      gene_name => gene_name
## note: if both gene_id and gene_name are specified,
##	gene_name will be ignored
sub query_gene{
	my $self=shift;
	my %opt=@_;

	my $result;
	if($opt{"gene_id"}){
        	while( my $gene=$self->next_gene() ){
        	        if($gene->{"gene_id"} eq $opt{"gene_id"}){
				$result= $gene;
                                last;
			}
        	}
	}elsif($opt{"gene_name"}){
                while( my $gene=$self->next_gene() ){
                        if($gene->{"gene_name"} eq $opt{"gene_name"}){
                                $result= $gene;
                                last;
                        }
                }
	}else{
		die "[ERROR] Neither gene_id nor gene_name is offered!\n";
	}

	seek($self->{"fh"}, 0, 0); #set pointer at the begin of file
        return $result;
}

## description: query a transcript
## paramter:
##      transcript_id => transcript_id
##      transcript_name => transcript_name
## note: if both transcript_id and transcript_name are specified,
##      transcript_name will be ignored
sub query_transcript{
	my $self = shift;
        my %opt=@_;

	my $result;
	if($opt{"transcript_id"}){
        	while( my $gene=$self->next_gene() ){
			foreach my $transcript (@{$gene->{"children"}}){
				if($transcript->{"transcript_id"} eq $opt{"transcript_id"}){
                			$result= $transcript;
					last;
				}
			}
        	}

	}elsif($opt{"transcript_name"}){
		while( my $gene=$self->next_gene() ){
                        foreach my $transcript (@{$gene->{"children"}}){
                                if($transcript->{"attrs"}{"transcript_name"} eq $opt{"transcript_name"}){
					$result= $transcript;
                                        last;
                                }
                        }
                }

	}else{
		die "[ERROR] Neither transcript_id nor transcript_name is offered!\n";
	}

	seek($self->{"fh"}, 0, 0); #set pointer at the begin of file
	return $result;
}

## description: translate a gff group to gtf
## parameter:


## description: calculate bases of a feature covering by exon
## paramter:
##	feature => a feature object
##	base => a hash with keys are exon-covered bases
sub calculate_exon_cov{
	my $feature=shift;
	my %opt=@_;
	#my %feature=%{ $opt{"feature"} };

	$opt{"base"} ||={};
	foreach my $child ( @{ $feature->{"children"} } ){
		map { $opt{"base"}{$_}=1 } ($child->{"start"}..$child->{"end"}) if $child->{"type"} eq "exon";
		if($child->{"children"} ){
			calculate_exon_cov($child, base => $opt{"base"});
		}
	}

	return scalar(keys %{$opt{"base"}});
}

1;
