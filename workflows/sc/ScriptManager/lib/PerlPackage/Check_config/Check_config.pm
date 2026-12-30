package PerlPackage::Check_config::Check_config;

use strict;
use warnings;
use Exporter;
use IniHash;
use PerlPackage::Command_or_log::Command_or_log;
use Data::Dumper;

our @ISA = qw(Exporter);
our @EXPORT = qw(read_ini check_bam check_fastq check_fastq_and_bam check_group check_contrast check_group_and_contrast check_input check_db_cfg);
our @EXPORT_OK = qw(read_ini check_bam check_fastq check_fastq_and_bam check_group check_contrast check_input check_db_cfg);
our $VERSION = 1.00;

sub optparse{
        my %opt;
        while(@_ >0){
		my $key=shift; 
		my $value=shift;
                $opt{$key}= $value;
        }
        return \%opt;
}

sub scalar2array{
	my @array;
        if(ref($_[0]) eq "ARRAY"){
                @array=@{$_[0]};
        }else{
                push @array,$_[0];
        }
	return @array;
}

sub read_ini{
	return ReadINI($_[0], {allowmultiple=>1,case=>"sensitive"}) or ERROR("Please check if $_[0] is written right!");
}

#opt:
#items:a scalar or array ref to bam items which are 'sample:bam' strings
sub check_bam{
	my (@samples,%bam);
	my @bam_items=scalar2array($_[0]);

        map { my($sample,$bam)=split /:/;
                ERROR("$bam{$sample} repeat!") if $bam{$sample};
                push @samples,$sample;
                $bam{$sample}=$bam;
        } @bam_items;
        my @inexist = grep { !-f $bam{$_} } @samples;
        ERROR("bam file for ".join(" ",@inexist)." don't exist!") if @inexist >0;
	return (\%bam,\@samples);
}

#opt:
#items:a scalar or array ref to fastq items which are 'sample:R1.fastq,R2.fastq' strings
#samples:if check bam first,then an array of samples will be passed
#bam:if check bam first, then a hash whose key is sample and value is bam file will be passed
sub check_fastq{
	my %opt=%{optparse(@_)};

	my @samples=@{$opt{"samples"}};
	my @items=scalar2array($opt{"items"});

        my (%fastq,@inexist,@same_R1_R2);
        foreach my $item (@items){
                my($sample,$fastq)=split /:/,$item;
                next if $opt{"bam"}->{$sample};
		next if $opt{"fastq"}->{$sample};
                push @samples,$sample;
                my($R1,$R2)=split /,/,$fastq;
                push @inexist,$sample unless (-f $R1 && -f $R2);
                push @same_R1_R2,$sample if ($R1 eq $R2);
                $fastq{$sample}{"R1"}=$R1;
                $fastq{$sample}{"R2"}=$R2;
        }
        ERROR("fastq file of ".join(" ",@inexist)." don't exist!") if @inexist >0;
        ERROR("R1 and R2 fastq file of ".join(" ",@same_R1_R2)." are the same file!") if @same_R1_R2 > 0;
	return (\%fastq,\@samples);
}

#opt:
#bam_items:a scalar or array ref to bam items which are 'sample:bam' strings
#fastq_items:a scalar or array ref to fastq items which are 'sample:R1.fastq,R2.fastq' strings
sub check_fastq_and_bam{
	my %opt=%{optparse(@_)};

	ERROR("None of raw fastq or fastq or bam file is given!") if !$opt{'bam_items'} and !$opt{'fastq_items'} and !$opt{'rawfastq_items'};
	my (@samples,%bam,%fastq,%raw_fastq);
        if($opt{'bam_items'}){
                my @return = &check_bam($opt{'bam_items'});
		%bam=%{$return[0]};
		@samples=@{$return[1]};
        }
	if($opt{'fastq_items'}){
                my @return = &check_fastq("items"=>$opt{'fastq_items'},"bam"=>\%bam,"samples"=>\@samples);
		%fastq=%{$return[0]};
		@samples=@{$return[1]};
        }
	if($opt{'rawfastq_items'}){
		my @return = &check_fastq("items"=>$opt{'rawfastq_items'},"bam"=>\%bam,"fastq"=>\%fastq,"samples"=>\@samples);
                %raw_fastq=%{$return[0]};
                @samples=@{$return[1]};
	}
	return(\@samples,\%bam,\%fastq,\%raw_fastq);
}

#opt:
#items:a scalar or array ref to group items which are 'group1:sampleA,sampleB' strings
#samples:an array of samples
sub check_group{
	my %opt=%{optparse(@_)};

	my @samples=@{$opt{"samples"}};
        my @items=scalar2array($opt{"items"});

	my (%group,%exists);
        foreach my $item (@items){
                my ($group,$members)=split /:/,$item;
                my @members=split /,/,$members;
		$group{$group}=\@members;
                map {$exists{$_}=1} @members;
        }
        WARN(join(" ",grep { !$exists{$_} } @samples)." don't have group info!")
                if (keys %exists) != @samples;

	return \%group;
}

#opt:
#items:a scalar or array ref to contrast items which are 'control,case' strings
#samples:an array of samples
#group:a hash ref to group info,which keys are group name and values are arrays of sample name
sub check_contrast{
        my %opt=%{optparse(@_)};

        my @samples=@{$opt{"samples"}};
        my @items=scalar2array($opt{"items"});
	my %group=%{$opt{"group"}};

        my (@wrong,%contrast);
	foreach my $item (@items){
        	my @c=split /,/,$item;
		if(!$group{$c[0]}){
			push @wrong,$c[0];
			next;
		}
		if(!$group{$c[1]}){
                        push @wrong,$c[0];
                        next;
                }
		$contrast{$c[0]."\t".$c[1]}=1;
	}
       	ERROR(join(" ",@wrong)." don't exist in group info!") if @wrong >0;

	return \%contrast;
}

#opt:
#group_items:a scalar or array ref to group items which are 'group1:sampleA,sampleB' strings
#contrast_items:a scalar or array ref to contrast items which are 'control,case' strings
#samples:an array of samples
#group_dir:a dir to write group.txt and contrast.txt
sub check_group_and_contrast{
	my %opt=%{optparse(@_)};
	
	my %group=%{check_group(items=>$opt{"group_items"},samples=>$opt{"samples"})};
	ERROR("Less than 2 groups! Please check your config.") if (keys %group) <2;

	`mkdir -p $opt{'group_dir'}` unless -d $opt{'group_dir'};
	open GROUP,">$opt{'group_dir'}/group.txt";
	foreach my $group (keys %group){
		map {print GROUP "$group\t$_\n" } @{$group{$group}};
	}
	close GROUP;

	if($opt{"contrast_items"}){
		my %contrast=%{check_contrast(items=>$opt{"contrast_items"},samples=>$opt{"samples"},group=>\%group)};
		open CON,">$opt{'group_dir'}/contrast.txt";
        	map { print CON "$_\n" } keys %contrast;
        	close CON;
	}
}

#for CHIP and RIP 
#opt:
#items:a scalar or array ref to input items which are 'case,input' strings
#samples:an array of samples
sub check_input{
	my %opt=%{optparse(@_)};

	my @items=scalar2array($opt{"items"});
	my @samples=@{$opt{"samples"}};
	my %samples = map{$_ => 1} @samples;
	my %input;
	map { my ($case,$input)=split /,/; $input{$case}=$input } @items;
	my @wrong=grep {!$samples{$_} } (keys %input,values %input);
	ERROR("@wrong are not sample names!") if @wrong;
	my %a=map { $_=>1 } (values %input);
	my @cases=grep {!$a{$_} } @samples;

	return(\%input,\@cases);
}

#opt:
#db_cfg_dir:directory storing db_cfg
#db_cfg_file:db_cfg_file
#required_item:an array ref to required database config item
#check_index: an boolen scalar to decide if check index of DNA file,default TRUE
#db_cfg_ini:db_cfg items in config.ini, will substitute the items from db_cfg_file
sub check_db_cfg{
	my %opt=%{optparse(@_)};

	my %db_cfg;
	INFO("Checking $opt{'db_cfg_file'} database config.");
	ERROR("Cannot find $opt{'db_cfg_file'} or $opt{'db_cfg_dir'}/$opt{'db_cfg_file'} or database section in config.ini!\nPlease check if your database config file name is right or create a config file under $opt{'db_cfg_dir'} by yourself!") if ! -f $opt{'db_cfg_file'} && ! -f "$opt{'db_cfg_dir'}/$opt{'db_cfg_file'}" && (keys %{$opt{"db_cfg_ini"}}) ==0;

	if(-f $opt{'db_cfg_file'}){
		%db_cfg=%{ read_ini ($opt{'db_cfg_file'}) };
	}elsif(!-f $opt{'db_cfg_file'} && -f "$opt{'db_cfg_dir'}/$opt{'db_cfg_file'}"){
		%db_cfg=%{ read_ini ("$opt{'db_cfg_dir'}/$opt{'db_cfg_file'}")};
	}
	%db_cfg=%{$db_cfg{""}};
	
	if((keys %{$opt{"db_cfg_ini"}})> 0){
		map { $db_cfg{$_}=$opt{"db_cfg_ini"}{$_} } keys %{$opt{"db_cfg_ini"}};
	}

	my @absent= grep { !$db_cfg{$_} or ! -f $db_cfg{$_}} @{$opt{"required_item"}};
	ERROR("Can't find ".join(" ",@absent)." file in $opt{'db_cfg_file'}!") if @absent;

	$opt{"check_index"} ||=1;
	if($opt{"check_index"}){
		($db_cfg{"index"},$db_cfg{"index_type"})=&check_index(DNA=>$db_cfg{"DNA"});
	}
	INFO("Check $opt{'db_cfg_file'} database config done.\n\n");

	return \%db_cfg;
}

sub check_index{
	my %opt=%{optparse(@_)};

	my $type="normal";
	my $index=$opt{"DNA"};
        $index=~s/\.fa$//;
        ERROR("Can't find bowtie2 index of $opt{'DNA'}!") if(!-f $index.".1.bt2" and !-f $index.".1.bt2l");
        $type="large" if( -f $index.".1.bt2l");
	return ($index,$type);
}

1;
