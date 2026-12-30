#!perl -w
# 投到集群给 -n 8 占内存比较大 

my ($raw_r1,$raw_r2,$prefix,$num)=@ARGV;
die "Usage:perl $0 R1 R2 library_name dup_seq_number\n" if(@ARGV!=4);

if( $raw_r1 =~ /.*gz$/){
	open(I1,"pigz -dc -p 8 $raw_r1|")||die $!;
}else{
	open(I1,$raw_r1)||die $!;
}

if( $raw_r2 =~ /.*gz$/){
	open(I2,"pigz -dc -p 8 $raw_r2|")||die $!;
}else{
	open(I2,$raw_r2)||die $!;
}

open(O1,"|pigz -c -p 8 >$prefix\_dup.R1.fastq.gz") || die $!;
open(O2,"|pigz -c -p 8 >$prefix\_dup.R2.fastq.gz") || die $!;

open(O3,"|pigz -c -p 8 >$prefix\_nodup.R1.fastq.gz") || die $!;
open(O4,"|pigz -c -p 8 >$prefix\_nodup.R2.fastq.gz") || die $!;

#my $n=0;
while(1){
	my $name1= <I1>;
	my $name2=<I2>;	
	last if(!defined($name1));
	if ($. <= $num){
		print O1 $name1;
		print O2 $name2;
	}
	else{
		print O3 $name1;
		print O4 $name2;
	}
}
close I1;
close I2;
close O1;
close O2;
close O3;
close O4;

