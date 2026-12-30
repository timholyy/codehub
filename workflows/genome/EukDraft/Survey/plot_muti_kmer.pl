#!/usr/bin/perl 

#===============================================================================

=head1 Name

kmer_result.pl

=head1 Description

=head1 Version

Author:   Xin Ying,xinying@novogene.cn; Kong Guanyi,kongguanyi@novogene.cn
Company:  NOVOGENE                                  
Version:  1.0                                  
Created:  09/13/2012 05:01:38 PM

=head1 Usage

  Parameters Options:
  -h|help                      description for this program
  -k|kmer    <int> [required]  set a kmer number
  -l|list    <str> [optional]  set a list containing 
  -n|name    <str> [optional]  set a species name, default is the *.xls prefix
  perl kmer_result.pl <-k kmer> <-l list> [-n species] 

=head1 Example


=cut
#===============================================================================

#use strict;
use warnings;
use Getopt::Long;
use Cwd 'abs_path';
use File::Basename;
use Math::CDF qw(ppois);

my ($help,$kmer,$list,$name,$xlim,$ylim);

GetOptions(
		"h|?|help"    =>\$help,
		"k|kmer=i"    =>\$kmer,
		"l|list=s"    =>\$list,
		"n|name:s"    =>\$name,
		"x|xlim:i"    =>\$xlim
		);

die `pod2text $0` if $help;
die `pod2text $0` unless $kmer;
print STDERR "Program begin at:\t".`date`."\n";

## input & output files and directories
$name ||= basename $list;
$name =~ s/\.lst|\.list//g if ($name ne "");
$xlim ||= 200;
$ylim ||= 2.50;
my @files;
open IN, "$list" or die $!;
while (<IN>){
	chomp;
	push (@files,$_);
}
#my $files = join ",", @files;
my $len = @files;
open R, "|R --vanilla --slave" or die $!;
my $R=<<END;
Files<-c("$files[0]","$files[1]","$files[2]","$files[3]","$files[4]","$files[5]","$files[6]") 
pdf("Multi-KmerDistr.pdf")
max_x=$xlim
max_y=$ylim
m <- matrix(c(1,1,2,1),2,2)
layout(m, widths=c(2,1),heights=c(1,2))
for (i in 1:$len){
		freq <- read.table(Files[i])
		plot(freq[,1],freq[,2],type='l',lwd=3,col=i,cex.lab=1.2,cex.main=1.5,
		xlim=c(0,max_x),ylim=c(0,max_y),
		main="Kmer=$kmer Depth-Frequence Distribution",ylab='Frequence(%)',xlab='Depth')
		par(new=T,ann=T)
}
layout(m, widths=c(2, 2),heights=c(4.5, 2))
for (i in 1:$len){
	    freq <- read.table(Files[i])
		plot(freq[,1],freq[,2],type='l',lwd=3,col=i,xlab="",ylab="",
		xlim=c(20,60),ylim=c(0.2,1.2),)
		par(new=T,ann=T)
}
legend("topright",lty=1,lwd=5,legend=c("A","B","C","D","E","F","G"),col=1:$len)
dev.off()
END
print R $R;
close R;

print STDERR "Program finally at:\t".`date`."\n";
