#!/usr/bin/perl 

use Getopt::Long;

my ($pesoap,$sesoap,$gesoap,$fesoap,$out_file,$i,@site,@cds,%name_seq,$star,$stop,$seqname,$seqvalue);
GetOptions(
  "i1|in-file1=s"  =>\$pesoap,
  "i2|in-file2=s"   =>\$sesoap,
  "o|out-file=s"       =>\$out_file
  );
open INM, $pesoap or die "ERROR: open $pesoap: $!";
open INN, $sesoap or die "ERROR: open $sesoap: $!";
open OUTM, ">$out_file" or die "ERROR: open $out_file: $!";
while ($input=<INM>){
if ($input=~/^>/){
$input=~s/>//;
@a=split(/\s+/,$input);
$hash{$a[0]}++;
$hash{$a[2]}++;
}
}
while ($input=<INN>){
chomp $input;
if ($input eq ""){
print OUTM"\n";
}
@a=split(/=/,$input);
if (exists $hash{$a[-1]}){
print OUTM"$input\n";
}


}

