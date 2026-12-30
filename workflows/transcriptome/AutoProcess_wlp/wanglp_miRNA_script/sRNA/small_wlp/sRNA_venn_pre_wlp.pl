#!perl -w
use strict;

use FindBin qw($Bin $Script);
my $usage="\nUsage $0 <Directory of *.unique.fa> <config> <out_prefix>\n\n";
die $usage unless(@ARGV==3);

my $unique_dir=$ARGV[0];
my $config=$ARGV[1];
my $flag=$ARGV[2];



print ">>> Get file name of *_uniq.fa for each group at ".(localtime())."\n\n";

my %file;
open C,"$config";
while (<C>) {
	next unless(/\S/);
	next if(/^\#/);
	chomp;
	my @d=split(/\t/,$_);
	my $sample_name=$d[0];
	my $group_name=$d[2];
	$file{$group_name}{"$unique_dir/".$sample_name."_unique.fa"}=1;
}
close C;


my (%seq,$seq);
foreach my $group (sort(keys %file)) {
	print ">>> Get reads count for $group at ".(localtime())."\n";
	foreach my $file (keys %{$file{$group}}) {
		print ">>>             for $file at ".(localtime())."\n";
		open F, $file;
		while (<F>) {
			chomp;
			next unless(/\S/);
			my $count=$_;
			$count=~s/.*x//g;
			chomp(my $seq=<F>);
			next unless($seq=~/\S/);
			if(exists $seq{$seq}{$group}){
				$seq{$seq}{$group}+=$count;
			}else{
				$seq{$seq}{$group}=$count;
			}
			if(exists $seq{$seq}{"Total"}){
				$seq{$seq}{"Total"}+=$count;
			}else{
				$seq{$seq}{"Total"}=$count;
			}
		}
		close F;
	}
}

print ">>> print seq count for each group at ".(localtime())."\n\n";

my @group=sort(keys %file);


{
	open R,">$unique_dir/$flag.seq.count";
	print R "Seq\t".(join("\t",@group))."\n";
	foreach my $seq (keys %seq) {
		my $term=$seq;
		foreach my $group (@group) {
			my $count=qw(0);
			$count=$seq{$seq}{$group}||0;
			$term.="\t$count";
		}
		print R "$term\n";
	}
	close R;
}

print ">>> Get Rscript script for  venn plot at ".(localtime())."\n\n";


my $Rscript.=&Intersection_Count_Sum(\@group,$flag,\%seq);
open R,">$unique_dir/venn_plot.sh";
print R $Rscript;
close R;

print ">>> END at ".(localtime())."\n\n";

sub Intersection_Count_Sum {
	my @group=@{$_[0]};
	my $flag=$_[1];
	my %seq=%{$_[2]};


	my $samples=join(",",@group);
	my $Rscript;
	my %area;
	my %uniqarea;
	foreach my $seq (keys %seq) {
		
		my $group1=$group[0];
		my $group2=$group[1];

		# area 2
		my $count=$seq{$seq}{Total};

		if(exists $seq{$seq}{$group1}){
			$area{"Area1"}+=$count;
			$uniqarea{"UniqArea1"}+=1;
		}
		if(exists $seq{$seq}{$group2}){
			$area{"Area2"}+=$count;
			$uniqarea{"UniqArea2"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2})){
			$area{"Area12"}+=$count;
			$uniqarea{"UniqArea12"}+=1;
		}

		# area 3
		next if(@group==2);
		my $group3=$group[2];
		if(exists $seq{$seq}{$group3}){
			$area{"Area3"}+=$count;
			$uniqarea{"UniqArea3"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group3})){
			$area{"Area13"}+=$count;
			$uniqarea{"UniqArea13"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3})){
			$area{"Area23"}+=$count;
			$uniqarea{"UniqArea23"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3})){
			$area{"Area123"}+=$count;
			$uniqarea{"UniqArea123"}+=1;
		}

		# area 4
		next if(@group==3);
		my $group4=$group[3];
		if(exists $seq{$seq}{$group4}){
			$area{"Area4"}+=$count;
			$uniqarea{"UniqArea4"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group4})){
			$area{"Area14"}+=$count;
			$uniqarea{"UniqArea14"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group4})){
			$area{"Area24"}+=$count;
			$uniqarea{"UniqArea24"}+=1;
		}
		if((exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4})){
			$area{"Area34"}+=$count;
			$uniqarea{"UniqArea34"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group4})){
			$area{"Area124"}+=$count;
			$uniqarea{"UniqArea124"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4})){
			$area{"Area134"}+=$count;
			$uniqarea{"UniqArea134"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4})){
			$area{"Area234"}+=$count;
			$uniqarea{"UniqArea234"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4})){
			$area{"Area1234"}+=$count;
			$uniqarea{"UniqArea1234"}+=1;
		}

		# area 5
		next if(@group==4);
		my $group5=$group[4];
		if(exists $seq{$seq}{$group5}){
			$area{"Area5"}+=$count;
			$uniqarea{"UniqArea5"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group5})){
			$area{"Area15"}+=$count;
			$uniqarea{"UniqArea15"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group5})){
			$area{"Area25"}+=$count;
			$uniqarea{"UniqArea25"}+=1;
		}
		if((exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group5})){
			$area{"Area35"}+=$count;
			$uniqarea{"UniqArea35"}+=1;
		}
		if((exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area45"}+=$count;
			$uniqarea{"UniqArea45"}+=1;
		}

		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group5})){
			$area{"Area125"}+=$count;
			$uniqarea{"UniqArea125"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group5})){
			$area{"Area135"}+=$count;
			$uniqarea{"UniqArea135"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area145"}+=$count;
			$uniqarea{"UniqArea145"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group5})){
			$area{"Area235"}+=$count;
			$uniqarea{"UniqArea235"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area245"}+=$count;
			$uniqarea{"UniqArea245"}+=1;
		}
		if((exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area345"}+=$count;
			$uniqarea{"UniqArea345"}+=1;
		}


		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group5})){
			$area{"Area1235"}+=$count;
			$uniqarea{"UniqArea1235"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area1245"}+=$count;
			$uniqarea{"UniqArea1245"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area1345"}+=$count;
			$uniqarea{"UniqArea1345"}+=1;
		}
		if((exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area2345"}+=$count;
			$uniqarea{"UniqArea2345"}+=1;
		}
		if((exists $seq{$seq}{$group1}) and (exists $seq{$seq}{$group2}) and (exists $seq{$seq}{$group3}) and (exists $seq{$seq}{$group4}) and (exists $seq{$seq}{$group5})){
			$area{"Area12345"}+=$count;
			$uniqarea{"UniqArea12345"}+=1;
		}

	}
	
	{
		$area{'Area1'}=$area{'Area1'}||0;
		$area{'Area1'}=$area{'Area1'}||=0;
		$area{'Area2'}=$area{'Area2'}||0;
		$area{'Area3'}=$area{'Area3'}||0;
		$area{'Area4'}=$area{'Area4'}||0;
		$area{'Area5'}=$area{'Area5'}||0;

		$area{'Area12'}=$area{'Area12'}||0;
		$area{'Area13'}=$area{'Area13'}||0;
		$area{'Area14'}=$area{'Area14'}||0;
		$area{'Area15'}=$area{'Area15'}||0;
		$area{'Area23'}=$area{'Area23'}||0;
		$area{'Area24'}=$area{'Area24'}||0;
		$area{'Area25'}=$area{'Area25'}||0;
		$area{'Area34'}=$area{'Area34'}||0;
		$area{'Area35'}=$area{'Area35'}||0;
		$area{'Area45'}=$area{'Area45'}||0;

		$area{'Area123'}=$area{'Area123'}||0;
		$area{'Area124'}=$area{'Area124'}||0;
		$area{'Area125'}=$area{'Area125'}||0;
		$area{'Area134'}=$area{'Area134'}||0;
		$area{'Area135'}=$area{'Area135'}||0;
		$area{'Area145'}=$area{'Area145'}||0;
		$area{'Area234'}=$area{'Area234'}||0;
		$area{'Area235'}=$area{'Area235'}||0;
		$area{'Area245'}=$area{'Area245'}||0;
		$area{'Area345'}=$area{'Area345'}||0;

		$area{'Area1234'}=$area{'Area1234'}||0;
		$area{'Area1235'}=$area{'Area1235'}||0;
		$area{'Area1245'}=$area{'Area1245'}||0;
		$area{'Area1345'}=$area{'Area1345'}||0;
		$area{'Area2345'}=$area{'Area2345'}||0;

		$area{'Area12345'}=$area{'Area12345'}||0;
	}
	
	{
		$uniqarea{'UniqArea1'}=$uniqarea{'UniqArea1'}||0;
		$uniqarea{'UniqArea1'}=$uniqarea{'UniqArea1'}||0;
		$uniqarea{'UniqArea2'}=$uniqarea{'UniqArea2'}||0;
		$uniqarea{'UniqArea3'}=$uniqarea{'UniqArea3'}||0;
		$uniqarea{'UniqArea4'}=$uniqarea{'UniqArea4'}||0;
		$uniqarea{'UniqArea5'}=$uniqarea{'UniqArea5'}||0;

		$uniqarea{'UniqArea12'}=$uniqarea{'UniqArea12'}||0;
		$uniqarea{'UniqArea13'}=$uniqarea{'UniqArea13'}||0;
		$uniqarea{'UniqArea14'}=$uniqarea{'UniqArea14'}||0;
		$uniqarea{'UniqArea15'}=$uniqarea{'UniqArea15'}||0;
		$uniqarea{'UniqArea23'}=$uniqarea{'UniqArea23'}||0;
		$uniqarea{'UniqArea24'}=$uniqarea{'UniqArea24'}||0;
		$uniqarea{'UniqArea25'}=$uniqarea{'UniqArea25'}||0;
		$uniqarea{'UniqArea34'}=$uniqarea{'UniqArea34'}||0;
		$uniqarea{'UniqArea35'}=$uniqarea{'UniqArea35'}||0;
		$uniqarea{'UniqArea45'}=$uniqarea{'UniqArea45'}||0;

		$uniqarea{'UniqArea123'}=$uniqarea{'UniqArea123'}||0;
		$uniqarea{'UniqArea124'}=$uniqarea{'UniqArea124'}||0;
		$uniqarea{'UniqArea125'}=$uniqarea{'UniqArea125'}||0;
		$uniqarea{'UniqArea134'}=$uniqarea{'UniqArea134'}||0;
		$uniqarea{'UniqArea135'}=$uniqarea{'UniqArea135'}||0;
		$uniqarea{'UniqArea145'}=$uniqarea{'UniqArea145'}||0;
		$uniqarea{'UniqArea234'}=$uniqarea{'UniqArea234'}||0;
		$uniqarea{'UniqArea235'}=$uniqarea{'UniqArea235'}||0;
		$uniqarea{'UniqArea245'}=$uniqarea{'UniqArea245'}||0;
		$uniqarea{'UniqArea345'}=$uniqarea{'UniqArea345'}||0;

		$uniqarea{'UniqArea1234'}=$uniqarea{'UniqArea1234'}||0;
		$uniqarea{'UniqArea1235'}=$uniqarea{'UniqArea1235'}||0;
		$uniqarea{'UniqArea1245'}=$uniqarea{'UniqArea1245'}||0;
		$uniqarea{'UniqArea1345'}=$uniqarea{'UniqArea1345'}||0;
		$uniqarea{'UniqArea2345'}=$uniqarea{'UniqArea2345'}||0;

		$uniqarea{'UniqArea12345'}=$uniqarea{'UniqArea12345'}||0;
	}

	if(@group==2){
		$Rscript="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_total samples=$samples area=$area{'Area1'},$area{'Area2'},$area{'Area12'}\n";
		$Rscript.="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_uniq samples=$samples area=$uniqarea{'UniqArea1'},$uniqarea{'UniqArea2'},$uniqarea{'UniqArea12'}\n";
	}elsif(@group==3){
		$Rscript="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_total samples=$samples area=$area{'Area1'},$area{'Area2'},$area{'Area3'},$area{'Area12'},$area{'Area13'},$area{'Area23'},$area{'Area123'}\n";
		$Rscript.="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_uniq samples=$samples area=$uniqarea{'UniqArea1'},$uniqarea{'UniqArea2'},$uniqarea{'UniqArea3'},$uniqarea{'UniqArea12'},$uniqarea{'UniqArea13'},$uniqarea{'UniqArea23'},$uniqarea{'UniqArea123'}\n";
	}elsif(@group==4){
		$Rscript="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_total samples=$samples area=$area{'Area1'},$area{'Area2'},$area{'Area3'},$area{'Area4'},$area{'Area12'},$area{'Area13'},$area{'Area14'},$area{'Area23'},$area{'Area24'},$area{'Area34'},$area{'Area123'},$area{'Area124'},$area{'Area134'},$area{'Area234'},$area{'Area1234'}\n";
		$Rscript.="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_uniq samples=$samples area=$uniqarea{'UniqArea1'},$uniqarea{'UniqArea2'},$uniqarea{'UniqArea3'},$uniqarea{'UniqArea4'},$uniqarea{'UniqArea12'},$uniqarea{'UniqArea13'},$uniqarea{'UniqArea14'},$uniqarea{'UniqArea23'},$uniqarea{'UniqArea24'},$uniqarea{'UniqArea34'},$uniqarea{'UniqArea123'},$uniqarea{'UniqArea124'},$uniqarea{'UniqArea134'},$uniqarea{'UniqArea234'},$uniqarea{'UniqArea1234'}\n";
	}elsif(@group==5){
		$Rscript="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_total samples=$samples area=$area{'Area1'},$area{'Area2'},$area{'Area3'},$area{'Area4'},$area{'Area5'},$area{'Area12'},$area{'Area13'},$area{'Area14'},$area{'Area15'},$area{'Area23'},$area{'Area24'},$area{'Area25'},$area{'Area34'},$area{'Area35'},$area{'Area45'},$area{'Area123'},$area{'Area124'},$area{'Area125'},$area{'Area134'},$area{'Area135'},$area{'Area145'},$area{'Area234'},$area{'Area235'},$area{'Area245'},$area{'Area345'},$area{'Area1234'},$area{'Area1235'},$area{'Area1245'},$area{'Area1345'},$area{'Area2345'},$area{'Area12345'}\n";
		$Rscript.="Rscript $Bin/sRNA_venn_plot_wlp.R flag=$unique_dir/$flag.venn_uniq samples=$samples area=$uniqarea{'UniqArea1'},$uniqarea{'UniqArea2'},$uniqarea{'UniqArea3'},$uniqarea{'UniqArea4'},$uniqarea{'UniqArea5'},$uniqarea{'UniqArea12'},$uniqarea{'UniqArea13'},$uniqarea{'UniqArea14'},$uniqarea{'UniqArea15'},$uniqarea{'UniqArea23'},$uniqarea{'UniqArea24'},$uniqarea{'UniqArea25'},$uniqarea{'UniqArea34'},$uniqarea{'UniqArea35'},$uniqarea{'UniqArea45'},$uniqarea{'UniqArea123'},$uniqarea{'UniqArea124'},$uniqarea{'UniqArea125'},$uniqarea{'UniqArea134'},$uniqarea{'UniqArea135'},$uniqarea{'UniqArea145'},$uniqarea{'UniqArea234'},$uniqarea{'UniqArea235'},$uniqarea{'UniqArea245'},$uniqarea{'UniqArea345'},$uniqarea{'UniqArea1234'},$uniqarea{'UniqArea1235'},$uniqarea{'UniqArea1245'},$uniqarea{'UniqArea1345'},$uniqarea{'UniqArea2345'},$uniqarea{'UniqArea12345'}\n";
	}
	return($Rscript);
}
