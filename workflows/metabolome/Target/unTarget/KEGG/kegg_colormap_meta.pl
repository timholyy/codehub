#!/usr/bin/perl -w
use strict;
use LWP::Simple;
use File::Basename qw(basename dirname);
use IPC::System::Simple qw(system);
my $systemcheck;
#直接输入这些文件即可得到上下调文件
#输入文件1：上调list； 输入文件2：下调list； 输入文件3：query.cpd；输入文件4：输入/输出路径（路径下必须要有map2query.txt文件）
#META_up.txt META_down.txt query.cpd .\
my $up_list = shift @ARGV;
my $down_list = shift @ARGV;
my $allko = shift @ARGV;
my $path = shift @ARGV;

my %proid2ko;

open my $fh_allko, $allko or die "Cannot open $allko\n";
while (<$fh_allko>) {
	chomp;
	my @array = split /\t/, $_;
	if ($array[1]) {
		$proid2ko{$array[0]} = $array[1];
	}
}
close $fh_allko;

my @up_ko;
my @up_proid;

open my $fh_up, $up_list or die "Cannot open $up_list\n";
while (<$fh_up>) {
	chomp;
	push @up_proid, $_;

	if ($proid2ko{$_}) {
		push @up_ko, $proid2ko{$_};
	}
}
close $fh_up;

my @down_ko;
my @down_proid;

open my $fh_down, $down_list or die "Cannot open $down_list\n";
while (<$fh_down>) {
	chomp;
	push @down_proid, $_;

	if ($proid2ko{$_}) {
		push @down_ko, $proid2ko{$_};
	}
}
close $fh_down;

my @all_ko = (@up_ko, @down_ko);

my %count;
my @repeat = grep {++$count{$_} > 1} @all_ko;
my @repeat_ko;
foreach  my $o(@repeat) {
	if (grep {$o eq $_}@up_ko) {
		if (grep {$o eq $_}@down_ko) {
			push @repeat_ko, $o;
		}
	}
}

open my $fh_out, ">${path}kegg_color_list.txt" or die "Cannot write to kegg_color_list.txt\n";
print $fh_out "Protein ID\tKO\tup/down\tcolour\n";

open $fh_allko, $allko or die "Cannot open $allko\n";
while (<$fh_allko>) {
	chomp;
	my @array = split /\t/, $_;
	if ($array[1]) {
		if (grep {$array[1] eq $_} @repeat_ko) {
			if (grep {$array[0] eq $_} @up_proid) {
				print $fh_out "$array[0]\t$array[1]\tup\tyellow\n";
			}elsif (grep{$array[0] eq $_}@down_proid) {
				print $fh_out "$array[0]\t$array[1]\tdown\tyellow\n";
			}
		}elsif (grep {$array[1] eq $_} @up_ko) {
			print $fh_out "$array[0]\t$array[1]\tup\tred\n";
		}elsif (grep {$array[1] eq $_} @down_ko) {
			print $fh_out "$array[0]\t$array[1]\tdown\tgreen\n";
		}
	}else{
		print $fh_out "$array[0]\n";
	}
}
close $fh_allko;
mkdir ($path."map");

my $mapfolder_path = $path."map\\";


open my $fh, "${path}map2query.txt" or die "Cannot open map2query\n";
readline $fh;
while (<$fh>) {
	chomp;
	my @array = split /\t/, $_;

	my $pathwayid = $array[2];

	$array[7] =~ /map\d+\+(\S+)/;
	my @koids = split /\+/, $1;
	

	my $url = "http://www.kegg.jp/kegg-bin/show_pathway?$pathwayid";

	map{
		my $ko_id = $_;
		my $tmp;

		if (grep {$ko_id eq $_} @repeat_ko) {
			$tmp = "/$_%09yellow";
		}elsif (grep {$ko_id eq $_} @up_ko) {
			$tmp = "/$_%09red";
		}else{
			$tmp = "/$_%09green";
		}

		$url .= $tmp;

		
	}@koids;

	&get_kegg_map($url, $mapfolder_path);
}
close $fh;



####
sub get_kegg_map {
	my ($url, $map_path) = @_;
	#print $url;

	my $url_content = get($url) or warn "Cannot open URL $url";
	#print $url_content;
	if ($url_content =~ /<img src=\"(.*?)(map.*png)\"/g) {
		my $pic_url = "http://www.kegg.jp".$1.$2;
		getstore($pic_url,$map_path.$2) or warn "get picture failed!$url\n";
	}else{
		die "Cannot find the $1\n";
	}

	return;
}
