#!/usr/bin/perl
use strict;
use warnings;
use SVG;
use Getopt::Long;
use Math::Trig;

my %opts;
GetOptions (\%opts,"infile=s","prefix=s","circle_r=i","ellipse_la=i","ellipse_ma=i","opacity=f","font_size=i");

my $usage = <<"USAGE";
	Program : $0
	Discription: Draw venn for a large number of samples
	Usage:perl $0 [options]
		-infile     <file>	file.list:
					name1\tname1.imp
					name2\tname2.imp
					name3\tname3.imp
					...
		-prefix     <string>	The prefix of output file, dafult Sample
		-circle_r   <num>	The radius of center circle, circle_r <50, dafult 20
		-ellipse_la <num>	The long axis of the ellipse, dafult 360
		-ellipse_ma <num>	The minor axis of the ellipse, dafult 80
		-opacity    <num>	The opacity of the ellipse's color,0=<opacity=<1,  dafult 0.5
		-font_size  <num>	The labels' font fize, dafult 21
	Example: perl $0 -infile file.list -prefix LEI -opacity 0.8
USAGE

die $usage if ( ! $opts{infile});
$opts{prefix} ||= "Sample";
$opts{circle_r} ||= 20;
$opts{ellipse_la} ||= 360;
$opts{ellipse_ma} ||= 80;
$opts{opacity} ||= 0.5;
$opts{font_size} ||= 20;

open F,"<$opts{infile}" || die "don't open infile:$opts{infile}!\n";
my @labels;my %labels_numer;my %temp_sample;my %unique;
while(<F>){
	chomp;
	my @a = split /\t/,$_;
	push(@labels,$a[0]);
	my $num=0;my $sample_uniq_num=0;
	open IN,"<$a[1]" || die "don't open file:$a[1]!\n";
	while(<IN>){
		chomp;
		$num++;
		push(@{$temp_sample{$_}},$a[0]);
		$sample_uniq_num++ if(/$a[0]\.sam\_/);
	}
	$labels_numer{$a[0]}="(".$num.")";
	$unique{$a[0]}=$sample_uniq_num;
	close IN;
}
close F;

my $allsample_commonnumber=0;my $n = scalar(@labels);
foreach my $k(sort{$a cmp $b} keys %temp_sample){
	$allsample_commonnumber++ if(@{$temp_sample{$k}}==$n);
}

my $svg = SVG->new(width=>$opts{ellipse_la}*2+500, height=>$opts{ellipse_la}*2+500);
my $x0 = $opts{ellipse_la}+250; my $y0 = $opts{ellipse_la}+250;
my $rx = $opts{ellipse_la}/2; my $ry = $opts{ellipse_ma}/2;

for(my $i=0;$i<$n;$i++){
	my ($cx,$cy,$angle,$text_x,$text_y);
	my $offset=35;my $sample_length = length($labels[$i]);
	if(360*$i/$n>=0 && 360*$i/$n<90){
		$cx = $x0+($rx-$opts{circle_r})*sin(6.28*$i/$n);
		$cy = $y0-($rx-$opts{circle_r})*cos(6.28*$i/$n);
		$angle = 360*$i/$n-90;
		$svg->ellipse(cx => $cx, cy => $cy, rx => $rx, ry => $ry, transform => "rotate($angle $cx $cy)", style=>{stroke=>'black','stroke-width',1.5,fill=>"#FF69B4",'fill-opacity'=> "$opts{opacity}"});
		$text_x = $x0+($opts{ellipse_la}-3*$opts{circle_r})*sin(6.28*$i/$n);
		$text_y = $y0-($opts{ellipse_la}-3*$opts{circle_r})*cos(6.28*$i/$n);
		$offset=35*$sample_length/9 if((90-360*$i/$n)<=20);
		$svg->text(x => $text_x, y => $text_y, 'font-size'=>$opts{font_size}, 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', $unique{$labels[$i]});
		$svg->text(x => $x0+($opts{ellipse_la}+$offset)*sin(6.28*$i/$n), y => $y0-($opts{ellipse_la}+$offset)*cos(6.28*$i/$n), 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels[$i]");
		$svg->text(x => $x0+($opts{ellipse_la}+$offset)*sin(6.28*$i/$n), y => $y0-($opts{ellipse_la}+$offset)*cos(6.28*$i/$n)+20, 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels_numer{$labels[$i]}");
	}elsif(360*$i/$n>=90 && 360*$i/$n<180){
		$cx = $x0+($rx-$opts{circle_r})*sin(3.14-6.28*$i/$n);
		$cy = $y0+($rx-$opts{circle_r})*cos(3.14-6.28*$i/$n);
		$angle = 90-(180-360*$i/$n);
		$svg->ellipse(cx => $cx, cy => $cy, rx => $rx, ry => $ry, transform => "rotate($angle $cx $cy)", style=>{stroke=>'black','stroke-width',1.5,fill=>"#BA55D3",'fill-opacity'=> "$opts{opacity}"});
		$text_x = $x0+($opts{ellipse_la}-3*$opts{circle_r})*sin(3.14-6.28*$i/$n);
		$text_y = $y0+($opts{ellipse_la}-3*$opts{circle_r})*cos(3.14-6.28*$i/$n);
		$offset=35*$sample_length/9 if((360*$i/$n-90)<=20);
		$svg->text(x => $text_x, y => $text_y, 'font-size'=>$opts{font_size}, 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', $unique{$labels[$i]});
		$svg->text(x => $x0+($opts{ellipse_la}+$offset)*sin(3.14-6.28*$i/$n), y => $y0+($opts{ellipse_la}+$offset)*cos(3.14-6.28*$i/$n), 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels[$i]");
		$svg->text(x => $x0+($opts{ellipse_la}+$offset)*sin(3.14-6.28*$i/$n), y => $y0+($opts{ellipse_la}+$offset)*cos(3.14-6.28*$i/$n)+20, 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels_numer{$labels[$i]}");
	}elsif(360*$i/$n>=180 && 360*$i/$n<270){
		$cx = $x0-($rx-$opts{circle_r})*sin(6.28*$i/$n-3.14);
		$cy = $y0+($rx-$opts{circle_r})*cos(6.28*$i/$n-3.14);
		$angle = 360*$i/$n-180-90;
		$svg->ellipse(cx => $cx, cy => $cy, rx => $rx, ry => $ry, transform => "rotate($angle $cx $cy)", style=>{stroke=>'black','stroke-width',1.5,fill=>"#FFB6C1",'fill-opacity'=> "$opts{opacity}"});
		$text_x = $x0-($opts{ellipse_la}-3*$opts{circle_r})*sin(6.28*$i/$n-3.14);
		$text_y = $y0+($opts{ellipse_la}-3*$opts{circle_r})*cos(6.28*$i/$n-3.14);
		$offset=35*$sample_length/9 if((270-360*$i/$n)<=20);
		$svg->text(x => $text_x, y => $text_y, 'font-size'=>$opts{font_size}, 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', $unique{$labels[$i]});
		$svg->text(x => $x0-($opts{ellipse_la}+$offset)*sin(6.28*$i/$n-3.14), y => $y0+($opts{ellipse_la}+$offset)*cos(6.28*$i/$n-3.14), 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels[$i]");
		$svg->text(x => $x0-($opts{ellipse_la}+$offset)*sin(6.28*$i/$n-3.14), y => $y0+($opts{ellipse_la}+$offset)*cos(6.28*$i/$n-3.14)+20, 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels_numer{$labels[$i]}");
	}elsif(360*$i/$n>=270 && 360*$i/$n<360){
		$cx = $x0-($rx-$opts{circle_r})*sin(6.28-6.28*$i/$n);
		$cy = $y0-($rx-$opts{circle_r})*cos(6.28-6.28*$i/$n);
		$angle = 90-(360-360*$i/$n);
		$svg->ellipse(cx => $cx, cy => $cy, rx => $rx, ry => $ry, transform => "rotate($angle $cx $cy)", style=>{stroke=>'black','stroke-width',1.5,fill=>"#EE82EE",'fill-opacity'=> "$opts{opacity}"});
		$text_x = $x0-($opts{ellipse_la}-3*$opts{circle_r})*sin(6.28-6.28*$i/$n);
		$text_y = $y0-($opts{ellipse_la}-3*$opts{circle_r})*cos(6.28-6.28*$i/$n);
		$offset=35*$sample_length/9 if((360*$i/$n-270)<=20);
		$svg->text(x => $text_x, y => $text_y, 'font-size'=>$opts{font_size}, 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', $unique{$labels[$i]});
		$svg->text(x => $x0-($opts{ellipse_la}+$offset)*sin(6.28-6.28*$i/$n), y => $y0-($opts{ellipse_la}+$offset)*cos(6.28-6.28*$i/$n), 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels[$i]");
		$svg->text(x => $x0-($opts{ellipse_la}+$offset)*sin(6.28-6.28*$i/$n), y => $y0-($opts{ellipse_la}+$offset)*cos(6.28-6.28*$i/$n)+20, 'font-size'=>"$opts{font_size}", 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.5, '-cdata', "$labels_numer{$labels[$i]}");
	}
}
$svg->circle(cx => $x0, cy => $y0, r => $opts{circle_r}, style=>{stroke=>'black','stroke-width',0.5,fill=>"red",'fill-opacity'=> 0.92});
$svg->text(x => $x0, y => $y0+($opts{font_size}-3)*6/15, 'font-size'=>$opts{font_size}-3, 'text-anchor'=>'middle', 'stroke', 'black', 'stroke-width',0.3, '-cdata', "$allsample_commonnumber");

my $out = $svg->xmlify;
open SVGFILE,">$opts{prefix}_venn.svg" || die $!;
print SVGFILE $out;
close SVGFILE;
`/usr/bin/convert $opts{prefix}_venn.svg $opts{prefix}_venn.png`;
