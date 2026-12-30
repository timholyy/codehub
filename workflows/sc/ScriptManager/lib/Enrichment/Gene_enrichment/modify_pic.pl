#!/usr/bin/perl -w
use strict;
use warnings;
use Getopt::Long;
use Data::Dumper;
use FindBin qw($Bin $Script);
use File::Basename qw(basename dirname);
use JSON;
use Image::Magick;

my $BEGIN_TIME=time();
my $version="1.0.0";

#######################################################################################
#
#######################################################################################
# ------------------------------------------------------------------
# GetOptions
# ------------------------------------------------------------------
my ($pic,$dOut,$modify);

GetOptions(
				"help|?" =>\&USAGE,
				"pic:s"=>\$pic,
				"od:s"=>\$dOut,
				"m:s"=>\$modify,
				) or &USAGE;
&USAGE unless ($pic and $dOut and $modify );
# ------------------------------------------------------------------
# 
# ------------------------------------------------------------------
mkdir $dOut unless(-d $dOut);
my $pic_name=basename($pic);
my $out_picture=$dOut."/".$pic_name;
my %coord_info;
if (-f $modify) {
	open INFO,$modify or die $!;
	while (<INFO>) {
		chomp $_;
		my @lines=split "\t",$_;
		$coord_info{$lines[0]}{$lines[1]}{$lines[2]}=1;
	}
}else{
	my $json_code=decode_json($modify);
	%coord_info=%$json_code;
}



die "Shape out range,when draw $pic_name ,this programme only surport rect,poly while modify info has ",join(",",keys %coord_info) if(scalar(keys %coord_info)>2); 


my %draw_info;
if (exists $coord_info{"rect"}) {
	%draw_info=(%draw_info,&transfer_rect($coord_info{"rect"}));
}
if (exists $coord_info{"poly"}) {
	%draw_info=(%draw_info,&transfer_ployline($coord_info{"poly"}));
}


&draw_polyline($pic,$out_picture,%draw_info);


sub draw_polyline{
	my ($png,$out,%coord)=@_;
	my $picture=Image::Magick->New();
	my $path_png=$picture->Read($png);
	foreach my $pos (keys %coord) {
		$picture->Draw(stroke=>$coord{$pos},bordercolor=>'None',borderwidth=>0,primitive=>"polyline",points=>$pos,strokewidth=>0,antialias=>'true' ,fill=>'None');
	}
	
	$picture->Write($out);
	return $out;


}




sub transfer_rect{
	return undef unless(@_);
	my %rectage=%{$_[0]};
	my %modify_polyline;
	foreach my $coord (keys %rectage) {
		my ($x1,$y1,$x2,$y2)=split ",",$coord;
		my @color=keys %{$rectage{$coord}};
		if (scalar @color ==0) {
			print "No color find,when process $coord\n";
			next;
		}elsif (scalar @color ==1) {
			$modify_polyline{"$x1,$y1 $x2,$y1 $x2,$y2 $x1,$y2 $x1,$y1"}=$color[0];
		}elsif (scalar @color ==2) {
			my $half_x=($x1+$x2)/2;
			my $half_y=($y1+$y2)/2;
			$modify_polyline{"$x1,$half_y $x1,$y1 $x2,$y1 $x2,$half_y"}=$color[0];
			$modify_polyline{"$x1,$half_y $x1,$y2 $x2,$y2 $x2,$half_y"}=$color[1];
		}else{
			print "Color is more then 2,when process $coord\n";
			next;
		}
	}
	return %modify_polyline;
}
sub transfer_ployline{
	return undef unless(@_);
	my %row_polyline=%{$_[0]};
	my %modify_polyline;
	foreach my $coord (keys %row_polyline) {
		my @coords=split ",",$coord;
		my ($xx,$yy);
		for (my $i=0;$i<@coords-1 ;$i+=2) {
			$xx .= " ".$coords[$i].", ".$coords[$i+1];
			$yy .= " ".($coords[$i]+1).", ".($coords[$i+1]+1);
		}

		my @color=keys %{$row_polyline{$coord}};
		if (scalar @color ==0) {
			print "No color find,when process $coord\n";
			next;
		}elsif (scalar @color <3) {
			$modify_polyline{$xx}=$color[0];
			$modify_polyline{$yy}=$color[1] if defined $color[1];
		}else{
			print "Color is more then 2,when process $coord\n";
			next;
		}
	}
	return %modify_polyline;
}










#######################################################################################
#######################################################################################

# ------------------------------------------------------------------
# sub function
# ------------------------------------------------------------------
################################################################################################################

sub ABSOLUTE_DIR{ #$pavfile=&ABSOLUTE_DIR($pavfile);
	my $cur_dir=`pwd`;chomp($cur_dir);
	my ($in)=@_;
	my $return="";
	if(-f $in){
		my $dir=dirname($in);
		my $file=basename($in);
		chdir $dir;$dir=`pwd`;chomp $dir;
		$return="$dir/$file";
	}elsif(-d $in){
		chdir $in;$return=`pwd`;chomp $return;
	}else{
		warn "Warning just for file and dir\n";
		exit;
	}
	chdir $cur_dir;
	return $return;
}

################################################################################################################


sub revcom(){#&revcom($ref_seq);
	#获取字符串序列的反向互补序列，以字符串形式返回。ATTCCC->GGGAAT
	my $seq=shift;
	$seq=~tr/ATCGatcg/TAGCtagc/;
	$seq=reverse $seq;
	return uc $seq;			  
}

################################################################################################################

sub GetTime {
	my ($sec, $min, $hour, $day, $mon, $year, $wday, $yday, $isdst)=localtime(time());
	return sprintf("%4d-%02d-%02d %02d:%02d:%02d", $year+1900, $mon+1, $day, $hour, $min, $sec);
}

################################################################################################################
sub USAGE {
	my $usage=<<"USAGE";
 ProgramName:
     Version:	$version
Program Date:	2012.07.02
 Description:	
       Usage:
		Options:
		-pic <file>	picture,forced

		-od <dir>	out directory,forced

		-m <file/json>	information for modify the picture,forced

		-h		help

USAGE
	print $usage;
	exit;
}
