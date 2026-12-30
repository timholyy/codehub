#!/usr/bin/perl
use strict;
use warnings;

#check params
if($#ARGV < 0 ){
    print "perl ~/Script/kaas_download.pl url y \n";
    exit;
}





my ($id,$key)=$ARGV[0]=~/id=(\S+)&key=(\S+)/;
print "id: $id\nkey: $key\n";

my $pwd=`pwd`;
chomp($pwd);
my ($name)=$pwd=~/\/([^\/]+)\/[0-9]_Annotation\/3_KEGG/;
if(! defined $name){
    ($name)=$pwd=~/\/([^\/]+)\/[^\/]+FunctionalElements([^\/]+)?\/\d+_Annotation\/3_KEGG/;
}

my @file=();
my $count=0;
while($file[7]<1 && $count<10){
	my $count2=$count+1;
	my $url="wget --user-agent=\"Mozilla/5.0 (Windows NT 6.1\; Win64\; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/79.0.3945.130 Safari/537.36\" http://www.genome.jp/tools/kaas/files/dl/${id}/query.ko -t 5  -O ${name}.ko ";
	print "[Try $count2]CMD: $url\n";
	system("$url");
	@file=stat("${name}.ko");
	$count++;
	sleep(2);
}
if($count>9){
	exit;
}


print "CMD: perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/kegg_summary.pl ${name}.ko ${name}\n";
system("perl /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Script/kegg_summary.pl ${name}.ko ${name}");
mkdir 'map';
chdir 'map';

my $url="https://www.genome.jp/kaas-bin/kaas_main?mode=map&id=${id}&key=${key}";
print "CMD: wget \"$url\" -t 5 -O tmp.html\n";
`wget "$url" -t 5 -O tmp.html`;

#css
my $css=<<"MARK";
		<style>
			body	{
				background-color:#ffffff;
				color:#333333;
				font-size:12px;
				line-height:20px;
				margin-top:20px;
				font-family:verdana, "Bitstream Vera Sans", arial, helvetica, sana-serif;
			}

			a	{
				color:#003399;
				text-decoration:none;
			}

			a:hover	{
				color:#88ddbb;
				text-decoration:underline overline;
			}

			img	{
				border:none;
			}

			h1	{
				position:relative;
				top:15px;
				color:#1f2b30;
				font-size:18px;
				font-weight:bold;
			}

			h2	{
				color:#4d5b8c;
				font-size:16px;
				font-weight:bold;
			}

			ul 	{
				list-style:none;
				margin:0px;
				padding:0px;
			}

			li 	{
				margin-left:50px;
			}

			/**********************************************/
			/* div headder */

			div#logo	{
				position:relative;
				float:left;
				width:auto;
				margin-left:50px;
				margin-right:30px;
				margin-bottom:30px;
				z-index:2;
			}

			div#logo2	{
				position:relative;
				float:right;
				width:auto;
				margin-left:30px;
				margin-right:20px;
				z-index:2;
			}

			/**********************************************/
			/* div main */

			#main	{
				clear:left;
				clear:right;
				margin-left:30px;
				width:90%;
					padding:10px 10px 10px 10px;
				border-left:2px solid #bbbbbb;
			/*	border-left:2px solid #99b2d6;*/
			}

			/**********************************************/
			/* div menu */

			div.menu{
					clear:left;
				background:url(./img/bk_menu.png) no-repeat right;
					background-color:#bbbbbb;
			/*        background-color:#99b2d6;*/
			/*	color:#0a2449;*/
				margin-left:30px;
					height:20px;
				width:90%;
			}

			div.menu li 	{
				float:left;
				width:auto;
				font-weight:bold;
			}

			div.ko_menu	{
				position:relative;
				width:100%;
				height:25px;
			}

			div.left{
					float:left;
				width:55%;
				margin-right:30px;
			}

			div.button_d	{
				position:relative;
				text-align:right;
				font-size:14px;
				margin-top:30px;
				margin-right:70px;
			}

			div.ko_menu ul{
				list-style:none;
				padding:0px;
			}

			div.ko_menu li{
				float:left;
				width:auto;
				margin:10px;
				font-weight:bold;
			}


			p.sub	{
				clear:left;
					height:30px;
					width:80%;
				background:url(./img/bk_sub.png) no-repeat right;
					background-color:#dddddd;	
					color:#000000;
			/*	background-color:#bddaf2;*/
				font-size:18px;
				font-weight:bold;
					line-height:28px;
				padding-left:10px;
				white-space:nowrap;
			}

			p.element	{
				clear:left;
				background:url(./img/bk_el.png) no-repeat right;
				background-color:#e5e5e5;
			/*	background-color:#d2f0f9;*/
				margin-left:20px;
				width:50%;
			}

			p.checkbox	{
				margin-left:60px;
			}

			p.comment	{
				font-size:11px;
				line-height:14px;
				margin-top:-5px;
				margin-left:60px;
			}

			p.textarea	{
				margin-left:40px;
			}

			p.file	{
				margin-left:40px;
			}

			p.text	{
				margin-left:40px;
			}

			p.res	{
				margin-left:40px;
			}

			p.fst	{
				clear:left;
					height:30px;
					width:80%;
				background:url(./img/bk_sub.png) no-repeat right;
					background-color:#dddddd;	
					color:#000000;
			/*	background-color:#bddaf2;*/
				font-size:18px;
				font-weight:bold;
					line-height:28px;
				padding-left:10px;
				white-space:nowrap;
			}

			p.snd	{
				clear:left;
				background:url(./img/bk_el.png) no-repeat right;
				background-color:#e5e5e5;
			/*	background-color:#d2f0f9;*/
				margin-left:20px;
				width:60%;
			}

			p.trd	{
				font-size:12px;
				line-height:14px;
				margin-left:40px;
					text-align:justify;
			}

			p.fth	{
				font-size:12px;
				line-height:14px;
				margin-left:60px;
			}

			p.fif	{
				font-size:12px;
				line-height:14px;
				margin-left:80px;
			}

			p.just  {
					text-align:justify;
			/*        text-justify:auto;*/
			}

			p#ver	{
				font-size:12px;
				text-align:left;
			/*	margin-top:50px;
				margin-right:50px;*/
				margin-left:60px;
			}

			td.list_a	{
				font-size:12px;
				line-height:14px;
			}

			td.list_b	{
				background-color:#e5e5e5;
			/*	background-color:#d2f0f9;*/
				font-size:12px;
				line-height:14px;
			}

			input	{
				font-size:12px;
				line-height:14px;
			}

			textarea	{
				font-size:12px;
				line-height:14px;
			}

			ul.brite 	{
				margin-left:60px;
				margin-bottom:20px;
			}

			li.help {
				position:absolute;
				right:200px;
			}

			li.lab {
				font-weight:normal;
				position:absolute;
				right:200px;
			}

			input.button {
				border-top: 3px double #cccccc;
				border-right: 3px double #333333;
				border-bottom: 3px double #333333;
				border-left: 3px double #cccccc;
				color: #333333;
				background-color: #eeeaf2;
				font-family:verdana," Bitstream Vera Sans", arial, helvetica, sana-serif;
				font-size: 11px;
				font-weight: bold;
			}

			input.button:hover,
			input.button:focus {
				border-top: 3px double #cccccc;
				border-right: 3px double #333333;
				border-bottom: 3px double #333333;
				border-left: 3px double #cccccc;
				color: #339999;
				background-color: #eeeaf2;
				font-family:verdana, "Bitstream Vera Sans", arial, helvetica, sana-serif;
				font-size: 11px;
				font-weight: bold;
				cursor: pointer;
				text-decoration:none;
			}

			input.button:active {
				border-top: 3px double #333333;
				border-right: 3px double #cccccc;
				border-bottom: 3px double #cccccc;
				border-left: 3px double #333333;
				color: #339999;
				background-color: #eeeaf2;
				font-family:verdana, "Bitstream Vera Sans", arial, helvetica, sana-serif;
				font-size: 11px;
				font-weight: bold;
				cursor: pointer;
			}

			span.manual {
			  font-weight: bold;
			}

			div.res	{
				margin-left:40px;
			}
		</style>

MARK

my $logo="data:image/gif;base64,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";

my $png;
if(exists $ARGV[1] && $ARGV[1] eq "y" ){
    $png="y";
}elsif(exists $ARGV[1] && $ARGV[1] eq "n"){
    $png="n";
}else{
    $png="y";
}

my $url_ko00190;
open(IN,"tmp.html");
open(OUT,">${name}.html");
while(<IN>){
	chomp;
	if(/rel=\"stylesheet\"/){
		print OUT "$css";
	}elsif(/kaas_logo/){
		print OUT " <img src=\"${logo}\" width=\"160\" height=\"60\" alt=\"kaas_logo\" border=\"0\">\n";
	}elsif(/ko00190/ && $png eq "y"  && !/@/){
		print OUT "$_\n";
        	($url_ko00190)=$_=~/ href=\'([^\']+)\' /;
        	system ("wget \"${url_ko00190}\" -t 5 -O tmp2.html");
    	}else{
		print OUT "$_\n";
	}
}


system("rm -rf tmp.html");

my $url_png;
if($png eq "y"){
	open(IN2,"tmp2.html");
	while(<IN2>){
    		chomp;
    		if(/ko00190.png 1x\" id=\"pathwayimage\"/){
        		($url_png)=$_=~/<img src=\"([^\"]+)\"/;
    		}
	}
	print "CMD: wget \"https://www.kegg.jp/${url_png}\" -t 5 -O ko00190_Oxidative_phosphorylation.png\n";
	`wget "https://www.kegg.jp/${url_png}" -t 5 -O ko00190_Oxidative_phosphorylation.png`;
	`rm -rf tmp2.html`;
}
=pod
/PERSONALBIO/Work/Genome/G08/work/Mg201912003/MgPL202002127/F/annotation/plasmid1/7_Annotation/3_KEGG
https://www.genome.jp/kaas-bin/kaas_main?mode=user&id=1584062159&key=ue10u90U
https://www.genome.jp/tools/kaas/files/dl/1584062159/query.ko
https://www.genome.jp/kaas-bin/kaas_main?mode=map&id=1584062159&key=ue10u90U
=cut
