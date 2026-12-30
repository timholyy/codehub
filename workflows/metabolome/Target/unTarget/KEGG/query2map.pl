#!/usr/bin/perl -w
  use LWP::Simple;
  use strict;
# 输入参数:参数1:输入文件(.cpd文件),参数2:输出文件1(query2map文件或all2map文件),参数3:输出文件2(mapid.list或mapID.txt文件),参数4:输入/输出文件路径
# query.cpd query2map.txt mapid.list .\ ko
  my ($in,$out1,$out2,$filepath,$compound)=@ARGV;
  my %mapid;
  my %Metabolism;
  open(LIST,"E:\\commoncodes\\03.Non-targeted\\KEGG\\species_specific\\"."kegg_$compound"."\.Compound") or die "Cannot open kegg_$compound.Compound";     # 打开物种特异性的通路List(kegg_mmu.Compound)
  while (<LIST>) {
	     chomp;
		 my @data = split(/\t/,$_);
		 my $id=$1 if ($data[0]=~/(\d+)/);
		 $Metabolism{$id}=1;
  }
  close LIST;

  open(IN,$filepath.$in) or die "Cannot open $in";
  open (OUT1, ">$filepath$out1")or die"output file not accessable!\n";
  open (OUT2, ">$filepath$out2")or die"output file not accessable!\n";
  print OUT1 "Metabolite\tcpdID\tcpdName\tMap_ID\tMap_Name\tURL\n";
  print OUT2 "Map_ID\tMap_Name\n";
  while(<IN>) {
	    chomp;
	    my $cpd = "";
	    my @array = split(/\t/,$_);
	    if ($array[1]) {
#           提取代谢物(C号)相关信息http://www.kegg.jp/dbget-bin/www_bget?cpd:C00061或者http://www.kegg.jp/dbget-bin/www_bget?C00061打开同一页面
            my $url = "http://www.kegg.jp/dbget-bin/www_bget?cpd:".$array[1];
		    my $content = get($url) or die "Cannot get URL";
            my $item = $array[0]."\t".$array[1]."\t";
    #       提取代谢物Name
		    my $content_1 = $content;
		    $content_1 =~ s/\n//g;               #正则表达式是逐行匹配,因此替换全文中的换行符
  		    if ($content_1 =~ /<nobr>Name<\/nobr>.+hidden\">(.+?)<br><\/div><\/div><\/td><\/tr>/){
				my $Name =$1;
				$Name=~s/<br>//g;
				$item .= "$Name\t";
		    }
    #       提取代谢物参与的通路Pathway 		
		    if($content =~ /Pathway/) {
#			   while($content =~ /<a href=\"\/kegg-bin\/show_pathway\?(\w+)\+(\w+)\">/g) {
			   while($content =~ /<a href=\"\/kegg-bin\/show_pathway\?(\w+)\+(\w+)\".+?<td>(.+?)<\/td>/g) {
				     my ($mapID,$C,$mapName)=($1,$2,$3);
                     my $id=$1 if ($mapID=~/(\d+)/);
					 if ($Metabolism{$id}) {
						 print OUT1 "$item$mapID\t$mapName\thttp://www.kegg.jp/kegg-bin/show_pathway?$mapID+$C\n";
                         $mapid{$mapID}="$mapID\t$mapName\n" if (!($mapid{$mapID}));
                     }		     				     			
			  }
		    }else {
#			  $cpd = 2;
			  print OUT1 "$item\n";
			}
		}else{
			print OUT1 "$array[0]\n";
		}
  }

  foreach (keys %mapid) { print OUT2 $mapid{$_}; }
  close IN;
  close OUT1;
  close OUT2;