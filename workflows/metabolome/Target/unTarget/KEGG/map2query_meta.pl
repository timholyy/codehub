#!/usr/bin/perl-w 
  use strict;
  use LWP::Simple;
  use List::MoreUtils ':all';
# 输入文件1:mapid.list
# 输入文件2:query2map.txt 
# 输出文件1 map2query.txt
# 输入文件4(.ko文件):query.cpd
# 默认读取固定路径文件：br08901.list （通路层级信息）
# mapid.list query2map.txt map2query.txt query.cpd \\filePath
  my $systemcheck;
  my($mapid,$query2map,$out,$cpd,$filepath)=@ARGV;  #变量定义简写 
# my (@cpdID,@map)="";  这种定义方式错误,会导致@cpdID数组中元素数目比@map数组元素多一个元素,即""
  my (@cpdID,@map);
  my %cpdHash = ();
  my $flag=1;  
  #my $mapPath = $filepath.'map\\';  # 创建\map文件夹保存通路图
  my %kegg_annot;
  # if (-e $mapPath){               
	  # print "\t   map\\ file is existed!\n";
  # }else{
	  # $systemcheck = system "md $mapPath";
  # }

  open (BR,"E:\\Commoncodes\\03.Non-targeted\\KEGG\\species_specific\\br08901.list") or die "Cannot open br08901.list";
  while(<BR>){
	chomp;
	my @data = split(/\t/,$_);
	$kegg_annot{$data[0]}=$data[3]."\t".$data[2];
  }
  close BR;
  
  
  open (QUERY2MAP,$filepath.$query2map) or die "Cannot open $query2map";
  while(<QUERY2MAP>) {
	  chomp;
	  my @array = split(/\t/,$_);
	  if($array[3]) {
		 push(@cpdID,$array[0]);
		 push(@map,$array[3]);
	  }
  }
  close QUERY2MAP;

  open (CPD,$filepath.$cpd) or die "Cannot open *.cpd";
  while(<CPD>) {
	    chomp;
	    my @array = split(/\t/,$_);
	    $cpdHash{$array[0]} = $array[1] if($array[1]);
  }
  close CPD;
  open (MAPID, $filepath.$mapid) or die "Cannot open $mapid";
  open (OUT, ">$filepath$out")or die "output file not accessable!\n";

  while(<MAPID>) {
	    chomp;
	    if ($flag) {
			$flag=0;
            print OUT "Pathway_Hierarchy1\tPathway_Hierarchy2\tMap_ID\tMap_Name\tcpdName\tcpd\tNum_cpd\tURL\n";            # 输出标题行
		}else{
			my @array = split(/\t/,$_);
			if (exists $kegg_annot{$array[0]}){
				print OUT $kegg_annot{$array[0]}."\t";	
			}else{
				print OUT "\t\t";
			}
			print OUT "$array[0]\t$array[1]\t";
			my $url = "";
			my $num = 0;
			my @array1=();
			while(my ($index,$value) = each @map) {
 #				 ($index,$value) = each @map 返回数组元素所引号和元素值   
 #				  print "$index\t$value\n";
				if($value eq $array[0]) {
					$num ++;
#					 print OUT "$cpdID[$index] ";
					if ($num  == 1){
						print OUT "$cpdID[$index]"
					}else{
						print OUT "|"."$cpdID[$index]";
					}
					$url = "$url+$cpdHash{$cpdID[$index]}";
					push(@array1,$cpdHash{$cpdID[$index]});
				}
			}
			@array1 = uniq(@array1);
			# foreach (@array1){
			# print "$_\t";
			# }
			# print "\n";
            #print @array1 ."\n";
			#print "$num\n";
			$num = @array1;
            my $cpdList=$url;
			$cpdList =~s/^\+//; #去掉第一个+
			print OUT "\t$cpdList\t$num\t";                                         # 输出每条通路下代谢物list
            my $pathwayID=$array[0];
			my $pathwayURL="https://www.kegg.jp/kegg-bin/show_pathway?$pathwayID$url";
			print OUT "$pathwayURL\n";
#			$systemcheck = system "E:\\commoncodes\\Non-targeted\\KEGG\\extract_pics.pl $pathwayURL $filepath";           # 调用程序extract_pic.pl提取图片并保存				
		}

  }
  close MAPID;
  close OUT;