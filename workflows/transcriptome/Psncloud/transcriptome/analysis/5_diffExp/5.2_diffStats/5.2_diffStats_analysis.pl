#!/usr/bin/perl -w
use strict;
use File::Basename;
use JSON;
use File::Path qw(make_path); # make parent directories as needed

my ($method,$DE_results,$FC,$sigMethod,$sigLevel,$Annotation,$outdir);
my %summary;


if (@ARGV == 1 and $ARGV[0] =~ /\.conf$/) {
	#read config
	my $config_file = $ARGV[0];
	open CONFIG, "$config_file" or die "No config file. $! \n" ;
	my $config = join "", <CONFIG>;
	close CONFIG;
	eval $config;
	main();
} elsif (@ARGV == 7) {
	($method,$DE_results,$FC,$sigMethod,$sigLevel,$Annotation,$outdir)=@ARGV;
	main();
} else {
	print "perl 5.2_diffStats_analysis.pl 5.2_diffStats_analysis.conf\n";
	print "perl 5.2_diffStats_analysis.pl [method] [DE_results] [FC] [sigMethod] [sigLevel] [Annotation] [outdir]\n";
}


#定义main函数
sub main {
	my $n = scalar(@_);
	#输入
	if ($n == 1) {
		my $conf = $_[0];
		eval $conf;
	} 

	diffAdd($method,$DE_results,$FC,$sigMethod,$sigLevel,$Annotation,$outdir);
	#my $out_count_json = encode_json(\%summary);
	my $out_count_json = hash_to_json(\%summary);

	#输出
	if ($n == 1) {
		return $out_count_json;
	} else {
		(opendir OUTDIR, $outdir or make_path $outdir) or die $!;
		chdir( $outdir );
		my $out_file = "data.json";
		open(OUT, ">$out_file") or die $!;
		print OUT "$out_count_json\n";
		close OUT;
		close OUTDIR;
	}
}

###################################################
#定义diffAdd子程序
sub diffAdd{	
	($method,$DE_results,$FC,$sigMethod,$sigLevel,$Annotation,$outdir) = @_;
	my @list=split(",",$DE_results);
	my $log2FC=log($FC)/log(2);
#1.处理Annotation文件，将其存入哈希
	my %hash;
	my @header;
	open A, $Annotation;
	while (<A>) {
		chomp;
		my @line=split /\t/;
		my $id=shift @line;
		if($.==1){
			@header=@line;
		}else{
			$hash{$id}=join("\t",@line);
		}
	}
#2.依次处理差异分析结果文件
		foreach my $file (@list) {		
#根据输入文件名和method,确定输出文件名
			my ($ctrl, $case)=basename($file)=~/\.(\S+)_vs_(\S+)\.\w+\.\w+\.xls/;
			my $out=$ctrl."_vs_".$case.".".$method.".xls";
			open R,">$outdir/$out";
#初始化上下调基因数目
    		$summary{"plot_data"}{$ctrl."_vs_".$case}{"up"}=0;
    		$summary{"plot_data"}{$ctrl."_vs_".$case}{"down"}=0;
#处理输入文件       
        	open F, $file or die $!;
			while (<F>) {
				next unless(/\S/);
				chomp;
				my $Regulation;
				my ($lfc, $p, $q);
				my $new_colname;
				my @d=split(/\t/,$_);

				if($method eq "DESeq"){
					($lfc, $p, $q) = ($d[5], $d[6], $d[7]);
				}elsif($method eq "edgeR"){
					($lfc, $p, $q) = ($d[1], $d[3], $d[4]);
				}elsif($method eq "DESeq2"){
					($lfc, $p, $q) = ($d[2], $d[5], $d[6]);
				}else{
					exit;
				}

				if($.==1){	
				#修改文件列名
					push @d,"Regulation";
					push @d,@header;
					$new_colname=join("\t", @d);
					$new_colname=~s/foldChange/foldChange\($case\/$ctrl\)/;
					$new_colname=~s/baseMeanA/baseMean$ctrl/;
					$new_colname=~s/baseMeanB/baseMean$case/;
					$new_colname=~s/logFC/log2FoldChange/;
					print R "$new_colname\n";
					next;
				}
				#显著性选用pvalue时
				if($sigMethod eq "pvalue"){
					if($lfc eq "NA" || $p eq "NA"){
						next;
					}elsif(($lfc<((-1)*$log2FC)) and ($p<$sigLevel)){
						$Regulation="Down Regulation";
						$summary{"plot_data"}{$ctrl."_vs_".$case}{"down"}++;
					}elsif(($lfc>($log2FC)) and ($p<$sigLevel)){
						$Regulation="Up Regulation";
						$summary{"plot_data"}{$ctrl."_vs_".$case}{"up"}++;
					}else{
						$Regulation="Nodiff";
					}
				#显著性选用padjust时	
				}else{
					if($lfc eq "NA" || $q eq "NA"){
						next;
					}elsif(($lfc<((-1)*$log2FC)) and ($q<$sigLevel)){
						$Regulation="Down Regulation";
						$summary{"plot_data"}{$ctrl."_vs_".$case}{"down"}++;
					}elsif(($lfc>($log2FC)) and ($q<$sigLevel)){
						$Regulation="Up Regulation";
						$summary{"plot_data"}{$ctrl."_vs_".$case}{"up"}++;
					}else{
						$Regulation="Nodiff";
					}
				}
				push @d,"$Regulation";
				push @d,$hash{$d[0]} if defined $hash{$d[0]};
				my $term=join("\t",@d);
				print R $term."\n";
			}	
			close F;	
			close R;
		}

#输出各比较组中差异基因数目统计表
	#open OUT,">$outdir/DEG_stat.xls";
	#print OUT "Control_vs_Treat\tUp-regulated\tDown-regulated\tTotal\n";
	$summary{"table_data"}[0]=["Control_vs_Treat","Up-regulated","Down-regulated","Total"];
	
	foreach my $com (keys %{ $summary{"plot_data"} }) {
		my $Up=$summary{"plot_data"}{$com}{"up"};
		my $Down=$summary{"plot_data"}{$com}{"down"};
		my $Total=$Up+$Down;
		#print OUT join("\t",$com,$Up,$Down, $Total),"\n";
		#push $summary{"table_data"},[$com,$Up, $Down, $Total];
		push(@{$summary{"table_data"}},[$com,$Up, $Down, $Total]);
	}
	#close OUT;
}

sub hash_to_json {
	my $ref=shift;
	my %data_hash = %$ref;

	my %opt_hash = @_;
	$opt_hash{'utf8'} //= 1;
	$opt_hash{'pretty'} //=1;
	my $hash_to_json = to_json(\%data_hash, {utf8 => $opt_hash{'utf8'}, pretty => $opt_hash{'pretty'}});
}
