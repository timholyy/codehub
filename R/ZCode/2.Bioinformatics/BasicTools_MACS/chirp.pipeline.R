#' @TODO 基于 Howard Y. Chang lab 提供的 ChIRP pipeline，识别lncRNA结合位点
#
#
##
# 基于 Howard Y. Chang lab 提供的 ChIRP pipeline
# 编写者 Kun Qu
# 现工作于 USTC, Hefei, China
# 改写为 R 版本，以方便使用
# 注，里面调用的其实还是原 pipeline 提供的 perl 代码
##
#
# even, odd, input, 均输入 sam 格式文件的路径
# outputDir，产生的所有结果的存放目录，注意一定要写成 /pub5/temp/ 这种形式，最后一个 "/" 不能丢
# 输出结果为 merge_peaks.xls.corr.xls 分隔的文件，基于该文件设定阈值提取 true peaks
#

##@ smice
#I have encountered just the same problem. I have a bunch of ELAND export files to run (s_#_export.txt), and MACS worked on some, but for others, it crashed with the error message described above. After a nerve wrecking search for the cause of error I found no other difference between the 'working' and 'crashing' files than the size: if it exceeded a certain size, MACS apparently couldn't recognize the format properly, it considered the read count 0, then when trying to do the s/n operation (read length/read count?), it crashed. Now it makes sense that larger files have more invalid reads at the beginning.
#I'll try to fix MACS with that patch, I'll tell if it works. I wonder whether they fixed this problem in MACS 2.# versions...?

##@ mrichman
#Make sure inability to align large number of initial reads is not due to reads w/ no counts being submitted with reads with positive counts on opposite strand (ie if you are submitting both strands at the same time).

##@ smice
#Yeah! It works! My problems finally got solved.
#I highly recommend this patch for every MACS user.
#However, I have a remark. The blog site says:
#Apply the patch by cd’ing to the directory lib/IO within the MACS source code. Then do
#patch < path/to/macs14_Parser.patch.txt
#and proceed to install MACS as normal.
#It suggests that you should patch before installation. I did, and it happened, I got a message that the patching was successful, but when I installed and run MACS, the problem remained, either MACS didn't recognize the format, or when I set it manually, it crashed on the s/n operation.
#So I went to the installed library this time (for me it was /usr/local/lib/python2.7/dist-packages/MACS14/IO), and patched the installed Parser.py file. It worked again, and after that the problem was gone, MACS worked nicely.
#So I recommend to use the patch after installation.
#ref:
#http://seqanswers.com/forums/showthread.php?t=12150

# 因此使用 MACS2

chirp.pipeline <- function(even=NULL, odd=NULL, input=NULL, outputDir=NULL, readLength=36, band_width=200, broadPeaks=FALSE, genome="hs", chromSizeFile="/pub5/xiaoyun/BioSoftware/bedtools2/genomes/human.hg19.genome", scripts_directory="/pub5/xiaoyun/BioSoftware/ChIRP.pipeline", macs_bin="macs2 callpeak ", wigToBigWig="/pub5/xiaoyun/BioSoftware/ucscSuite/wigToBigWig", bigWigToBedGraph="/pub5/xiaoyun/BioSoftware/ucscSuite/bigWigToBedGraph", bedGraphToBigWig="/pub5/xiaoyun/BioSoftware/ucscSuite/bedGraphToBigWig"){
    old_wd <- getwd()
    on.exit(setwd(old_wd), add = TRUE)
    #判断是否有 odd 文件
    if(!is.null(even) && !is.null(odd)){
      # 建立输出目录并改权限
      if(is.null(outputDir))
        outputDir <- paste0(gsub("GSM.*", "", even), "ChIRP_peaks/", gsub(".sam", "", paste(basename(even),basename(odd), sep="_")))
      checkDir(outputDir)
      print(outputDir)
      setwd(outputDir)
      # 将输入的 sam 文件转换为 bedGraph 文件
      print("Converte .sam to .bedGraph file for even lane")
      system(paste0("python2.7 ", scripts_directory, "/sam2bedGraph_norm.py ", even, " even.bedGraph"))
      print("Converte .sam to .bedGraph file for odd lane")
      system(paste0("python2.7 ", scripts_directory, "/sam2bedGraph_norm.py ", odd, " odd.bedGraph"))
      print("Converte .sam to .bedGraph file for input lane")
      system(paste0("python2.7 ", scripts_directory, "/sam2bedGraph_norm.py ", input, " input.bedGraph"))
      # merge even & odd
      # wig > bw > bedGraph > sam
      # even & odd -->> merge.wig
      print("merge even odd lanes")
      system(paste0("perl ", scripts_directory, "/combine_two_bedGraph.pl ", readLength, " ", chromSizeFile, " even.bedGraph odd.bedGraph merge.wig"))
      # merge.wig -->> merge.bigWig
      print("convert .wig file to .sam file")
      # wigToBigWig 时遇到错误 hashMustFindVal: '' not found
      # 原因在于有这样的一行 variableStep chrom=
      # 校正上述错误
      system("cat merge.wig | grep 'variableStep chrom=$' -v > merge.wig.tmp")
      system("rm merge.wig")
      system("mv merge.wig.tmp merge.wig")
      # 校正完毕
      system(paste0(wigToBigWig," merge.wig ", chromSizeFile, " merge.bw"))
      #paste0(wigToBigWig," merge.wig ", chromSizeFile, " merge.bw")
      #/pub5/xiaoyun/BioSoftware/ucscSuite/wigToBigWig merge.wig /pub5/xiaoyun/BioSoftware/bedtools2/genomes/human.hg19.genome merge.bw
      #paste0(bigWigToBedGraph, " merge.bw merge.bedGraph")
      #/pub5/xiaoyun/BioSoftware/ucscSuite/bigWigToBedGraph merge.bw merge.bedGraph
      # merge.bigWig -->> merge.bedGraph
      system(paste0(bigWigToBedGraph, " merge.bw merge.bedGraph"))
      # merge.bedGraph -->> merge.sam
      system(paste0("perl ", scripts_directory, "/bedGraph2sam.pl ", chromSizeFile, " merge.bedGraph merge.sam"))
      # peak calling using MACS2
      runCmd <- macs_bin
      if(broadPeaks){
        print("peak calling by macs2 (broadPeaks) ...")
        runCmd <- paste0(runCmd, " -t merge.sam -c ", input, " -f SAM -n merge --bw ", band_width, " -m 10 50 --broad")
      }else{
        print("peak calling by macs2 (narrowPeaks) ...")
        runCmd <- paste0(runCmd, " -t merge.sam -c ", input, " -f SAM -n merge --bw ", band_width, " -m 10 50")
      }
      runCmd <- paste(runCmd, "-g", genome)
      system(runCmd)
      #macs1.4要用下面的
      #macs_bin="/pub5/xiaoyun/BioSoftware/MACS14/bin/macs"
      #system(paste0(macs_bin, " -t merge.sam -c ", input, " -f SAM -n merge --bw ", band_width, " -m 10,50"))
      #python2.7 setup.py install --prefix /pub5/xiaoyun/BioSoftware/MACS2/
      #export PYTHONPATH=/home/taoliu/lib/python2.7/site-packages:$PYTHONPATH
      #export PATH=/home/zhangguanx2014/bin:$PATH
      # cd /pub5/xiaoyun/Jobs/temp/lncRNATarPattern/chirpseq/HOTAIR
      #/pub5/xiaoyun/BioSoftware/MACS14/bin/macs -t merge.sam -c /pub5/xiaoyun/BigData/Temp/ChIRP/MDA-MB-231/input/GSM820435/2.BOWTIE/GSM820435.sam -f SAM -n merge --bw 200 -m 10,50
      # 计算 even 和 odd 的相关性
      print("calculate correlation of macs predicted peaks between even and odd lanes")
      system(paste0("perl ", scripts_directory, "/peak_correlation.pl merge_peaks.xls even.bedGraph odd.bedGraph merge.bedGraph"))
      # 将结果移动到 outputDir 中
      system(paste0("mv even.bedGraph ", outputDir))
      system(paste0("mv odd.bedGraph ", outputDir))
      system(paste0("mv input.bedGraph ", outputDir))
      system(paste0("mv merge* ", outputDir))
    }else{
      # 只有 even 的情况，因此无需 merge，也无需计算相关性
      # 建立输出目录并改权限
      if(is.null(outputDir))
        outputDir <- paste0(gsub("GSM.*", "", even), "ChIRP_peaks/", gsub(".sam", "", basename(even)))
      checkDir(outputDir)
      #setwd(dirname(outputDir))
      setwd(outputDir)
      # peak calling using MACS2
      print("peak calling by macs2")
      runCmd <- paste0(macs_bin, " -t ", even, " -c ", input, " -f SAM -n macs_output --bw ", band_width, " -m 10 50")
      runCmd <- paste(runCmd, "-g", genome)
      system(runCmd)
      # 输出文件的名字
      #if(!is.null(outputDir)){
      #system(paste0("mv merge_peaks.xls.corr.xls ", outputDir))
      #}
    }
}

#macs2 callpeak  -t merge.sam -c /pub5/xiaoyun/BigData/Temp/ChIRP/MCF-7/input/GSM1411211/2.BOWTIE/GSM1411211.sam -f SAM -n merge --bw 200 -m 10 50 --broad
#perl /pub5/xiaoyun/BioSoftware/ChIRP.pipeline/peak_correlation.pl merge_peaks.xls even.bedGraph odd.bedGraph merge.bedGraph
