#!/bin/bash

path=`readlink -f $1`
echo "scp -r T06@10.0.44.120:$path/report ." >> $path/report_241.sh
echo "rm -r report/result/CircRNA report/result/miRNA" >> $path/report_241.sh
echo "mkdir report/result/01_Rawdata report/result/03_Map" >> $path/report_241.sh
echo "scp -r T06@10.0.44.120:$path/02_Filter/Raw_cutData/* report/result/01_Rawdata/" >> $path/report_241.sh
echo "scp -r T06@10.0.44.120:$path/03_Map/*[0-9].bam report/result/03_Map" >> $path/report_241.sh