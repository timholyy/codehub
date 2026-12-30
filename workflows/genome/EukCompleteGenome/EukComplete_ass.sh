#sh -x *sh >log.sh
#1.二代数据组装
#2. 三代数据统计
#3.三代数据组装：pacbio数据：hifi+flye+unicycle+wtdbg2;nanopore数据：flye+unicycle+necat+wtdbg2
#正常可以直接跑到 circlator_result
#输入：sh sh_qsub_ass.sh nano|pac #三代数据类型
#需要配置文件 barcode.txt：包含三列 样本名      文库名  参考基因组大小
#eg: LY15       LDR44809        8 #Tab键分隔
#检查二代三代原始数据已放好
#13
pac=$1
submit=$2
fasplit=$3
#fasplit,pacbio是否截取数据量做，看原始数据大小，
#fasplit=all：如果参考物种大小5m，bam数据量在4G左右，参考物种9m，bam6G左右可以不截取数据量
#fasplit=360000、240000
#否则，对fasta进行截取数据量，5M基因组，截取前240000行，9m基因组，截取前360000行
#fasplit=all/360000/240000 #比较常用的
#raw是提交任务用到的小脚本的路径，放在一起偏于cp使用，避免路径更换
raw=/PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src
cat barcode.txt |while read list wenku size
do
cd ${list}
mkdir pbs_log
#二代拼接hqdata+spades
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/hqdata.sh .
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/spades2ass.sh .
echo -e "#!/bin/bash\nsh hqdata.sh ${list} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_hqdata.e -o ${submit}_${list}_hqdata.o -n 1  -c 2 --time=98:00:00 --job-name=hq-${list} |cut -d " " -f 4 >pbs_log/log_hq
#echo -e "#!/bin/bash\ntouch ok"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_hqdata.e -o ${submit}_${list}_hqdata.o -n 1  -c 2 --time=98:00:00 --job-name=hq-${list} |cut -d " " -f 4 >pbs_log/log_hq


log_hq=`cat pbs_log/log_hq`
echo -e "#!/bin/bash\nsh spades2ass.sh ${list}"|sbatch -p Batch1,Batch2,Batch3 -e ${submit}_${list}_spades.e -o ${submit}_${list}_spades.o -n 1  -c 6  --mem=100G -d afterok:${log_hq} --time=98:00:00 --job-name=sp2-${list}
#echo -e "#!/bin/bash\ntouch ok"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spades.e -o ${submit}_${list}_spades.o -n 1  -c 6  --mem=100G -d afterok:${log_hq} --time=98:00:00 --job-name=sp2-${list}

mkdir survey
cp /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Survey/survey.sh survey/
echo -e "#!/bin/bash\ncd survey;sh /PERSONALBIO/work/genome/g00/Script_project/EukDraft/Survey/survey.sh ${list} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_survey.e -o ${submit}_${list}_survey.o -n 1  -c 4 -d afterok:${log_hq}  --time=1:00:00 --job-name=sy-${list}

#三代数据组装
if [[ $pac == pac ]];then
#pacbio数据组装
cd pacbio
#pacbio数据统计
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/fq2fa_pac.sh .
echo -e "#!/bin/bash\nsh fq2fa_pac.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_pacfq.e -o ${submit}_${list}_pacfq.o -n 1  -c 4 --mem=1G --time=98:00:00 --job-name=fq-${list} |cut -d " " -f 4 >../pbs_log/log_fq
log_fq=`cat ../pbs_log/log_fq`
##wtdgb2
##fasplit--flye
##		--unicycle
##all--flye
##	--unicycle
##ccs--hifiasm--circular
##	--flye--circular
##	--unicycle--circular
##wtdgb2全部数据量组装，除了链霉菌，用处不大，不做环化了,等待fq的结果
##---
mkdir wtdgb2;cd wtdgb2
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/wtdgb2/wtdgb2.sh .
#-#echo -e "#!/bin/bash\nsh wtdgb2.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_wtdgb.e -o ${submit}_${list}_wtdgb.o -n 1  -c 1 -d afterok:${log_fq} --time=98:00:00 --job-name=wtdgb-${list}
cd ..
#---

#fasplit=240000/360000/all:进行flye和unicycle的组装
#all，不截取数据量直接进行组装
if [[ $fasplit == all ]];then
	touch $fasplit
#---
#flye 组装，需要等待pacbio-fq
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/flye/flye.sh .
	echo -e "#!/bin/bash\nsh flye.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_flye_${fasplit}.e -o ${submit}_${list}_flye_${fasplit}.o -n 1  -c 10 --mem=100G -d afterok:${log_fq} --time=98:00:00 --job-name=flye-${list} |cut -d " " -f 4 >../pbs_log/log_flye
	log_flye=`cat ../pbs_log/log_flye`
	
	#flye环化，需要等flye组装结果和hq
#flye 组装+环化完成，回到pacbio目录下
#---
#---
#unicycle 拼接,需要等hq结果和三代ccs结果
	mkdir unicycle;cd unicycle
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/unicycle/unicycle.sh .
#	echo -e "#!/bin/bash\nsh unicycle.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni.e -o ${submit}_${list}_uni.o -n 1  -c 10 --mem=80G -d afterany:${log_fq},${log_hq} --time=98:00:00 --job-name=uni-${list} |cut -d " " -f 4 >../../pbs_log/log_uni
#	log_uni=`cat ../../pbs_log/log_uni`
	cd ../

##nextdenovo
	mkdir denovo
	cd denovo
	echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/denovo/denovo_pac.sh ${list}  ../${list}.fastq.gz ${size} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_denovo.e -o ${submit}_${list}_denovo.o -n 1  -c 10 -d afterany:${log_fq} --time=98:00:00 --job-name=denovo-${list}

	cd ../

#---

else
#先进行数据拆分，依赖fq结果再进行flye和unicycle的组装
	touch $fasplit
echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/fastaHead.sh ${list}.fasta $fasplit > fasplit.fasta "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_split.e -o ${submit}_${list}_split.o -n 1  -c 1 -d afterok:${log_fq} --time=98:00:00 --job-name=split-${list}|cut -d " " -f 4 >../pbs_log/log_split
log_split=`cat ../pbs_log/log_split`
#---
#flye 组装，需要等待pacbio-split
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/flye/split_flye.sh .
	echo -e "#!/bin/bash\nsh split_flye.sh ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_flye_${fasplit}.e -o ${submit}_${list}_flye_${fasplit}.o -n 1  -c 10 --mem=100G -d afterany:${log_fq},${log_split} --time=98:00:00 --job-name=flye-${list} |cut -d " " -f 4 >../pbs_log/log_flye
	log_flye=`cat ../pbs_log/log_flye`

	mkdir denovo
	cd denovo
	echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/denovo/denovo_pac.sh ${list}  ../${list}.fastq.gz ${size} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_denovo.e -o ${submit}_${list}_denovo.o -n 1  -c 10 -d afterany:${log_fq} --time=98:00:00 --job-name=denovo-${list}

	cd ../

#flye 组装+环化完成，回到pacbio目录下
#---
#---
#unicycle 拼接,需要等hq结果和三代ccs结果
	mkdir unicycle;cd unicycle
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/unicycle/split_unicycle.sh .
	#echo -e "#!/bin/bash\nsh split_unicycle.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni.e -o ${submit}_${list}_uni.o -n 1  -c 10  --mem=100G -d afterany:${log_split},${log_fq},${log_hq} --time=98:00:00 --job-name=uni-${list} |cut -d " " -f 4 >../../pbs_log/log_uni
	#log_uni=`cat ../../pbs_log/log_uni`
	cd ../




#unicycle组装+环化完成，回到pacbio目录下

fi

#---
#ccs--hifiasm--circular
#	--flye--circular
#	--unicycle--circular
#ccs去冗余，直接通过bam文件开始,无需等待
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/hifi/ccs.sh .
echo -e "#!/bin/bash\nsh ccs.sh ${list}"|sbatch -p Batch3 -e ${submit}_${list}_ccs.e -o ${submit}_${list}_ccs.o -n 1  -c 10  --mem=100G --time=98:00:00 --job-name=ccs-${list} |cut -d " " -f 4 >../pbs_log/log_ccs
#echo -e "#!/bin/bash\ntouch ok"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_ccs.e -o ${submit}_${list}_ccs.o -n 1  -c 6 --time=98:00:00 --job-name=ccs-${list} |cut -d " " -f 4 >../pbs_log/log_ccs

log_ccs=`cat ../pbs_log/log_ccs`
#---
#ccs+hifi组装,需要等ccs跑完
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/hifi/hifi.sh .
	echo -e "#!/bin/bash\nsh hifi.sh"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_hifi.e -o ${submit}_${list}_hifi.o -n 1  -c 10 -d afterok:${log_ccs} --time=98:00:00 --job-name=hifi-${list}|cut -d " " -f 4 >../pbs_log/log_hifi
	log_hifi=`cat ../pbs_log/log_hifi`

#ccs+hifi 组装+环化完成，回到pacbio目录下
#---
#---
#ccs+spades拼接，需要等hq和ccs结果
	mkdir -p hifiasm/spades
	
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/spades/ccs_spades.sh hifiasm/spades/
	
#-#	echo -e "#!/bin/bash\nsh ccs_spades.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spades.e -o ${submit}_${list}_spades.o -n 1  -c 2 -d afterany:${log_ccs},${log_hq} --time=98:00:00 --job-name=sp3-${list}|cut -d " " -f 4 >../../../pbs_log/log_ccs_spades
#-#	log_ccs_spades=`cat ../../../pbs_log/log_ccs_spades`
	#ccs+spades 环化,需要等spades拼接结果(默认hq上边已完成)
	
#ccs+spades 组装+环化完成，回到pacbio目录下
#---
#---
#ccs+flye 组装，需要等待pacbio-fq和ccs结果
	cd hifiasm
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/flye/ccs_flye.sh .
	echo -e "#!/bin/bash\nsh ccs_flye.sh ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_flye_ccs.e -o ${submit}_${list}_flye_ccs.o -n 1  -c 10 -d afterany:${log_ccs},${log_fq} --time=98:00:00 --job-name=fc-${list} |cut -d " " -f 4 >../../pbs_log/log_ccs_flye
	log_ccs_flye=`cat ../../pbs_log/log_ccs_flye`
	cd ../
	
#ccs+flye 组装+环化完成，回到pacbio目录下
#---
#---
#ccs+unicycle 拼接,需要等hq结果和三代ccs结果
	cd hifiasm;mkdir unicycle;cd unicycle
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/pacbio/unicycle/ccs_unicycle.sh .
#	echo -e "#!/bin/bash\nsh ccs_unicycle.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni_ccs.e -o ${submit}_${list}_uni_ccs.o -n 1  -c 10 -d afterany:${log_ccs},${log_fq},${log_hq} --time=98:00:00 --job-name=uc-${list} |cut -d " " -f 4 >../../../pbs_log/log_ccs_uni
#	log_ccs_uni=`cat ../../../pbs_log/log_ccs_uni`
	cd ../
	#ccs+unicycle 环化，需要等unicycle组装结果 (默认hq已经完成)

#unicycle组装+环化完成，回到pacbio目录下
cd ../../
#pacbio 组装完成
else
#nano 三代数据组装
cd nanopore
#三代数据统计
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/fq2fa_nano.sh .
echo -e "#!/bin/bash\nsh fq2fa_nano.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_nanofq.e -o ${submit}_${list}_nanofq.o -n 1  -c 6 --mem=1G --time=98:00:00 --job-name=fq-${list} |cut -d " " -f 4 >../pbs_log/log_fq
log_fq=`cat ../pbs_log/log_fq`

#wtdgb2全部数据量组装，除了链霉菌，用处不大，不做环化了,等待fq的结果
#---
mkdir wtdgb2;cd wtdgb2
cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/wtdgb2/wtdgb2.sh .
#-#echo -e "#!/bin/bash\nsh wtdgb2.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_wtdgb.e -o ${submit}_${list}_wtdgb.o -n 1  -c 1 -d afterok:${log_fq} --time=98:00:00 --job-name=wtdgb-${list}
cd ..
#---

#---
#necat速度挺快的，不用截取数据量直接拼,fq结果
	mkdir necat;cd necat
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/necat/run_necat_nano.sh .
	cat /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/necat/config.txt |sed "s/genome_size/${size}/g" >config.txt
	echo -e "#!/bin/bash\nsh run_necat_nano.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_necat.e -o ${submit}_${list}_necat.o -n 1  -c 6 -d afterok:${log_fq} --time=98:00:00 --job-name=necat-${list} |cut -d " " -f 4 >../../pbs_log/log_necat
	log_necat=`cat ../../pbs_log/log_necat`
	#unicycle 环化，需要等unicycle组装结果 ,依赖hq已经完成)
	cd ../
#---

#fasplit=240000/360000/all:进行flye和unicycle的组装
#all，不截取数据量直接进行组装
if [[ $fasplit == all ]];then
	touch $fasplit
#---
#flye 组装，需要等待pacbio-fq
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/flye/flye.sh .
	echo -e "#!/bin/bash\nsh flye.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_flye_${fasplit}.e -o ${submit}_${list}_flye_${fasplit}.o -n 1  -c 10 --mem=100G -d afterok:${log_fq} --time=98:00:00 --job-name=flye-${list} |cut -d " " -f 4 >../pbs_log/log_flye
	log_flye=`cat ../pbs_log/log_flye`
	#flye环化，需要等flye组装结果和hq


	mkdir denovo
	cd denovo
	echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/denovo/denovo_nano.sh ${list}  ../${list}.fastq.gz ${size} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_denovo.e -o ${submit}_${list}_denovo.o -n 1  -c 10 -d afterany:${log_fq} --time=98:00:00 --job-name=denovo-${list}

	cd ../

#flye 组装+环化完成，回到nanopore目录下
#---
#---
#unicycle 拼接,需要等hq结果
	mkdir unicycle;cd unicycle
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/unicycle/unicycle.sh .
	#echo -e "#!/bin/bash\nsh unicycle.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni.e -o ${submit}_${list}_uni.o -n 1  -c 6 -d afterany:${log_fq},${log_hq} --time=98:00:00 --job-name=uni-${list} |cut -d " " -f 4 >../../pbs_log/log_uni
	#log_uni=`cat ../../pbs_log/log_uni`
	#unicycle 环化，需要等unicycle组装结果 (默认hq已经完成)
	mkdir circlator_result
	cd circlator_result
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/unicycle/circlator.sh .
	#echo -e "#!/bin/bash\nsh circlator.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni_cir.e -o ${submit}_${list}_uni_cir.o -n 1  -c 2 -d afterok:${log_uni} --time=98:00:00 --job-name=uincir-${list}
	cd ../..
#unicycle组装+环化完成，回到nanopore目录下
#---
#spades,需要等hq+fq结果
#---
	mkdir spades;cd spades
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/spades/spades.sh .
#-#	echo -e "#!/bin/bash\nsh spades.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spades.e -o ${submit}_${list}_spades.o -n 1  -c 2 -d afterany:${log_fq},${log_hq} --time=98:00:00 --job-name=sp3-${list}|cut -d " " -f 4 >../../pbs_log/log_spades
#-#	log_spades=`cat ../../pbs_log/log_spades`
	#ccs+spades 环化,需要等spades拼接结果(默认hq上边已完成)
	mkdir circlator_result
	cd circlator_result
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/spades/circlator.sh .
#-#	echo -e "#!/bin/bash\nsh circlator.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spadescir.e -o ${submit}_${list}_spadescir.o -n 1  -c 2 -d afterok:${log_spades} --time=98:00:00 --job-name=sp3cir-${list}
	cd ../../
#---

else
#先进行数据拆分，依赖fq结果再进行flye和unicycle的组装
	touch $fasplit
echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/fastaHead.sh ${list}.fasta $fasplit > fasplit.fasta "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_split.e -o ${submit}_${list}_split.o -n 1  -c 1 -d afterok:${log_fq} --time=98:00:00 --job-name=split-${list}|cut -d " " -f 4 >../pbs_log/log_split
log_split=`cat ../pbs_log/log_split`
#---
#flye 组装，需要等待pacbio-split
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/flye/split_flye.sh .
	echo -e "#!/bin/bash\nsh split_flye.sh ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_flye_${fasplit}.e -o ${submit}_${list}_flye_${fasplit}.o -n 1  -c 10  --mem=100G -d afterany:${log_fq},${log_split} --time=98:00:00 --job-name=flye-${list} |cut -d " " -f 4 >../pbs_log/log_flye

#nextdenovo

	mkdir denovo
	cd denovo
	echo -e "#!/bin/bash\nsh /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/src/denovo/denovo_nano.sh ${list}  ../fasplit.fasta ${size} "|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_denovo.e -o ${submit}_${list}_denovo.o -n 1  -c 10 -d afterany:${log_fq} --time=98:00:00 --job-name=denovo-${list}

	cd ../


#flye 组装+环化完成，回到nanopore目录下
#---
#---
#unicycle 拼接,需要等hq结果和三代ccs结果
	mkdir unicycle;cd unicycle
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/unicycle/split_unicycle.sh .
#	echo -e "#!/bin/bash\nsh split_unicycle.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_uni.e -o ${submit}_${list}_uni.o -n 1  -c 6 -d afterany:${log_split},${log_hq} --time=98:00:00 --job-name=uni-${list} |cut -d " " -f 4 >../../pbs_log/log_uni

	cd ../
#unicycle组装+环化完成，回到nanopore目录下
#---
#spades,需要等hq+split结果
#---
	mkdir spades;cd spades
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/spades/split_spades.sh .
#	echo -e "#!/bin/bash\nsh split_spades.sh ${list}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spades.e -o ${submit}_${list}_spades.o -n 1  -c 2 -d afterany:${log_split},${log_hq} --time=98:00:00 --job-name=sp3-${list}|cut -d " " -f 4 >../../pbs_log/log_spades
#	log_spades=`cat ../../pbs_log/log_spades`
	#ccs+spades 环化,需要等spades拼接结果(默认hq上边已完成)
	mkdir circlator_result
	cd circlator_result
	cp /PERSONALBIO/work/genome/g00/Script_project/BacCompleteGenome/src/nanopore/spades/circlator.sh .
#	echo -e "#!/bin/bash\nsh circlator.sh ${list} ${size}"|sbatch -p Batch1,Batch2,Batch3,Batch5,Batch6 -e ${submit}_${list}_spadescir.e -o ${submit}_${list}_spadescir.o -n 1  -c 2 -d afterok:${log_spades} --time=98:00:00 --job-name=sp3cir-${list}
	cd ../../
#---

fi
cd ../../

#nanopore 组装完成，回到样本名同级目录
fi
echo -e "\t $list $pac 完成 \t"
done

