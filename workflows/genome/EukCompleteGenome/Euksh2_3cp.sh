#3建库测序
#先建立：合同单号/开题单号 文件夹
#mkdir -p 合同单号/合同单号
#cd 合同单号/合同单号
#准备配置文件 barcode.txt：一列样本名
#eg: LY15#Tab键分隔
#需要输入四个参数 ： 三代数据路径	pac|nano #数据类型 单位名称	项目联系人
#eg :sh sh_2_3_cp.sh 	/pacbio/RawData_pacbio_outsourcing/2022/Nanopore_Data/Mg202112018/SP2112181391/SYWB20211200107 nano  单位名称 项目联系人
path=$3
pac=$4
id=$1
orderID=$2
organization=$5
contacts=$6
MgPL3=$7

num=`wc -l barcode.txt|cut -d " " -f 1`
raw=/PERSONALBIO/work/datamanage/Datum/genome/202*/*/${id}/${orderID}
touch log_cp
echo -e "\t 三代路径 $pac ：$path\t" >log_cp
cat barcode.txt |while read list wenku size
do
mkdir  ${list}
cd ${list}
mkdir 1_RawData
#拷贝二代数据
cd 1_RawData
cp $raw/*/${wenku}* ./
        num=`ls ./ |wc -l`
#如果二代数据存在两次以上，将数据进行合并
        if [ $num -gt "2" ];then
                cat  *R1* > ${list}_R1_001.fastq.gz
                cat  *R2* > ${list}_R2_001.fastq.gz
                cd ..
                mkdir cp1_RawData
                mv 1_RawData/${wenku}* cp1_RawData/
		cd 1_RawData
	else
	echo -e "\t 1_RawData下共有 $num 个文件\t"
        fi
cd ..


#三代拷贝
if [[ $pac == pac ]];then
	cp /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/project_pac.txt project.txt
#sed -i "s/样本名/${list}/g" project.txt
#sed -i "s/num/${num}/g" project.txt
sed -i "s/MGid/${id}/g" project.txt
sed -i "s/orderID/${MgPL3}/g" project.txt
sed -i "s/date/$(date +%Y-%m-%d)/g" project.txt
sed -i "s/organization/${organization}/g" project.txt
sed -i "s/contacts/${contacts}/g" project.txt
	mkdir pacbio
	cd pacbio
	scp -r g10@172.32.1.190:${path}/${list}/*.bam ${list}.bam
	cd ..
else
cp /PERSONALBIO/work/genome/g00/Script_project/EukCompleteGenome/project_nano.txt project.txt
#sed -i "s/样本名/${list}/g" project.txt
#sed -i "s/num/${num}/g" project.txt
sed -i "s/MGid/${id}/g" project.txt
sed -i "s/orderID/${MgPL3}/g" project.txt
sed -i "s/date/$(date +%Y-%m-%d)/g" project.txt
sed -i "s/organization/${organization}/g" project.txt
sed -i "s/contacts/${contacts}/g" project.txt

mkdir nanopore
cd nanopore
scp -r g10@172.32.1.190:${path}/${list}/pass.fq.gz ${list}.fastq.gz
cd ..
fi
#回到样本名同级目录
cd ../
echo -e "\t $list $pac fq 完成 \t" 
done


