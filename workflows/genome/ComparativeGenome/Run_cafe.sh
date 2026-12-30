orthNumFile=$1
treeFile=$2
treeFineN=$3
p=$4

treeContext=$(cat $treeFile)
treeNContext=$(cat $treeFineN)

cafe_dir=/PERSONALBIO/work/genome/g00/software/biosoftware/cafe/CAFE/release/
export PATH=${cafe_dir}:$PATH

##cafe scrpt example
##!../../release/cafe
#date
#version
##specify data file, p-value threshold, # of threads to use, and log file
#load -i example_data.tab -p 0.01 -t 10 -l log.txt
##the phylogenetic tree structure with branch lengths
#tree (((chimp:6,human:6):81,(mouse:17,rat:17):70):6,dog:93)
##search for 2 parameter model
#lambda -s -t (((2,2)1,(1,1)1)1,1)
## generate a report
#report report.txt


echo "#!"$cafe_dir"/cafe" >Run_cafe_cmd.sh
echo "date" >>Run_cafe_cmd.sh
echo "version" >>Run_cafe_cmd.sh
echo "load -i "$orthNumFile" -t "$p" -l log.txt -p 0.01" >>Run_cafe_cmd.sh
echo "tree "$treeContext >>Run_cafe_cmd.sh
echo "lambda -s -t "$treeNContext >>Run_cafe_cmd.sh
echo "report out" >>Run_cafe_cmd.sh
chmod u+rwx *.sh
#sh Run_cafe_cmd.sh
