#!/bin/bash

#set -e

while getopts "f:i:d:s:t:p:c:n:m:o:" opt;do
	case $opt in
		f)
			prefix=$OPTARG
			;;
		i)
			id=$OPTARG
			;;
		d)
			db_path=$OPTARG
			;;
		s)
			species=$OPTARG				
			;;
                t)
                        type_species=$OPTARG
                        ;;
		p)
			nthread=$OPTARG
			;;
		c)
			cluster_num=$OPTARG
			;;
		n)
			noenrich=1
			;;
		m)
			domain=1
			;;
		o)
			cello=$OPTARG
			;;
		\?)
			echo "Invalid option: -$OPTARG"
			;;
	esac
done	

program_path=`dirname $0`

ori_path=`pwd`

#### Check ####
if [ ! $prefix ] || [ ! $species ];then
	echo "Please check your parameter again"
	exit 1
fi

echo "-f $prefix -i $id -d $db_path $noenrich -s $species -t $type_species -c $cluster_num -m $domain -o $cello" > command.txt

#### GO ####

if [ ! $nthread ];then
	nthread=16
fi

if [ ! -e go.success.ok ];then
	if [ ! $noenrich ];then
		bash $program_path/GO/go_annotation.sh -f $prefix -i $id -d $db_path -p $nthread
		if [ "$?" -ne 0 ]; then
			echo "Error : GO is failed and exit, please try it again !!!"
			exit 1
		else
			touch go.success.ok
		fi
	else
		bash $program_path/GO/go_annotation.sh -f $prefix -n -i $id -d $db_path -p $nthread
		if [ "$?" -ne 0 ]; then
			echo "Error : GO is failed and exit, please try it again !!!"
			exit 1
		else
			touch go.success.ok
		fi
	fi
fi


#### KEGG ####

if [ ! -e kegg.success.ok ];then
	if [ ! $noenrich ];then
		bash $program_path/KEGG/kegg_annotation.sh -s $species -t $type_species
		if [ "$?" -ne 0 ]; then
			echo "Error : KEGG is failed and exit, please try it again !!!"
			exit 1
		else
			touch kegg.success.ok
		fi
	else
		bash $program_path/KEGG/kegg_annotation.sh -n -s $species -t $type_species
		if [ "$?" -ne 0 ]; then
			echo "Error : KEGG is failed and exit, please try it again !!!"
			exit 1
		else
			touch kegg.success.ok
		fi
	fi
fi

#### domain ####

if [ $domain ];then
	if [ ! -e domain.success.ok ];then
                echo"need domain"
		bash $program_path/domain/domain_annotation.sh
		if [ "$?" -ne 0 ]; then
			echo "Error : domain is failed and exit, please try it again !!!"
			exit 1
		else
			touch domain.success.ok
		fi
	fi
fi

#### cello ####

if [ $cello ];then

	if [ ! -e cello.success.ok ];then
		bash $program_path/cello/cello_annotation.sh -o $cello
		if [ "$?" -ne 0 ]; then
			echo "Error : cello is failed and exit, please try it again !!!"
			exit 1
		else
			touch cello.success.ok
		fi
	fi
fi


#### CLUSTER #### 

if [ $cluster_num ];then
	for folder in `ls -d *_*/`
	do
		cd $ori_path/${folder}
		echo `pwd` 
		if [ ! -d cluster ];then
			for f in `ls -d */ |grep -i cluster`;do mv $f `echo $f|tr "[:upper:]" "[:lower:]"`;done
		fi
		# cluster_path=$ori_path/${folder}cluster/
		cluster_file=./cluster/cluster.txt
		
		if [ -e $cluster_file ];then
			Rscript $program_path/Cluster/cluster.R ./cluster/ $cluster_num #1>/dev/null
		else
			echo "Cannot find cluster.txt, please check yourself !!!"
			# exit 1
		fi
		
		cd $ori_path
	done
fi



