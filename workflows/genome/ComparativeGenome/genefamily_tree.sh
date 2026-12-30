#准备faa文件，放入1_geneFamily下

num=$1
#for i in `cat ../list`;do sed -i "s/>/>${i}_/g" ${i}.protein.faa;done
#输入样本数量,样本>5时
sed -i '/^>/s/ .*//' ./1_geneFamily/*.faa
/PERSONALBIO/work/genome/g00/software/biosoftware/OrthoFinder/OrthoFinder/orthofinder -f 1_geneFamily -og -t 32 -a 8

cd 1_geneFamily
cp OrthoFinder/Results_*/Orthogroups/Orthogroups.tsv Orthogroups.xls
sed -i 's/\r//g' Orthogroups.xls
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/orfinder2orthomcl.pl Orthogroups.xls > mcl.out
ls -d *.faa |sed 's/.faa//' |xargs -i echo -e "{}\t{}.faa" >faa.list
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/orthomcl2species.pl mcl.out faa.list
#gt:大于
if [ $num -gt 5 ];then
    perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/tr_orthomcl_out2venn_input.pl faa.list mcl.out >  venn.sh
    awk -F "\t" '{print $1"\t./log/"$1".imp"}' faa.list > imp.list
    perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/Draw_largeSample_venn.pl -infile imp.list -prefix $num
else
    perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/tr_orthomcl_out2venn_input.pl faa.list mcl.out >  venn.sh
    sh venn.sh
    /usr/bin/convert *.svg $num.png
    mv *.svg $num.svg
fi
perl /PERSONALBIO/work/genome/g00/Script_project/ComparativeGenome/mafft.uniq.pl faa.list ortho2species.xls ${num}
sed -i "s/(//g" msa_merge_uniq.fa
sed -i "s/)//g" msa_merge_uniq.fa
#/PERSONALBIO/work/genome/g00/software/biosoftware/FastTree/FastTreeMP  msa_merge_uniq.fa > tree.nwk
#2023-11-22加了-lg
/PERSONALBIO/work/genome/g00/software/biosoftware/FastTree/FastTreeMP -lg msa_merge_uniq.fa > tree.nwk 
cd ..
mkdir 2_Tree
cp 1_geneFamily/tree.nwk 2_Tree/


